///|
/// LM demo5（第五輪）：內嵌語料（Alice）上的完整第五輪機制演示——
/// BPE（v4 2099 同）、Ssm5（驚奇度門控＋L 層殘差堆疊＋慢層粗粒化槽庫）、
/// <think> 主動推理閉環（多步規劃＋矛盾回溯＋colgen）、
/// 推理期線上自然梯度（@fep.e_sypack 快權重）、eDSL 見證。
/// 輸出 @@ 行與 v4 對照可比。
fn main {
  let corpus = @lm.sample_text(250)
  println("@@HEADER v=5 corpus_chars=\{corpus.char_length()}")
  let arena = @markov.arena_new(1 << 20)
  // v5 配置（Alice 小語料：BPE 仍 8192 上限但語料自然截斷；L=2、K=16 槽）
  let cfg0 = @lm.lm5_config_default()
  let cfg = @lm.Lm5Config::{
    n_merges: 2048,
    n_ctx: 128,
    d: 128,
    n_states: 256,
    alpha: 4.0,
    tau: 0.08,
    train_frac: 0.8,
    rho: 0.1,
    rho_slow: 0.02,
    w_slow: 0.5,
    mix: 0.1,
    gamma: 0.1,
    t_sup: 1.0e-3,
    t_thresh: 0.15,
    topk: 256,
    ridge_frac: 0.03,
    n_cal: 32,
    cal_iters: 3,
    cal_kf: 128,
    cal_lr: 0.5,
    cal_damp: 0.05,
    bs_hint: 8,
    n_tokens: 0,
    gc: cfg0.gc,
    n_layers: 2,
    n_slots: 16,
    slot_lam: 0.8,
    w_slot: 0.05,
  }
  let t0 = @env.now()
  let m = @lm.lm5_pretrain(corpus, cfg, arena)
  let t1 = @env.now()
  println(
    "@@PRETRAIN5 vocab=\{m.vocab} tokens=\{m.tokens.length()} train_n=\{m.train_n} d=\{m.emb.d} hsz=\{m.head.hsz} t_blocks=\{m.t_blocks} t_saves=\{m.t_saves} layers=\{m.n_layers} slots=\{m.slot_k} slot_defect=\{m.slot_defect} mean_rho=\{m.mean_rho} ssm_res_mean=\{m.ssm_res_mean} ms=\{t1 - t0}",
  )
  // 驗證 NLL（Ssm5 狀態；可與 v4 對照）
  let (nll0, n0) = @lm.lm5_val_nll(m, 0, 1)
  let (nll1, _) = @lm.lm5_val_nll(m, 1, 1)
  let (nll2, _) = @lm.lm5_val_nll(m, 2, 1)
  println(
    "@@VAL5 nll_unigram=\{nll0} nll_count=\{nll1} nll_proj=\{nll2} val_tokens=\{n0}",
  )
  // 教師 head1（v4 狀態循環）之 NLL 對照（同模型同語料、僅狀態不同）
  let (hn1, _) = @lm.lm5_val_nll(m, 1, 1)
  let _ = hn1
  // 解碼器：Ssm5 版（取代固定 leaky）
  let temps = [0.9, 0.95, 1.0, 1.1, 1.25]
  let dc = @lm.decoder_new_ssm(
    m.head,
    m.gate,
    m.mu0,
    temps,
    42UL,
    @lm.ssm5_clone(m.ssm_start),
    16,
    256,
    surp_head=m.head1,
  )
  let (c1, c2, c3, c4) = @lm.decoder_consistency(dc, m.mu0)
  let (sm, tm) = @lm.decoder_slice_mass(dc, m.mu0)
  println(
    "@@CONSIST5 c1=\{c1} c2=\{c2} c3=\{c3} c4=\{c4} slice_state_mass=\{sm} slice_tok_mass=\{tm}",
  )
  let (toks, acts, gmean, c2max, surp) = @lm.decoder_generate(
    dc,
    m.tokens[0],
    120,
  )
  let sb = StringBuilder()
  for t in toks {
    sb.write_string(@lm.bpe_token_string(m.bpe, t))
  }
  println("@@SAMPLE5 text=\{sb.to_string()}")
  println(
    "@@GEN5 g_mean=\{gmean} c2_max=\{c2max} surp_mean=\{surp} acts=\{acts.length()} penalties=\{dc.penalties} floods=\{dc.floods} rho_last=\{dc.ssm.unwrap().rho_last}",
  )
  // <think> 主動推理閉環：多步規劃＋矛盾回溯＋colgen
  let tcfg = @lm.think_cfg_default()
  let dct = @lm.decoder_new_ssm(
    m.head,
    m.gate,
    m.mu0,
    temps,
    7UL,
    @lm.ssm5_clone(m.ssm_start),
    16,
    256,
    surp_head=m.head1,
  )
  let th = @lm.thinker_new(dct, tcfg)
  let tr = @lm.thinker_plan(th, m.tokens[0], 24)
  let tsb = StringBuilder()
  for t in tr.toks {
    tsb.write_string(@lm.bpe_token_string(m.bpe, t))
  }
  println("@@THINK5 text=\{tsb.to_string()}")
  println(
    "@@THINK5STAT g_mean=\{tr.g_mean} res_max=\{tr.res_max} surp_mean=\{tr.surp_mean} accept=\{tr.accept} abstain=\{tr.abstain} backtracks=\{tr.backtracks} colgen_cols=\{tr.colgen_cols} lp_gap=\{tr.lp_gap}",
  )
  // 推理期線上自然梯度（@fep.e_sypack）：以驗證前 64 token 為上下文
  let ol = @lm.online_new_for_model5(m)
  let ctx = Array::makei(64, fn(i) { m.tokens[m.train_n + i] })
  let (ob, oa, ocg) = @lm.lm5_online_context_adapt(m, ol, ctx, 3)
  println(
    "@@ONLINE5 loss_before=\{ob} loss_after=\{oa} delta=\{ob - oa} cg_resid=\{ocg} steps=\{ol.steps_done}",
  )
  // eDSL 見證（高階＋底層）
  let (coarsen, syp, bsr, odsys, zview, gap) = @lm.lm5_edsl_witness(m)
  println(
    "@@EDSL5 coarsen=\{coarsen} sypack=\{syp} bsr=\{bsr} odsys=\{odsys} zview=\{zview} colgen_gap=\{gap}",
  )
}
