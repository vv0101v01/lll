///|
/// 第五輪完整預訓練 runner（lm/train）：lm/data/pool_a/（第六輪起，101 檔 36.5MB；
/// 此處載 train split 93 檔，val 8 檔待 P3 接 lm5_val 語料參數）→ BPE 8192 →
/// lm5_pretrain（Ssm5 × L 層殘差堆疊 × 槽庫 ×
/// StateDyn 教師）→ 驗證 NLL（三模式）→ Ssm5 解碼取樣 → <think> 閉環 →
/// 推理期線上 NG（@fep.e_sypack）→ eDSL 見證。
/// 用法：moon run lm/train --release --target native

///|
fn v5_cfg(
  n_tokens : Int32,
  n_layers : Int32,
  n_slots : Int32,
  w_slot : Double,
) -> @lm.Lm5Config {
  let d = @lm.lm5_config_default()
  @lm.Lm5Config::{
    n_merges: d.n_merges,
    n_ctx: d.n_ctx,
    d: d.d,
    n_states: d.n_states,
    alpha: d.alpha,
    tau: d.tau,
    train_frac: d.train_frac,
    rho: d.rho,
    rho_slow: d.rho_slow,
    w_slow: d.w_slow,
    mix: d.mix,
    gamma: d.gamma,
    t_sup: d.t_sup,
    t_thresh: d.t_thresh,
    topk: d.topk,
    ridge_frac: d.ridge_frac,
    n_cal: d.n_cal,
    cal_iters: d.cal_iters,
    cal_kf: d.cal_kf,
    cal_lr: d.cal_lr,
    cal_damp: d.cal_damp,
    bs_hint: d.bs_hint,
    n_tokens,
    gc: d.gc,
    n_layers,
    n_slots,
    slot_lam: d.slot_lam,
    w_slot,
  }
}

///|
async fn main {
  // 第四輪內部整頓：預訓練軌道暫停（單一開關見 lm/pause.mbt）。
  if !@lm.pretrain_should_start() {
    println(
      "@@PAUSED pretrain=\{@lm.pretrain_paused()} reason=\{@lm.pretrain_pause_reason()}",
    )
    println("@@PAUSED 替代入口：")
    println("\{@lm.pretrain_alternative_entry()}")
    return
  }
  let t_load0 = @env.now()
  // 第六輪（2026-12-21）：pool_a manifest → train split（93 檔，檔序=manifest 序，
  // 確定性）；val 8 檔記錄於 split 檔，待 P3 接入 lm5_val（改語料參數）。
  let paths_all = @corpus.read_list("lm/data/pool_a_manifest.txt")
  let splits = @corpus.read_list("lm/data/pool_a_split.txt")
  let paths = @corpus.filter_split(paths_all, splits, "train")
  let corpus = @corpus.load_texts("lm/data/pool_a", paths)
  let t_load1 = @env.now()
  println(
    "@@CORPUS files=\{paths.length()}/\{paths_all.length()} chars=\{corpus.char_length()} load_ms=\{t_load1 - t_load0}",
  )
  let arena = @markov.arena_new(1 << 22)
  // n_tokens=2,000,000：樣本上限（v5 口徑，docs/archive/PRETRAIN-lllsd.md §4）；
  // pool_a 全量 ~36.5MB，實測 T 與 E 於 P1/P3 定案後再調。
  let cfg = v5_cfg(2000000, 2, 16, 0.05)
  let t0 = @env.now()
  let m = @lm.lm5_pretrain(corpus, cfg, arena)
  let t1 = @env.now()
  println(
    "@@PRETRAIN5 vocab=\{m.vocab} tokens=\{m.tokens.length()} train_n=\{m.train_n} d=\{m.emb.d} hsz=\{m.head.hsz} t_blocks=\{m.t_blocks} t_saves=\{m.t_saves} layers=\{m.n_layers} slots=\{m.slot_k} slot_defect=\{m.slot_defect} mean_rho=\{m.mean_rho} ssm_res_mean=\{m.ssm_res_mean} ms=\{t1 - t0}",
  )
  // 驗證 NLL（Ssm5 狀態，stride=16 抽樣以控制記憶體 ≈ 51MB；
  // mode 0 掃全驗證段）
  let tv0 = @env.now()
  eprintln("@@P8 val start")
  let (nll0, n0) = @lm.lm5_val_nll(m, 0, 16)
  eprintln("@@P9 val mode0 done")
  let (nll1, _) = @lm.lm5_val_nll(m, 1, 16)
  eprintln("@@P10 val mode1 done")
  let (nll2, _) = @lm.lm5_val_nll(m, 2, 16)
  eprintln("@@P11 val mode2 done")
  let tv1 = @env.now()
  println(
    "@@VAL5 nll_unigram=\{nll0} nll_count=\{nll1} nll_proj=\{nll2} val_tokens=\{n0} ms=\{tv1 - tv0}",
  )
  // Ssm5 解碼器取樣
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
  @lm.decoder_enable_action_mask(dc, m.bpe) // ModelActionMask 疊層（§6.2 結構閘＋文法第二道閘）
  @lm.decoder_enable_whitelist(dc, m.bpe) // 生產入口：引用白名單 W_t 硬過濾（§6.4）
  let (c1, c2, c3, c4) = @lm.decoder_consistency(dc, m.mu0)
  let (sm, tm) = @lm.decoder_slice_mass(dc, m.mu0)
  println(
    "@@CONSIST5 c1=\{c1} c2=\{c2} c3=\{c3} c4=\{c4} slice_state_mass=\{sm} slice_tok_mass=\{tm}",
  )
  let (toks, _acts, gmean, c2max, surp) = @lm.decoder_generate(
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
    "@@GEN5 g_mean=\{gmean} c2_max=\{c2max} surp_mean=\{surp} penalties=\{dc.penalties} floods=\{dc.floods}",
  )
  // <think> 主動推理閉環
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
  @lm.decoder_enable_action_mask(dct, m.bpe) // 思考段疊 ModelActionMask（§6.2）
  @lm.decoder_enable_whitelist(dct, m.bpe) // 思考段同白名單（回溯回滾 gstate）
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
  // 推理期線上 NG（快權重）
  let ol = @lm.online_new_for_model5(m)
  let ctx = Array::makei(64, fn(i) { m.tokens[m.train_n + i] })
  let (ob, oa, ocg) = @lm.lm5_online_context_adapt(m, ol, ctx, 3)
  println(
    "@@ONLINE5 loss_before=\{ob} loss_after=\{oa} delta=\{ob - oa} cg_resid=\{ocg} steps=\{ol.steps_done}",
  )
  // eDSL 見證
  let (coarsen, syp, bsr, odsys, zview, gap) = @lm.lm5_edsl_witness(m)
  println(
    "@@EDSL5 coarsen=\{coarsen} sypack=\{syp} bsr=\{bsr} odsys=\{odsys} zview=\{zview} colgen_gap=\{gap}",
  )
  println("@@DONE total_ms=\{@env.now() - t_load0}")
}
