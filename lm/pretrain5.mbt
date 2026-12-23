///|
/// ================================================================
/// ⑫ 第五輪預訓練管線（BPE 8192 × 77MB 語料 × Ssm5 狀態機）
/// ---------------------------------------------------------------
/// 流程（全部 MoonBit；無 Python 參照）：
///   1) bpe_word_freq（串流預分詞計頻）→ bpe_train_freq（8192 merges）；
///   2) bpe_encode_prefix（前 n_tokens 個 token；其餘語料不進訓練）；
///   3) PPMI（右向、top-csz 上下文）→ LCG 投影嵌入 d=128；
///   4) k-means（H=256，最遠點＋jitter 平手）；
///   5) 軟門控 gate = softmax(cos/τ)；
///   6) 過渡核 T（v4 配方：leaky xf 支撐累積 → 列歸一＋閾值稀疏）；
///   7) 槽庫（slot_bank_from_tt：T 列 k-means 分 K 槽 → @ops.coarsen_kernel
///      商核、@ops.coarsening_residual 缺陷）；
///   8) 教師模型：v4 StateDyn 走訓練段 → cnt1 → head1（head_new2）；
///   9) Ssm5 狀態循環（驚奇度門控＋L 層殘差堆疊＋槽庫）：
///        surp_t = −ln Σ_h μ_{t−1}[h]·likes1[h][o_t]（@fep.surprisal）
///        μ_t = ssm5_step(u_t, surp_t)；cnt2[h][o_{t+1}] += μ_t[h]；
///   10) head2 = head_new2(cnt2)（截斷嶺＋NG 校準）；mu0 = 訓練段平均 μ；
///   11) 驗證段以 Ssm5 克隆續跑（lm5_val_nll：unigram／計數／投影）。
/// 不變量（pretrain5_test.mbt）：
///   T-lm-p5-1 退化等價：L=1、無槽庫、gc.rho_min=gc.rho_max=ρ →
///              lm5 與 v4 lm_pretrain 同語料同設定之 vocab/tokens/val NLL 相同。
///   T-lm-p5-2 機制審計：槽缺陷 = e_coarsen；BSR 殘差 ≈ 0；層殘差 ≥ 0。
///   T-lm-p5-3 詞表與 token：vocab = bpe_vocab + 1；BPE 8192 於小語料截斷。
/// ================================================================

///|
pub struct Lm5Config {
  n_merges : Int32
  n_ctx : Int32
  d : Int32
  n_states : Int32
  alpha : Double
  tau : Double
  train_frac : Double
  rho : Double // T 估計（v4 配方）之 leaky
  rho_slow : Double
  w_slow : Double
  mix : Double
  gamma : Double
  t_sup : Double
  t_thresh : Double
  topk : Int32
  ridge_frac : Double
  n_cal : Int32
  cal_iters : Int32
  cal_kf : Int32
  cal_lr : Double
  cal_damp : Double
  bs_hint : Int32
  n_tokens : Int32 // 編碼上限（0 = 全語料）
  gc : GateCfg // 驚奇度門控
  n_layers : Int32 // 殘差堆疊層數 L（2..4）
  n_slots : Int32 // 慢層槽數 K（0 = 無槽庫）
  slot_lam : Double
  w_slot : Double
}

///|
/// 省略的參數取預設值；不合法的組合即中止。
pub fn Lm5Config::Lm5Config(
  n_merges~ : Int32 = merges_for_vocab(brain2_vocab()),
  n_ctx~ : Int32 = 512,
  d~ : Int32 = 128,
  n_states~ : Int32 = 256,
  alpha~ : Double = 4.0,
  tau~ : Double = 0.08,
  train_frac~ : Double = 0.8,
  rho~ : Double = 0.1,
  rho_slow~ : Double = 0.02,
  w_slow~ : Double = 0.5,
  mix~ : Double = 0.1,
  gamma~ : Double = 0.1,
  t_sup~ : Double = 1.0e-3,
  t_thresh~ : Double = 0.15,
  topk~ : Int32 = 256,
  ridge_frac~ : Double = 0.03,
  n_cal~ : Int32 = 32,
  cal_iters~ : Int32 = 3,
  cal_kf~ : Int32 = 128,
  cal_lr~ : Double = 0.5,
  cal_damp~ : Double = 0.05,
  bs_hint~ : Int32 = 8,
  n_tokens~ : Int32 = 2000000,
  gc~ : GateCfg = GateCfg(),
  n_layers~ : Int32 = 2,
  n_slots~ : Int32 = 16,
  slot_lam~ : Double = 0.8,
  w_slot~ : Double = 0.05,
) -> Lm5Config {
  guard n_ctx >= 1 && d >= 1 && n_states >= 1 && n_layers >= 1 && bs_hint >= 1 else {
    abort("Lm5Config: sizes must be >= 1")
  }
  guard n_merges >= 0 && n_tokens >= 0 && n_slots >= 0 else {
    abort("Lm5Config: counts must be >= 0")
  }
  guard tau > 0.0 && train_frac > 0.0 && train_frac <= 1.0 else {
    abort("Lm5Config: need tau > 0 and train_frac in (0, 1]")
  }
  {
    n_merges,
    n_ctx,
    d,
    n_states,
    alpha,
    tau,
    train_frac,
    rho,
    rho_slow,
    w_slow,
    mix,
    gamma,
    t_sup,
    t_thresh,
    topk,
    ridge_frac,
    n_cal,
    cal_iters,
    cal_kf,
    cal_lr,
    cal_damp,
    bs_hint,
    n_tokens,
    gc,
    n_layers,
    n_slots,
    slot_lam,
    w_slot,
  }
}

///|
/// 第五輪模型聚合。
pub struct LmModel5 {
  bpe : BpeModel
  tokens : Array[Int32]
  emb : Embed
  gate : @markov.Kernel
  mu0 : Array[Double]
  p1 : Array[Double]
  head1 : Head // 教師（v4 狀態循環的計數似然）
  head : Head // v5（Ssm5 狀態循環的計數似然）
  train_n : Int32
  vocab : Int32
  tt : Array[Double]
  t_blocks : Int32
  t_saves : Bool
  slot_defect : Double // @ops.coarsening_residual(T, π)
  slot_k : Int32
  n_layers : Int32
  sdyn : StateDyn // 教師 StateDyn（v4 動力學；線上 NG 之 μ 序列用）
  ssm_start : Ssm5 // 訓練段結束時的 Ssm5（驗證續跑起點）
  mean_rho : Double // 訓練段平均動態 ρ
  ssm_res_mean : Double // 平均層殘差（last_res）
}

///|
/// 第五輪預訓練主流程。
pub fn lm5_pretrain(
  corpus : String,
  cfg : Lm5Config,
  arena : @markov.Arena,
) -> LmModel5 {
  // 1) BPE（串流頻次 + 增量訓練）
  let big = corpus.char_length() > 300000
  let (wf, _np) = bpe_word_freq(corpus)
  if big {
    eprintln("@@P1 wordfreq done")
  }
  let bpe = bpe_train_freq(wf, cfg.n_merges)
  if big {
    eprintln("@@P2 bpe done merges=\{bpe.merges.length()}")
  }
  let vsz = bpe_vocab(bpe) + 1
  // 2) 編碼前 n_tokens
  let (toks, _nchars) = if cfg.n_tokens > 0 {
    bpe_encode_prefix(corpus, bpe, cfg.n_tokens)
  } else {
    let ts : Array[Int32] = []
    let (norm, _st) = normalizeText(corpus)
    for p in preTokenize(norm) {
      for id in bpe_encode_piece(bpe, p) {
        ts.push(id)
      }
    }
    (ts, corpus.char_length())
  }
  let nt = toks.length()
  if big {
    eprintln("@@P3 encode done tokens=\{nt}")
  }
  let train_n = (nt.to_double() * cfg.train_frac).to_int()
  // 3–10) unigram、嵌入、狀態、門控、過渡核（與 lm_pretrain 共用）
  let base = pretrain_base(
    toks,
    train_n,
    vsz,
    n_ctx=cfg.n_ctx,
    d=cfg.d,
    n_states=cfg.n_states,
    tau=cfg.tau,
    rho=cfg.rho,
    t_sup=cfg.t_sup,
    t_thresh=cfg.t_thresh,
    arena~,
  )
  let { p1, emb, hsz, gate, tt, .. } = base
  if big {
    eprintln("@@P4 tt done")
  }
  // 11) 教師（v4 StateDyn）→ head1
  let h2cfg = Head2Cfg(
    topk=cfg.topk,
    ridge_frac=cfg.ridge_frac,
    n_cal=cfg.n_cal,
    cal_iters=cfg.cal_iters,
    cal_kf=cfg.cal_kf,
    cal_lr=cfg.cal_lr,
    cal_damp=cfg.cal_damp,
  )
  let (sdyn, t_blocks, t_saves, head1) = pretrain_teacher(
    base,
    toks,
    train_n,
    vsz,
    rho=cfg.rho,
    rho_slow=cfg.rho_slow,
    w_slow=cfg.w_slow,
    mix=cfg.mix,
    gamma=cfg.gamma,
    bs_hint=cfg.bs_hint,
    alpha=cfg.alpha,
    h2cfg~,
  )
  if big {
    eprintln("@@P5 head1 done")
  }
  // 12) 槽庫（@ops.coarsen_kernel / e_coarsen）
  let bank = if cfg.n_slots > 0 && cfg.w_slot > 0.0 {
    slot_bank_from_tt(hsz, cfg.n_slots, tt, cfg.slot_lam, cfg.w_slot)
  } else {
    None
  }
  let slot_defect = match bank {
    Some(sb) => sb.defect
    None => 0.0
  }
  if big {
    eprintln("@@P6 bank done defect=\{slot_defect}")
  }
  // 13) Ssm5 狀態循環（教師驚奇度門控）
  let ssm = ssm5_new(
    hsz,
    cfg.n_layers,
    cfg.gc,
    cfg.rho_slow,
    cfg.w_slow,
    cfg.mix,
    cfg.gamma,
    tt,
    cfg.bs_hint,
    bank,
  )
  let cnt2 = Array::makei(hsz, fn(_) { Array::make(vsz, 0.0) })
  let mu0 = Array::make(hsz, 0.0)
  let mut mean_rho = 0.0
  let mut res_sum = 0.0
  let mut prev_mu = Array::make(hsz, 0.0)
  for h in 0..<hsz {
    prev_mu[h] = 1.0 / hsz.to_double()
  }
  for i in 0..<(train_n - 1) {
    let o = toks[i]
    let surp = head_mix_surprisal(head1, prev_mu, o)
    let u = gate_vec(gate, o, hsz)
    let mu = ssm5_step(ssm, u, surp)
    let ov = toks[i + 1]
    for h in 0..<hsz {
      let mh = mu[h]
      if mh > 0.0 {
        cnt2[h][ov] = cnt2[h][ov] + mh
        mu0[h] = mu0[h] + mh
      }
    }
    mean_rho = mean_rho + ssm.rho_last
    res_sum = res_sum + ssm.last_res
    prev_mu = mu
  }
  // 補最後一步（tok[train_n−1]），使驗證首步狀態連續；並存 ssm 起點
  if train_n >= 1 && train_n <= nt {
    let o = toks[train_n - 1]
    let surp = head_mix_surprisal(head1, prev_mu, o)
    let u = gate_vec(gate, o, hsz)
    let _ = ssm5_step(ssm, u, surp)
  }
  let ssm_start = ssm5_clone(ssm)
  // 正規化 mu0
  let mut mz = 0.0
  for h in 0..<hsz {
    mz = mz + mu0[h]
  }
  if mz > 0.0 {
    for h in 0..<hsz {
      mu0[h] = mu0[h] / mz
    }
  }
  if big {
    eprintln("@@P7 ssm loop done")
  }
  // 14) head（Ssm5 狀態）
  let head = head_new2(cnt2, p1, emb.tab, cfg.alpha, h2cfg)
  let tn = if train_n > 1 { (train_n - 1).to_double() } else { 1.0 }
  LmModel5::{
    bpe,
    tokens: toks,
    emb,
    gate,
    mu0,
    p1,
    head1,
    head,
    train_n,
    vocab: vsz,
    tt,
    t_blocks,
    t_saves,
    slot_defect,
    slot_k: match bank {
      Some(sb) => sb.k
      None => cfg.n_slots
    },
    n_layers: cfg.n_layers,
    sdyn,
    ssm_start,
    mean_rho: mean_rho / tn,
    ssm_res_mean: res_sum / tn,
  }
}

///|
/// 驗證段狀態序列（Ssm5 自 ssm_start 續跑；驚奇度以 m.head1 評估）。
/// 對齊：val 步 k 對應 token 位置 i = train_n + k，以 toks[i] 之 gate 為輸入，
/// μ_k 用以預測 toks[i+1]。
pub fn lm5_val_states(
  m : LmModel5,
  stride : Int32,
) -> (Array[Double], Array[Int32]) {
  let nt = m.tokens.length()
  let hsz = m.head.hsz
  let ssm = ssm5_clone(m.ssm_start)
  let mus : Array[Double] = []
  let tgts : Array[Int32] = []
  let mut prev_mu = Array::makei(hsz, fn(h) { m.mu0[h] })
  let mut i = m.train_n
  while i + 1 < nt {
    let o = m.tokens[i]
    let surp = head_mix_surprisal(m.head1, prev_mu, o)
    let u = gate_vec(m.gate, o, hsz)
    let mu = ssm5_step(ssm, u, surp)
    if (i - m.train_n) % stride == 0 {
      for h in 0..<hsz {
        mus.push(mu[h])
      }
      tgts.push(m.tokens[i + 1])
    }
    prev_mu = mu
    i = i + 1
  }
  (mus, tgts)
}

///|
/// 驗證 NLL（nats/token）：mode 0=unigram、1=計數似然混合、2=投影似然混合。
pub fn lm5_val_nll(
  m : LmModel5,
  mode : Int32,
  stride : Int32,
) -> (Double, Int32) {
  // mode 0（unigram）不需狀態序列：直接掃描驗證段（省 256× 記憶體）
  if mode == 0 {
    let nt = m.tokens.length()
    let mut tot = 0.0
    let mut n = 0
    let mut i = m.train_n
    while i + 1 < nt {
      let o = m.tokens[i + 1]
      let p = m.p1[o]
      tot = tot - @math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p })
      n = n + 1
      i = i + 1
    }
    if n == 0 {
      return (0.0, 0)
    }
    return (tot / n.to_double(), n)
  }
  let (mus, tgts) = lm5_val_states(m, stride)
  let hsz = m.head.hsz
  let n = tgts.length()
  if n == 0 {
    return (0.0, 0)
  }
  let mut tot = 0.0
  for k in 0..<n {
    let o = tgts[k]
    let mut p = 0.0
    // mode ≠ 0（0 已於上方早退）：計數／投影似然混合
    let use_proj = mode == 2
    for h in 0..<hsz {
      let mh = mus[k * hsz + h]
      if mh > 0.0 {
        let row = if use_proj { m.head.likes_proj[h] } else { m.head.likes[h] }
        p = p + mh * @markov.at(row, 0, o)
      }
    }
    tot = tot - @math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p })
  }
  (tot / n.to_double(), n)
}

///|
/// 感知狀態遞推（不讀 w_loss——感知更新不受遮）：ctx → (mus, tgts, n)。
fn lm5_online_ctx_states(
  m : LmModel5,
  ctx : Array[Int32],
) -> (Array[Double], Array[Int32], Int32) {
  let hs = m.head.hsz
  let n = ctx.length() - 1
  let sd = state_dyn_clone(m.sdyn)
  let mus = Array::make(if n > 0 { n * hs } else { 0 }, 0.0)
  let tgts = Array::make(if n > 0 { n } else { 0 }, 0)
  for i in 0..<n {
    let mu = state_step(sd, gate_vec(m.gate, ctx[i], hs))
    for h in 0..<hs {
      mus[i * hs + h] = mu[h]
    }
    tgts[i] = ctx[i + 1]
  }
  (mus, tgts, n)
}

///|
/// 第五輪端到端線上 NG：以 lm5 模型（教師 StateDyn）在 ctx 上建 (μ, 目標)，
/// 執行 steps 步 @fep.sypack_matvec 線上自然梯度（快權重 ΔW）。
pub fn lm5_online_context_adapt(
  m : LmModel5,
  ol : OnlineNg,
  ctx : Array[Int32],
  steps : Int32,
) -> (Double, Double, Double) {
  let (mus, tgts, n) = lm5_online_ctx_states(m, ctx)
  if n <= 0 {
    return (0.0, 0.0, 0.0)
  }
  online_adapt(ol, m.head, mus, n, tgts, steps)
}

///|
/// 同上，但 loss 層帶 `w_loss`（長度須 ≥ n）：遮罩段（runtime 注入的
/// 工具/環境整段）w=0 → 不產生 loss/梯度；μ 仍由 `lm5_online_ctx_states`
/// 逐 token 推進（感知更新不受遮）。生產入口 train/main 走無遮罩版
/// （內部即 w≡1 的同一條加權路徑）。
pub fn lm5_online_context_adapt_w(
  m : LmModel5,
  ol : OnlineNg,
  ctx : Array[Int32],
  steps : Int32,
  w_loss : Array[Double],
) -> (Double, Double, Double) {
  let (mus, tgts, n) = lm5_online_ctx_states(m, ctx)
  if n <= 0 {
    return (0.0, 0.0, 0.0)
  }
  online_adapt_w(ol, m.head, mus, n, tgts, w_loss, steps)
}

///|
/// 第五輪 eDSL 見證（高階＋底層語法全體檢）：回傳
/// (coarsen 缺陷, sypack 殘差, bsr 殘差, odsys 殘差, zview 殘差, colgen 間隙)。
/// 任一 ≈ 0 即語法在管線中生效且等值。
pub fn lm5_edsl_witness(
  m : LmModel5,
) -> (Double, Double, Double, Double, Double, Double) {
  // @ops.coarsening_residual：槽庫粗粒化缺陷（以 T 重建）
  let hsz = m.head.hsz
  let tk = @markov.Kernel::flat(
    rows=hsz,
    cols=hsz,
    Array::makei(hsz * hsz, fn(idx) {
      let i = idx / hsz
      let j = idx % hsz
      m.tt[j * hsz + i]
    }),
  )
  let bank = slot_bank_from_tt(
    hsz,
    if m.slot_k > 0 {
      m.slot_k
    } else {
      8
    },
    m.tt,
    0.8,
    0.25,
  )
  let coarsen = match bank {
    Some(sb) => @ops.coarsening_residual(tk, sb.part)
    None => 0.0
  }
  // @fep.sypack_matvec：線上 NG 的 packed CG 解殘差（對線上層的 Fisher 近似）
  let ol = online_new_for_model5(m)
  let d = ol.d
  let full = Array::make(d * d, 0.0)
  for a in 0..<d {
    for b in 0..<d {
      full[a * d + b] = if a == b {
        1.0
      } else {
        0.01 / (1 + a + b).to_double()
      }
    }
  }
  let fpack = @fep.sypack_pack(full, d)
  let probe = Array::makei(d, fn(i) { 1.0 / (i + 1).to_double() })
  let fx = @fep.sypack_matvec(fpack, d, probe)
  let mut syp = 0.0
  for i in 0..<d {
    let mut acc = 0.0
    for j in 0..<d {
      acc = acc + full[i * d + j] * probe[j]
    }
    let e = (fx[i] - acc).abs()
    if e > syp || e.is_nan() {
      syp = e
    }
  }
  // @sheaf.bsr_residual / @ops.series_associative_residual / @sheaf.ZView：Ssm5 堆疊審計
  let s5 = ssm5_clone(m.ssm_start)
  let (bsr, odsys, zview) = ssm5_audit(s5)
  // @ops.cg_solve：一個小 LP 的憑證間隙（與 world 同型）
  let lp = @ops.Lp(a=[1.0, 1.0, 0.0, 0.0, 0.5, 1.0], b=[1.0, 0.5], c=[
    2.0, 1.5, 0.0,
  ])
  let gap = @ops.cg_certificate_gap(lp, @ops.cg_solve(lp, [0, 2], 16))
  (coarsen, syp, bsr, odsys, zview, gap)
}
