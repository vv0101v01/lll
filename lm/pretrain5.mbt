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
///      商核、@ops.e_coarsen 缺陷）；
///   8) 教師模型：v4 StateDyn 走訓練段 → cnt1 → head1（head_new2）；
///   9) Ssm5 狀態循環（驚奇度門控＋L 層殘差堆疊＋槽庫）：
///        surp_t = −ln Σ_h μ_{t−1}[h]·likes1[h][o_t]（@fep.e_surprise）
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
pub(all) struct Lm5Config {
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
pub fn lm5_config_default() -> Lm5Config {
  Lm5Config::{
    n_merges: 8192,
    n_ctx: 512,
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
    n_tokens: 2000000,
    gc: gate_cfg_default(),
    n_layers: 2,
    n_slots: 16,
    slot_lam: 0.8,
    w_slot: 0.05,
  }
}

///|
/// 第五輪模型聚合。
pub(all) struct LmModel5 {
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
  slot_defect : Double // @ops.e_coarsen(T, π)
  slot_k : Int32
  n_layers : Int32
  sdyn : StateDyn // 教師 StateDyn（v4 動力學；線上 NG 之 μ 序列用）
  ssm_start : Ssm5 // 訓練段結束時的 Ssm5（驗證續跑起點）
  mean_rho : Double // 訓練段平均動態 ρ
  ssm_res_mean : Double // 平均層殘差（last_res）
}

///|
/// 把 Lm5Config 轉為 v4 相容的 LmConfig（供微型測試比較退化等價）。
pub fn lm5_to_v4_config(c : Lm5Config) -> LmConfig {
  LmConfig::{
    n_merges: c.n_merges,
    n_ctx: c.n_ctx,
    d: c.d,
    n_states: c.n_states,
    alpha: c.alpha,
    tau: c.tau,
    ridge: 0.03,
    train_frac: c.train_frac,
    rho: c.rho,
    rho_slow: c.rho_slow,
    w_slow: c.w_slow,
    mix: c.mix,
    gamma: c.gamma,
    t_sup: c.t_sup,
    t_thresh: c.t_thresh,
    topk: c.topk,
    ridge_frac: c.ridge_frac,
    n_cal: c.n_cal,
    cal_iters: c.cal_iters,
    cal_kf: c.cal_kf,
    cal_lr: c.cal_lr,
    cal_damp: c.cal_damp,
    bs_hint: c.bs_hint,
  }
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
  // 3) unigram（訓練段）
  let freq = Array::make(vsz, 0.0)
  for i in 0..<train_n {
    freq[toks[i]] = freq[toks[i]] + 1.0
  }
  let p1 = Array::make(vsz, 0.0)
  let mut fsum = 0.0
  for v in 0..<vsz {
    fsum = fsum + freq[v]
  }
  for v in 0..<vsz {
    p1[v] = (freq[v] + 0.5) / (fsum + 0.5 * vsz.to_double())
  }
  // 4) 上下文列 = 最高頻 csz 個 token
  let csz = if cfg.n_ctx > vsz { vsz } else { cfg.n_ctx }
  let order = Array::makei(vsz, fn(v) { v })
  order.sort_by(fn(a, b) {
    if freq[a] > freq[b] {
      -1
    } else if freq[a] < freq[b] {
      1
    } else {
      a - b
    }
  })
  let ctx_idx : @hashmap.HashMap[Int32, Int32] = @hashmap.HashMap([])
  for j in 0..<csz {
    ctx_idx.set(order[j], j)
  }
  // 5) 共現 vc[v][j]（train_n 前段）
  let vc = Array::makei(vsz, fn(_) { Array::make(csz, 0.0) })
  for i in 0..<(train_n - 1) {
    match ctx_idx.get(toks[i + 1]) {
      Some(j) => vc[toks[i]][j] = vc[toks[i]][j] + 1.0
      None => ()
    }
  }
  let nv = Array::make(vsz, 0.0)
  let nc = Array::make(csz, 0.0)
  for v in 0..<vsz {
    for j in 0..<csz {
      nv[v] = nv[v] + vc[v][j]
      nc[j] = nc[j] + vc[v][j]
    }
  }
  // 6) PPMI
  let ppmi = Array::makei(vsz, fn(_) { Array::make(csz, 0.0) })
  for v in 0..<vsz {
    if nv[v] > 0.0 {
      for j in 0..<csz {
        if vc[v][j] > 0.0 {
          let den = if nv[v] * nc[j] > 1.0e-12 {
            nv[v] * nc[j]
          } else {
            1.0e-12
          }
          let x = @math.ln(vc[v][j] * train_n.to_double() / den)
          if x > 0.0 {
            ppmi[v][j] = x
          }
        }
      }
    }
  }
  // 7) 決定性投影 → 嵌入
  let d = cfg.d
  let scl = 1.0 / d.to_double().sqrt()
  let proj_rng = rng_new(12345UL)
  let om = Array::makei(csz, fn(_) { Array::make(d, 0.0) })
  for j in 0..<csz {
    for k in 0..<d {
      om[j][k] = (2.0 * rng_u01(proj_rng) - 1.0) * scl
    }
  }
  let raw = Array::makei(vsz, fn(_) { Array::make(d, 0.0) })
  for v in 0..<vsz {
    for j in 0..<csz {
      let p = ppmi[v][j]
      if p > 0.0 {
        for k in 0..<d {
          raw[v][k] = raw[v][k] + p * om[j][k]
        }
      }
    }
  }
  let emb = embed_new(arena, vsz, d)
  for v in 0..<vsz {
    let mut n2 = 0.0
    for k in 0..<d {
      n2 = n2 + raw[v][k] * raw[v][k]
    }
    let nn = n2.sqrt()
    if nn > 1.0e-9 {
      for k in 0..<d {
        embed_set(emb, v, k, raw[v][k] / nn)
      }
    }
  }
  // 8) k-means（H 狀態；最遠點初始化）
  let hsz = cfg.n_states
  let cent = Array::makei(hsz, fn(_) { Array::make(d, 0.0) })
  let row_ok = Array::make(vsz, false)
  for v in 0..<vsz {
    let mut n2 = 0.0
    for k in 0..<d {
      let x = embed_get(emb, v, k)
      n2 = n2 + x * x
    }
    row_ok[v] = n2 > 1.0e-18
  }
  let mut first = -1
  for t in 0..<vsz {
    if first < 0 && row_ok[order[t]] {
      first = order[t]
    }
  }
  if first >= 0 {
    for k in 0..<d {
      cent[0][k] = embed_get(emb, first, k)
    }
  }
  let bestsim = Array::make(vsz, -1.0e300)
  for v in 0..<vsz {
    let mut ip = 0.0
    for k in 0..<d {
      ip = ip + embed_get(emb, v, k) * cent[0][k]
    }
    bestsim[v] = ip
  }
  for h in 1..<hsz {
    let mut bestv = -1
    let mut bests = -1.0e300
    for v in 0..<vsz {
      if row_ok[v] {
        let score = (1.0 - bestsim[v]) * (freq[v] + 1.0).sqrt()
        if score > bests {
          bests = score
          bestv = v
        }
      }
    }
    if bestv >= 0 {
      for k in 0..<d {
        cent[h][k] = embed_get(emb, bestv, k)
      }
      for v in 0..<vsz {
        let mut ip = 0.0
        for k in 0..<d {
          ip = ip + embed_get(emb, v, k) * cent[h][k]
        }
        if ip > bestsim[v] {
          bestsim[v] = ip
        }
      }
    }
  }
  let assign = Array::make(vsz, 0)
  for _it in 0..<10 {
    for v in 0..<vsz {
      let mut bi = 0
      let mut bs = -1.0e300
      for h in 0..<hsz {
        let mut ip = 0.0
        for k in 0..<d {
          ip = ip + embed_get(emb, v, k) * cent[h][k]
        }
        let jit = ((v * 131 + h * 17) % 997).to_double() * 1.0e-9
        let s = ip + jit
        if s > bs {
          bs = s
          bi = h
        }
      }
      assign[v] = bi
    }
    for h in 0..<hsz {
      let acc = Array::make(d, 0.0)
      let mut cnt_h = 0
      for v in 0..<vsz {
        if assign[v] == h {
          cnt_h = cnt_h + 1
          for k in 0..<d {
            acc[k] = acc[k] + embed_get(emb, v, k)
          }
        }
      }
      if cnt_h > 0 {
        let mut n2 = 0.0
        for k in 0..<d {
          n2 = n2 + acc[k] * acc[k]
        }
        let nn = n2.sqrt()
        if nn > 1.0e-9 {
          for k in 0..<d {
            cent[h][k] = acc[k] / nn
          }
        }
      }
    }
  }
  // 9) 軟門控 gate
  let gate_rows = Array::make(vsz * hsz, 0.0)
  for v in 0..<vsz {
    let lg = Array::make(hsz, 0.0)
    let mut mx = -1.0e300
    for h in 0..<hsz {
      let mut ip = 0.0
      for k in 0..<d {
        ip = ip + embed_get(emb, v, k) * cent[h][k]
      }
      let l = ip / cfg.tau
      lg[h] = l
      if l > mx {
        mx = l
      }
    }
    let mut z = 0.0
    for h in 0..<hsz {
      let e = @math.exp(lg[h] - mx)
      gate_rows[v * hsz + h] = e
      z = z + e
    }
    if z > 0.0 {
      for h in 0..<hsz {
        gate_rows[v * hsz + h] = gate_rows[v * hsz + h] / z
      }
    }
  }
  let gate = @markov.mk_flat(vsz, hsz, gate_rows)
  // 10) 過渡核 T（v4 配方：leaky xf 支撐累積）
  let tsup = cfg.t_sup
  let tsup_sel : Array[Array[Int32]] = Array::makei(vsz, fn(o) {
    let sel : Array[Int32] = []
    for h in 0..<hsz {
      if @markov.at(gate, o, h) > tsup {
        sel.push(h)
      }
    }
    sel
  })
  let tf = Array::make(hsz * hsz, 0.0)
  let xf = Array::make(hsz, 0.0)
  for i in 0..<(train_n - 1) {
    let u = gate_vec(gate, toks[i], hsz)
    for h in 0..<hsz {
      xf[h] = cfg.rho * xf[h] + (1.0 - cfg.rho) * u[h]
    }
    let sx : Array[Int32] = []
    for h in 0..<hsz {
      if xf[h] > tsup {
        sx.push(h)
      }
    }
    if sx.length() > 0 {
      let sel = tsup_sel[toks[i + 1]]
      if sel.length() > 0 {
        for a in 0..<sx.length() {
          let ia = sx[a]
          let xa = xf[ia]
          for b in 0..<sel.length() {
            tf[ia * hsz + sel[b]] = tf[ia * hsz + sel[b]] +
              xa * gate_rows[toks[i + 1] * hsz + sel[b]]
          }
        }
      }
    }
  }
  let tt = Array::make(hsz * hsz, 0.0)
  let tmp = Array::make(hsz, 0.0)
  for i in 0..<hsz {
    let mut rs = 0.0
    for j in 0..<hsz {
      rs = rs + tf[i * hsz + j]
    }
    let mut rs2 = 0.0
    for j in 0..<hsz {
      let v = if rs > 0.0 { tf[i * hsz + j] / rs } else { 0.0 }
      tmp[j] = if v > cfg.t_thresh { v } else { 0.0 }
      rs2 = rs2 + tmp[j]
    }
    for j in 0..<hsz {
      tt[j * hsz + i] = if rs2 > 0.0 { tmp[j] / rs2 } else { 0.0 }
    }
  }
  if big {
    eprintln("@@P4 tt done")
  }
  // 11) 教師（v4 StateDyn）：cnt1 → head1
  let sdyn = state_dyn_new(
    hsz,
    cfg.rho,
    cfg.rho_slow,
    cfg.w_slow,
    cfg.mix,
    cfg.gamma,
    tt,
    cfg.bs_hint,
  )
  let (t_blocks, _tv, t_saves) = state_bsr_audit(sdyn)
  let cnt1 = Array::makei(hsz, fn(_) { Array::make(vsz, 0.0) })
  for i in 0..<(train_n - 1) {
    let u = gate_vec(gate, toks[i], hsz)
    let mu = state_step(sdyn, u)
    let ov = toks[i + 1]
    for h in 0..<hsz {
      let mh = mu[h]
      if mh > 0.0 {
        cnt1[h][ov] = cnt1[h][ov] + mh
      }
    }
  }
  let h2cfg = Head2Cfg::{
    topk: cfg.topk,
    ridge_frac: cfg.ridge_frac,
    n_cal: cfg.n_cal,
    cal_iters: cfg.cal_iters,
    cal_kf: cfg.cal_kf,
    cal_lr: cfg.cal_lr,
    cal_damp: cfg.cal_damp,
  }
  let head1 = head_new2(cnt1, p1, emb.tab, cfg.alpha, h2cfg)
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
  let one1 = Array::make(1, 0.0)
  for i in 0..<(train_n - 1) {
    let o = toks[i]
    // 驚奇度：surp = −ln Σ_h prev_mu[h]·likes1[h][o]
    let mut pm = 0.0
    for h in 0..<hsz {
      pm = pm + prev_mu[h] * @markov.at(head1.likes[h], 0, o)
    }
    let pmc = if pm > 1.0e-300 { pm } else { 1.0e-300 }
    one1[0] = if pmc > 1.0 { 1.0 } else { pmc }
    let surp = @fep.e_surprise(@markov.mk_flat(1, 1, one1), 0)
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
    let mut pm = 0.0
    for h in 0..<hsz {
      pm = pm + prev_mu[h] * @markov.at(head1.likes[h], 0, o)
    }
    let pmc = if pm > 1.0e-300 { pm } else { 1.0e-300 }
    one1[0] = if pmc > 1.0 { 1.0 } else { pmc }
    let surp = @fep.e_surprise(@markov.mk_flat(1, 1, one1), 0)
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
    slot_k: cfg.n_slots,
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
  let one1 = Array::make(1, 0.0)
  let mut i = m.train_n
  while i + 1 < nt {
    let o = m.tokens[i]
    let mut pm = 0.0
    for h in 0..<hsz {
      pm = pm + prev_mu[h] * @markov.at(m.head1.likes[h], 0, o)
    }
    let pmc = if pm > 1.0e-300 { pm } else { 1.0e-300 }
    one1[0] = if pmc > 1.0 { 1.0 } else { pmc }
    let surp = @fep.e_surprise(@markov.mk_flat(1, 1, one1), 0)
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
      tot = tot - @math.ln(if p > 1.0e-300 { p } else { 1.0e-300 })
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
    if mode == 0 {
      p = m.p1[o]
    } else {
      let use_proj = mode == 2
      for h in 0..<hsz {
        let mh = mus[k * hsz + h]
        if mh > 0.0 {
          let row = if use_proj {
            m.head.likes_proj[h]
          } else {
            m.head.likes[h]
          }
          p = p + mh * @markov.at(row, 0, o)
        }
      }
    }
    tot = tot - @math.ln(if p > 1.0e-300 { p } else { 1.0e-300 })
  }
  (tot / n.to_double(), n)
}

///|
/// 模型機制審計：回傳 (t_blocks, t_saves, slot_defect, n_layers, mean_rho)。
pub fn lm5_audit(m : LmModel5) -> (Int32, Bool, Double, Int32, Double) {
  (m.t_blocks, m.t_saves, m.slot_defect, m.n_layers, m.mean_rho)
}

///|
/// 第五輪端到端線上 NG：以 lm5 模型（教師 StateDyn）在 ctx 上建 (μ, 目標)，
/// 執行 steps 步 @fep.e_sypack 線上自然梯度（快權重 ΔW）。
pub fn lm5_online_context_adapt(
  m : LmModel5,
  ol : OnlineNg,
  ctx : Array[Int32],
  steps : Int32,
) -> (Double, Double, Double) {
  let hs = m.head.hsz
  let n = ctx.length() - 1
  if n <= 0 {
    return (0.0, 0.0, 0.0)
  }
  let sd = state_dyn_clone(m.sdyn)
  let mus = Array::make(n * hs, 0.0)
  let tgts = Array::make(n, 0)
  for i in 0..<n {
    let mu = state_step(sd, gate_vec(m.gate, ctx[i], hs))
    for h in 0..<hs {
      mus[i * hs + h] = mu[h]
    }
    tgts[i] = ctx[i + 1]
  }
  online_adapt(ol, m.head, mus, n, tgts, steps)
}

///|
/// 第五輪 eDSL 見證（高階＋底層語法全體檢）：回傳
/// (coarsen 缺陷, sypack 殘差, bsr 殘差, odsys 殘差, zview 殘差, colgen 間隙)。
/// 任一 ≈ 0 即語法在管線中生效且等值。
pub fn lm5_edsl_witness(
  m : LmModel5,
) -> (Double, Double, Double, Double, Double, Double) {
  // @ops.e_coarsen：槽庫粗粒化缺陷（以 T 重建）
  let hsz = m.head.hsz
  let tk = @markov.mk_flat(
    hsz,
    hsz,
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
    Some(sb) => @ops.e_coarsen(tk, sb.part)
    None => 0.0
  }
  // @fep.e_sypack：線上 NG 的 packed CG 解殘差（對線上層的 Fisher 近似）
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
  let fx = @fep.e_sypack(fpack, d, probe)
  let mut syp = 0.0
  for i in 0..<d {
    let mut acc = 0.0
    for j in 0..<d {
      acc = acc + full[i * d + j] * probe[j]
    }
    let e = (fx[i] - acc).abs()
    if e > syp {
      syp = e
    }
  }
  // @sheaf.e_bsr / @ops.e_odsys / @sheaf.e_zview：Ssm5 堆疊審計
  let s5 = ssm5_clone(m.ssm_start)
  let (bsr, odsys, zview) = ssm5_audit(s5)
  // @ops.e_colgen：一個小 LP 的憑證間隙（與 world 同型）
  let lp = @ops.mk_lp(2, 3, [1.0, 1.0, 0.0, 0.0, 0.5, 1.0], [1.0, 0.5], [
    2.0, 1.5, 0.0,
  ])
  let (_obj, _opt, gap) = @ops.e_colgen(lp, [0, 2], 16)
  (coarsen, syp, bsr, odsys, zview, gap)
}
