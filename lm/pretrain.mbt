///|
/// ================================================================
/// 預訓練管線（第四輪）：語料 → 正規化 → 預分詞（含特殊 token）→
/// BPE(2048) → 共現統計 → PPMI+隨機投影嵌入（d=128）→ k-means 語意狀態
/// （H=256，確定性 jitter 平手破除）→ 軟門控 → leaky 多詞上下文狀態
/// （OpenSys 串聯＋BSR；遺忘因子 ρ）→ 過渡核 T（稀疏回饋）→
/// 計數似然 → 截斷嶺迴歸投影頭＋自然梯度校準 → 解碼評估。
/// ---------------------------------------------------------------
/// 設計目標：全部運算僅依賴 markov 庫（Arena 嵌入、zc_matmul_into 投影、
/// @fep.g_expect 解碼、@ops.odsys 串聯、@sheaf.bsr 稀疏）與 std core；
/// 訓練結果決定性（無亂數依賴排序）。
/// 切分：前 80% token 作訓練、後 20% 作驗證（NLL 比較：unigram／計數似然／
/// 投影似然；第四輪均以 leaky 多詞狀態 μ 評估）。
/// 超參數預設（與行為驗證過的 Python 原型相同）：
///   n_merges=merges_for_vocab(16384)（Brain-1 詞表 16,384）, n_ctx=128, d=128, n_states=256, alpha=4, tau=0.08,
///   rho=0.1（快層遺忘）, rho_slow=0.02（慢層）, w_slow=0.5, mix=0.1,
///   gamma=0.1（過渡回饋）, t_sup=1e-3（T 累積支撐）, t_thresh=0.15,
///   topk=256, ridge_frac=0.03, n_cal=32, cal_iters=3, cal_kf=128,
///   cal_lr=0.5, cal_damp=0.05, bs_hint=8, train_frac=0.8。
/// 原型實測（Alice 整本、wasm release）：unigram 4.1114；
///   gate-only 計數 3.5107（舊 v1 單詞狀態的加碼對照）；
///   leaky 級聯計數 3.5161（stride 3）／3.4747（stride 1）；
///   截斷嶺投影 3.6790（stride 3）；NG 校準投影 3.6176。
///   ⚠ 需注意：級聯/回饋未改善 held-out NLL（vs gate-only 3.5107），
///   是為多詞上下文與遺忘語意所付的代價（見 README「失敗與權衡」）。

///|
/// 預訓練超參數（第四輪擴充）。
pub struct LmConfig {
  n_merges : Int32
  n_ctx : Int32 // PPMI 上下文列數 csz
  d : Int32 // 嵌入維度
  n_states : Int32 // 隱狀態數 hsz
  alpha : Double // 平滑
  tau : Double // 門控溫度
  ridge : Double // （相容保留；head_new 用）嶺係數
  train_frac : Double
  rho : Double // 快層遺忘因子（leaky）
  rho_slow : Double // 慢層遺忘因子
  w_slow : Double // 慢層輸出混合權
  mix : Double // μ = (1−mix)·u + mix·y
  gamma : Double // 過渡回饋強度
  t_sup : Double // T 累積支撐閾值
  t_thresh : Double // T 稀疏閾值（行歸一後）
  topk : Int32 // 截斷嶺 top-K token
  ridge_frac : Double // 相對嶺
  n_cal : Int32 // NG 校準狀態數
  cal_iters : Int32
  cal_kf : Int32
  cal_lr : Double
  cal_damp : Double
  bs_hint : Int32 // BSR 塊邊長提示
}

///|
/// 省略的參數取預設值；不合法的組合即中止。
pub fn LmConfig::LmConfig(
  n_merges~ : Int32 = merges_for_vocab(brain1_vocab()),
  n_ctx~ : Int32 = 128,
  d~ : Int32 = 128,
  n_states~ : Int32 = 256,
  alpha~ : Double = 4.0,
  tau~ : Double = 0.08,
  ridge~ : Double = 0.03,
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
) -> LmConfig {
  guard n_ctx >= 1 && d >= 1 && n_states >= 1 && bs_hint >= 1 && n_merges >= 0 else {
    abort("LmConfig: sizes must be >= 1 and n_merges >= 0")
  }
  guard tau > 0.0 && train_frac > 0.0 && train_frac <= 1.0 else {
    abort("LmConfig: need tau > 0 and train_frac in (0, 1]")
  }
  {
    n_merges,
    n_ctx,
    d,
    n_states,
    alpha,
    tau,
    ridge,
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
  }
}

///|
/// 預訓練結果聚合（第四輪）。
pub struct LmModel {
  bpe : BpeModel
  tokens : Array[Int32]
  emb : Embed // Arena 上的 vsz×d 嵌入
  gate : @markov.Kernel // vsz×hsz 軟門控
  mu0 : Array[Double] // 1×hsz 長期狀態分佈（驗證/訓練段平均）
  p1 : Array[Double] // vsz unigram
  head : Head
  train_n : Int32
  vocab : Int32
  stdyn : StateDyn // leaky 級聯狀態動力學（含 OpenSys 串聯＋BSR）
  tt : Array[Double] // Tᵀ（hsz×hsz；由訓練段統計、行歸一＋閾值稀疏）
  t_blocks : Int32 // BSR 非零塊數（審計）
  t_saves : Bool // BSR 是否省存儲
}

///|
/// 由 gate 取 token 的狀態分佈 u（長 hsz，拷貝；行歸一防禦）。
fn gate_vec(gate : @markov.Kernel, tok : Int32, hsz : Int32) -> Array[Double] {
  let u = Array::make(hsz, 0.0)
  let mut z = 0.0
  for h in 0..<hsz {
    let g = @markov.at(gate, tok, h)
    u[h] = g
    z = z + g
  }
  if z > 0.0 {
    for h in 0..<hsz {
      u[h] = u[h] / z
    }
  }
  u
}

///|
/// lm_pretrain／lm5_pretrain 共用前段之結果。
priv struct PretrainBase {
  freq : Array[Double] // 訓練段詞頻
  fsum : Double
  p1 : Array[Double] // 平滑 unigram
  emb : Embed // Arena 上的 vsz×d 嵌入
  hsz : Int32
  gate : @markov.Kernel // vsz×hsz 軟門控
  tt : Array[Double] // Tᵀ（hsz×hsz）
}

///|
/// 兩輪預訓練的共同前段：unigram → PPMI 投影嵌入（配在 Arena）→ k-means
/// 狀態 → 軟門控 → 過渡核 Tᵀ。
fn pretrain_base(
  toks : Array[Int32],
  train_n : Int32,
  vsz : Int32,
  n_ctx~ : Int32,
  d~ : Int32,
  n_states~ : Int32,
  tau~ : Double,
  rho~ : Double,
  t_sup~ : Double,
  t_thresh~ : Double,
  arena~ : @markov.Arena,
) -> PretrainBase {
  // 1) unigram（訓練段）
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
  // 2) 上下文列 = 最高頻 csz 個 token（平手以 id 小者優先）
  let csz = if n_ctx > vsz { vsz } else { n_ctx }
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
  // 3) 共現計數 vc[v][j] = #(v 之後接 topc[j])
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
  // 4) PPMI（右向：tok_i → tok_{i+1}；稀疏）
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
  // 5) 決定性隨機投影 Om（csz×d；LCG，均勻 [−1,1]/√d）
  let scl = 1.0 / d.to_double().sqrt()
  let proj_rng = rng_new(12345UL)
  let om = Array::makei(csz, fn(_) { Array::make(d, 0.0) })
  for j in 0..<csz {
    for k in 0..<d {
      om[j][k] = (2.0 * rng_u01(proj_rng) - 1.0) * scl
    }
  }
  // 嵌入原始值 raw[v][k] = Σ_j ppmi[v][j]·om[j][k]；再行歸一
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
  // 6) k-means（hsz 狀態；決定性初始：最高頻非零嵌入 token + 最遠點加權；
  //    確定性 jitter 平手破除（(v·131+h·17)%997·1e-9）；空叢集保留不前進）
  let hsz = n_states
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
  // 首中心：最高頻且非零（掃描 order；零列略過——修復原型 bug）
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
  // 最遠點加權初始化（best 相似度）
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
    // E 步：指派（cos + 確定性 jitter 平手破除）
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
    // M 步：更新中心（歸一至單位球；空叢集保留）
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
  // 7) 軟門控 gate[v][h] = softmax_h(cos(e_v, c_h)/τ)
  let gate_rows = Array::make(vsz * hsz, 0.0)
  for v in 0..<vsz {
    let lg = Array::make(hsz, 0.0)
    let mut mx = -1.0e300
    for h in 0..<hsz {
      let mut ip = 0.0
      for k in 0..<d {
        ip = ip + embed_get(emb, v, k) * cent[h][k]
      }
      let l = ip / tau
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
  let gate = @markov.Kernel::flat(rows=vsz, cols=hsz, gate_rows)
  // 8) 過渡核 T（訓練段；以 leaky 快狀態 x 的支撐累積）：
  //     T[i][j] = Σ_t x_t[i]·u_{t+1}[j]（i ∈ supp(x_t)、j ∈ supp(u_{t+1})）
  let tsup = t_sup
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
      xf[h] = rho * xf[h] + (1.0 - rho) * u[h]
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
  // 列歸一（每列 i 對 j 歸一：Tn[i][j]=T[i][j]/Σ_j T[i][j]）→ 閾值稀疏 → 再歸一；
  // 輸出 Tᵀ（tt[j*hsz+i] = Tn[i][j]），使 A₁ = ρI + γ·tt 時
  // (A₁x)_i = ρx_i + γ Σ_j Tn[i][j] x_j（與 Python 原型一致）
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
      tmp[j] = if v > t_thresh { v } else { 0.0 }
      rs2 = rs2 + tmp[j]
    }
    for j in 0..<hsz {
      tt[j * hsz + i] = if rs2 > 0.0 { tmp[j] / rs2 } else { 0.0 }
    }
  }
  PretrainBase::{ freq, fsum, p1, emb, hsz, gate, tt, }
}

///|
/// 教師頭：StateDyn（OpenSys 串聯＋BSR）沿訓練段的軟計數 → Head
/// （lm_pretrain 的 head；lm5_pretrain 的 head1）。
/// 回傳 (StateDyn, t_blocks, t_saves, head)。
fn pretrain_teacher(
  base : PretrainBase,
  toks : Array[Int32],
  train_n : Int32,
  vsz : Int32,
  rho~ : Double,
  rho_slow~ : Double,
  w_slow~ : Double,
  mix~ : Double,
  gamma~ : Double,
  bs_hint~ : Int32,
  alpha~ : Double,
  h2cfg~ : Head2Cfg,
) -> (StateDyn, Int32, Bool, Head) {
  let { hsz, gate, tt, .. } = base
  let sdyn = state_dyn_new(hsz, rho, rho_slow, w_slow, mix, gamma, tt, bs_hint)
  let (t_blocks, _t_vals, t_saves) = state_bsr_audit(sdyn)
  // 狀態序列（訓練段全程；驗證段由訓練末狀態續跑）
  let cnt = Array::makei(hsz, fn(_) { Array::make(vsz, 0.0) })
  for i in 0..<(train_n - 1) {
    let u = gate_vec(gate, toks[i], hsz)
    let mu = state_step(sdyn, u)
    let ov = toks[i + 1]
    for h in 0..<hsz {
      let mh = mu[h]
      if mh > 0.0 {
        cnt[h][ov] = cnt[h][ov] + mh
      }
    }
  }
  // 計數似然與投影頭（截斷嶺迴歸 + NG 校準）
  let head = head_new2(cnt, base.p1, base.emb.tab, alpha, h2cfg)
  (sdyn, t_blocks, t_saves, head)
}

///|
/// 訓練主流程（Arena 由呼叫端提供，嵌入表配在池頂）。
pub fn lm_pretrain(
  corpus : String,
  cfg : LmConfig,
  arena : @markov.Arena,
) -> LmModel {
  // 1) 正規化 + 預分詞（特殊 token 整體 piece）
  let (norm, _st) = normalizeText(corpus)
  let pieces = preTokenize(norm)
  // 2) BPE 訓練（2048 merges；特殊 token 佔獨立 id，不可切分）
  let bpe = bpe_train(pieces, cfg.n_merges)
  let vsz = bpe_vocab(bpe) + 1
  // 3) 編碼整份語料
  let toks : Array[Int32] = []
  for p in pieces {
    for id in bpe_encode_piece(bpe, p) {
      toks.push(id)
    }
  }
  let nt = toks.length()
  let train_n = (nt.to_double() * cfg.train_frac).to_int()
  // 4–11) unigram、嵌入、狀態、門控、過渡核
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
  let { freq, fsum, p1, emb, hsz, gate, tt, } = base
  // 12–13) 多詞上下文狀態動力學與投影頭
  let h2cfg = Head2Cfg(
    topk=cfg.topk,
    ridge_frac=cfg.ridge_frac,
    n_cal=cfg.n_cal,
    cal_iters=cfg.cal_iters,
    cal_kf=cfg.cal_kf,
    cal_lr=cfg.cal_lr,
    cal_damp=cfg.cal_damp,
  )
  let (sdyn, t_blocks, t_saves, head) = pretrain_teacher(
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
  // mu0 = 訓練段平均狀態分佈（供解碼器初態/相容）
  let mu0 = Array::make(hsz, 0.0)
  let mut mz = 0.0
  for v in 0..<vsz {
    for h in 0..<hsz {
      let g = @markov.at(gate, v, h) * (freq[v] / fsum)
      mu0[h] = mu0[h] + g
      mz = mz + g
    }
  }
  for h in 0..<hsz {
    mu0[h] = mu0[h] / mz
  }
  LmModel::{
    bpe,
    tokens: toks,
    emb,
    gate,
    mu0,
    p1,
    head,
    train_n,
    vocab: vsz,
    stdyn: sdyn,
    tt,
    t_blocks,
    t_saves,
  }
}

///|
/// 驗證段狀態序列（由訓練末狀態續跑；回傳 val 步數 × hsz 的扁平 μ 陣列）。
/// 對齊：val 步 k（0-based）對應 token 位置 i = train_n + k，
/// 以 toks[i] 之 gate 為輸入，μ_k 用以預測 toks[i+1]。
pub fn lm_val_states(
  m : LmModel,
  stride : Int32,
) -> (Array[Double], Array[Int32]) {
  let nt = m.tokens.length()
  let hsz = m.stdyn.hsz
  let d2 = state_dyn_clone(m.stdyn)
  // 補上訓練迴圈未及的最後一步（u_{train_n−1}），使驗證首步狀態連續
  if m.train_n >= 1 && m.train_n < nt {
    let _ = state_step(d2, gate_vec(m.gate, m.tokens[m.train_n - 1], hsz))
  }
  let mus : Array[Double] = []
  let tgts : Array[Int32] = []
  let mut i = m.train_n
  while i + 1 < nt {
    let u = gate_vec(m.gate, m.tokens[i], hsz)
    let mu = state_step(d2, u)
    // 若能整除 stride 才收（保持訓練狀態連續前進）
    if (i - m.train_n) % stride == 0 {
      for h in 0..<hsz {
        mus.push(mu[h])
      }
      tgts.push(m.tokens[i + 1])
    }
    i = i + 1
  }
  (mus, tgts)
}

///|
/// 驗證段 NLL（nats/token）：mode 0=unigram、1=計數似然混合、2=投影似然混合。
/// 第四輪：狀態 μ 由 leaky 級聯遞推（lm_val_states；stride 抽樣）。
pub fn lm_val_nll(m : LmModel, mode : Int32, stride : Int32) -> (Double, Int32) {
  let (mus, tgts) = lm_val_states(m, stride)
  let hsz = m.stdyn.hsz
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
    tot = tot - @math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p })
  }
  (tot / n.to_double(), n)
}

///|
/// 解碼取樣文字（供展示）：由 start token、長度 n、解碼器。
pub fn decoder_text(
  m : LmModel,
  dc : Decoder,
  start_tok : Int32,
  n : Int32,
) -> String {
  let (toks, _acts, _g, _c2, _s) = decoder_generate(dc, start_tok, n)
  bpe_decode(m.bpe, toks)
}
