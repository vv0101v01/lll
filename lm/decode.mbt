///|
/// ================================================================
/// ⑥ 解碼器：Fep（以 e_gfe 評估預期自由能）＋ Kernel 採樣，自帶一致性檢查
/// ---------------------------------------------------------------
/// 生成模型＝範疇3 的主動推論 bandit 實例：
///   狀態 s ∈ {0..H−1}（潛在語意狀態）、結果 o ∈ {0..V−1}（token）、
///   動作 a ∈ {0..A−1}（解碼溫度列；A=5，τ ∈ {0.9,0.95,1.0,1.1,1.25}）。
///   - 狀態分佈 mu：由 ④ 嵌入 + 狀態中心的軟門控（gate）給出——
///     每個上下文 token 對應一個狀態分佈（編碼器回饋），不作貝氏濾波
///     （post_out 濾波在長序列會塌縮成 delta，見 lm/README 討論）。
///   - likes[a]：溫度硬化的計數似然核（H×V），τ 越小越尖銳；
///     pref = unigram p1（1×V）。
///   - 每步：@fep.e_gfe(fep, a) 對每個動作算 G(a)（= E_Q[−ln ν_a]，精確推斷下
///     塌縮為 H(Q_a) 熵），@fep.select_g 取 argmin；Q_a = predict_out = mu∘likes[a]；
///     以 LCG 逆 CDF 採樣 o；下一步 mu := gate(o)（自我一致：生成即再編碼）。
///   - 一致性檢查（自檢）：
///     (c1) Q_a 為機率核（is_stochastic）；
///     (c2) @fep.g_collapse_residual(fep, a) ≈ 0：G(a) = E_Q[−ln ν_a]；
///     (c3) @fep.g_decomp_residual(fep, a) ≈ 0：G = E[C] − E[A]；
///     (c4) Monte Carlo：由 Q_a 抽 K 個樣本，經驗平均驚奇度
///          −ln Q_a(o) 與 e_gfe(fep, a) 相符（容差 5σ 上界）。
/// 不變量（測試）：見 decode_test.mbt 的 T-lm-dec-1..5。

///|
/// 解碼器狀態。
pub(all) struct Decoder {
  fep : @fep.Fep // 模板 Fep（mu = mu0；每步以實際 mu 重建）
  hd : Head
  temps : Array[Double]
  gate : @markov.Kernel // V×H 軟門控（token → 狀態分佈）
  mu0 : Array[Double] // 1×H 長期狀態分佈
  rng : Rng
}

///|
/// 建構解碼器：likes_a[h][o] ∝ likes[h][o]^(1/τ)（行歸一）→ A 個溫度核。
pub fn decoder_new(
  hd : Head,
  gate : @markov.Kernel,
  mu0 : Array[Double],
  temps : Array[Double],
  seed : UInt64,
) -> Decoder {
  let hs = hd.hsz
  let vs = hd.vocab
  // pref（1×V）= unigram p1 = exp(log_p1) 正規化
  let pref_row = Array::make(vs, 0.0)
  let mut pz = 0.0
  for o in 0..<vs {
    let v = @math.exp(hd.log_p1[o])
    pref_row[o] = v
    pz = pz + v
  }
  for o in 0..<vs {
    pref_row[o] = pref_row[o] / pz
  }
  let pref = @markov.mk_flat(1, vs, pref_row)
  let likes_a : Array[@markov.Kernel] = []
  for t in 0..<temps.length() {
    let tau = temps[t]
    let buf = Array::make(hs * vs, 0.0)
    for h in 0..<hs {
      let mut z = 0.0
      for o in 0..<vs {
        let p = @markov.at(hd.likes[h], 0, o)
        let q = @math.exp(
          @math.ln(if p > 1.0e-300 { p } else { 1.0e-300 }) / tau,
        )
        buf[h * vs + o] = q
        z = z + q
      }
      for o in 0..<vs {
        buf[h * vs + o] = buf[h * vs + o] / z
      }
    }
    likes_a.push(@markov.mk_flat(hs, vs, buf))
  }
  let mu_k = @markov.mk_flat(1, hs, mu0)
  let fep = @fep.mk_fep(mu_k, likes_a, pref)
  Decoder::{ fep, hd, temps, gate, mu0, rng: rng_new(seed), }
}

///|
/// 由 gate 得 token 的狀態分佈 mu（1×H，複製為 Array；行歸一）。
pub fn decoder_state_mu(dc : Decoder, tok : Int32) -> Array[Double] {
  let out = Array::make(dc.hd.hsz, 0.0)
  let mut z = 0.0
  for h in 0..<dc.hd.hsz {
    let g = @markov.at(dc.gate, tok, h)
    out[h] = g
    z = z + g
  }
  if z > 0.0 {
    for h in 0..<dc.hd.hsz {
      out[h] = out[h] / z
    }
  }
  out
}

///|
/// 以 CDF 逆變換對 1×n 機率核採樣（u ∈ [0,1)）。
fn kernel_sample_row(row : @markov.Kernel, n : Int32, u : Double) -> Int32 {
  let mut acc = 0.0
  let mut last = 0
  for j in 0..<n {
    let p = @markov.at(row, 0, j)
    if p > 0.0 {
      acc = acc + p
      last = j
      if u < acc {
        return j
      }
    }
  }
  last
}

///|
/// 濾波式生成 n 步（mu 以 gate(token) 回饋）。
/// 回傳 (token 序列, 選用動作序列, 平均 G, 最大塌縮殘差, 經驗平均驚奇度)。
pub fn decoder_generate(
  dc : Decoder,
  start_tok : Int32,
  n : Int32,
) -> (Array[Int32], Array[Int32], Double, Double, Double) {
  let hs = dc.hd.hsz
  let vs = dc.hd.vocab
  let toks : Array[Int32] = []
  let acts : Array[Int32] = []
  let mut g_sum = 0.0
  let mut c2_max = 0.0
  let mut surp_sum = 0.0
  let mut mu = decoder_state_mu(dc, start_tok)
  for _ in 0..<n {
    let mu_k = @markov.mk_flat(1, hs, mu)
    let fep = @fep.mk_fep(mu_k, dc.fep.likes, dc.fep.pref)
    let a = @fep.select_g(fep)
    let g = @fep.e_gfe(fep, a)
    let c2 = @fep.g_collapse_residual(fep, a)
    if c2 > c2_max {
      c2_max = c2
    }
    g_sum = g_sum + g
    let q = @fep.predict_out(fep, a)
    let o = kernel_sample_row(q, vs, rng_u01(dc.rng))
    let qo = @markov.at(q, 0, o)
    surp_sum = surp_sum + -@math.ln(if qo > 1.0e-300 { qo } else { 1.0e-300 })
    toks.push(o)
    acts.push(a)
    // 自我一致回饋：下一狀態分佈 = gate(生成的 token)
    mu = decoder_state_mu(dc, o)
  }
  (toks, acts, g_sum / n.to_double(), c2_max, surp_sum / n.to_double())
}

///|
/// 解碼一致性自檢：對給定 mu（1×H）檢查
/// (c1) Q 隨機；(c2) G 塌縮殘差；(c3) G 分解殘差；
/// (c4) Monte Carlo：Q 抽 K 樣本之經驗驚奇度均值 vs e_gfe。
/// 回傳 (c1, c2max, c3max, c4max)。
pub fn decoder_consistency(
  dc : Decoder,
  mu : Array[Double],
) -> (Bool, Double, Double, Double) {
  let hs = dc.hd.hsz
  let vs = dc.hd.vocab
  let mu_k = @markov.mk_flat(1, hs, mu)
  let fep = @fep.mk_fep(mu_k, dc.fep.likes, dc.fep.pref)
  let mut c1 = true
  let mut c2max = 0.0
  let mut c3max = 0.0
  let mut c4max = 0.0
  let n_mc = 2048
  let mc_rng = rng_new(987654321UL)
  for a in 0..<fep.na {
    let q = @fep.predict_out(fep, a)
    if !@markov.is_stochastic(q) {
      c1 = false
    }
    let c2 = @fep.g_collapse_residual(fep, a)
    if c2 > c2max {
      c2max = c2
    }
    let c3 = @fep.g_decomp_residual(fep, a)
    if c3 > c3max {
      c3max = c3
    }
    // Monte Carlo 經驗驚奇度
    let mut acc = 0.0
    let mut acc2 = 0.0
    for _ in 0..<n_mc {
      let o = kernel_sample_row(q, vs, rng_u01(mc_rng))
      let p = @markov.at(q, 0, o)
      let s = -@math.ln(if p > 1.0e-300 { p } else { 1.0e-300 })
      acc = acc + s
      acc2 = acc2 + s * s
    }
    let mean = acc / n_mc.to_double()
    let vc = acc2 / n_mc.to_double() - mean * mean
    let se = (vc.max(0.0) / n_mc.to_double()).sqrt()
    let g = @fep.e_gfe(fep, a)
    let gap = (mean - g).abs() / (se + 1.0e-9)
    if gap > c4max {
      c4max = gap
    }
  }
  (c1, c2max, c3max, c4max)
}

///|
/// 決定性亂數（LCG；與 world 模組同族）。
pub(all) struct Rng {
  mut s : UInt64
}

///|
pub fn rng_new(seed : UInt64) -> Rng {
  Rng::{ s: seed * 6364136223846793005UL + 1442695040888963407UL, }
}

///|
pub fn rng_u01(r : Rng) -> Double {
  r.s = r.s * 6364136223846793005UL + 1442695040888963407UL
  (r.s >> 11).to_double() / 9007199254740992.0
}
