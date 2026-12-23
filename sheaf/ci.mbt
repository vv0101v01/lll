///|
/// ---------------- 範疇4：條件獨立黏合 / 最大熵提升 ----------------
/// 給定語境邊緣 μ_{C_k}（遮罩 + 緊密 rank 打包、相容）：
///   最大熵提升 p* = argmax H(p) s.t. p 的各語境邊緣 = μ_{C_k}；
///   以 IPFP（迭代比例擬合）求解：p ← p·(μ_{C_k}/p_{C_k}) 循環。
/// 與 cat1 黏合的關係：兩語境情形 glue2 給出 CI 耦合；多語境的
/// 「規範選擇」即最大熵提升（唯一）。
/// 定理：
///   T4-ci-1 IPFP 收斂：終態各語境邊緣 = 給定（殘差 < eps）。
///   T4-maxent-1 最大熵：對任何同邊緣之 q：KL(q‖p*) ≥ 0（H(q) ≤ H(p*)），
///           等號 ⟺ q = p*（奇偶例：H(even)=ln4 < ln8=H(uniform)）。

///|
/// IPFP：p 初值 = 均勻（全域位元遮罩空間 2^{|vars|}）；
/// 迭代 n_pass 輪語境校正。回傳終態（1×2^n Kernel）。
pub fn ipfp(
  margs : Array[@markov.Kernel],
  masks : Array[Int32],
  n_vars : Int32,
  n_pass : Int32,
) -> @markov.Kernel {
  let m = margs.length()
  if masks.length() != m || m < 1 || n_vars < 1 || n_vars > 10 {
    abort("ipfp: shape mismatch")
  }
  let size = 1 << n_vars
  let p = @markov.Kernel(rows=1, cols=size, fn(_, _c) { 1.0 / size.to_double() })
  let mut pass = 0
  while pass < n_pass {
    let mut k = 0
    while k < m {
      let mask = masks[k]
      let mu = margs[k]
      if mu.rows != 1 || mu.cols != @markov.mask_size(mask) {
        abort("ipfp: marginal must be rank-packed over its mask")
      }
      // p 邊緣（rank 打包）
      let pm = @markov.collect_marg(p, mask)
      // 校正：p[col] *= μ[key]/p_M[key]
      let mut col = 0
      while col < size {
        let key = @markov.rank_of(col & mask, mask)
        let pv = pm[key]
        let mv = @markov.at(mu, 0, key)
        if pv > 1.0e-300 {
          p.buf[col] = p.buf[col] * (mv / pv)
        } else if mv > 1.0e-12 {
          abort("ipfp: zero cell with positive target")
        }
        col = col + 1
      }
      // 重新歸一（校正後質量漂移）
      let mut s = 0.0
      for col2 in 0..<size {
        s = s + p.buf[col2]
      }
      if s > 0.0 {
        for col2 in 0..<size {
          p.buf[col2] = p.buf[col2] / s
        }
      }
      k = k + 1
    }
    pass = pass + 1
  }
  p
}

///|
/// T4-ci-1 殘差：max_k ‖p|_{C_k} − μ_{C_k}‖_max。
pub fn ipfp_marginal_residual(
  p : @markov.Kernel,
  margs : Array[@markov.Kernel],
  masks : Array[Int32],
) -> Double {
  let mut mx = 0.0
  for k in 0..<masks.length() {
    let got = @markov.collect_marg(p, masks[k])
    if margs[k].cols != got.length() {
      abort(
        "ipfp_marginal_residual: marginal must be rank-packed over its mask",
      )
    }
    let mut d = 0.0
    for i in 0..<got.length() {
      let e = (got[i] - @markov.at(margs[k], 0, i)).abs()
      if e > d || e.is_nan() {
        d = e
      }
    }
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-maxent-1：最大熵見證——任何同邊緣 q 之 KL(q‖p*) ≥ 0。
/// （p* = ipfp 終態；q 以奇偶聯合例取：同成對邊緣、較低熵。）
pub fn maxent_witness(
  p_star : @markov.Kernel,
  q : @markov.Kernel,
  masks : Array[Int32],
) -> Bool {
  // 邊緣一致才比較
  for k in 0..<masks.length() {
    let a = @markov.collect_marg(p_star, masks[k])
    let b = @markov.collect_marg(q, masks[k])
    for i in 0..<a.length() {
      if !((a[i] - b[i]).abs() <= 1.0e-9) {
        return false // 邊緣不同：不屬本見證
      }
    }
  }
  @markov.kl(q, p_star) >= -1.0e-9
}

///|
/// 熵序：H(q) ≤ H(p*)（同邊緣）。
pub fn maxent_entropy_order(
  p_star : @markov.Kernel,
  q : @markov.Kernel,
) -> Bool {
  @markov.entropy(q) <= @markov.entropy(p_star) + 1.0e-9
}
