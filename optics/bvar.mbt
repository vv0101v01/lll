///|
/// ---------------- 範疇2：變分／近似貝氏透鏡 ----------------
/// 變分族 Q_S：支援限於 S ⊆ X 的分佈（近似後驗的可優化族）。
/// 定理：
///   T2-vb-1 ELBO 落界恒等式：ln ν(y) − ELBO(q) = KL(q‖p) ≥ 0（反向 KL——變分方向）；
///           q = p 時等號。
///   T2-vb-2 機率法：隨機實例上，當 p 在 S 外有質量，族 Q_S 中【存在】嚴格次優
///           q（由 q = p|_S 歸一化見證：gap = KL(p‖q) > 0）。

///|
/// ELBO(q) = Σ_x q(x)·ln( μ(x)o(x,y) / q(x) )。
/// 約定：q(x) > 0 而 μ(x)o(x,y) = 0 時該項以 −1e300 計（對數 −∞ 的有限替身）。
pub fn elbo(
  mu : @markov.Kernel,
  o : @markov.Kernel,
  y : Int32,
  q : @markov.Kernel,
) -> Double {
  if q.rows != 1 || q.cols != mu.cols || y < 0 || y >= o.cols {
    abort("elbo: q must be a Dist on the domain of mu; y in range")
  }
  let mut acc = 0.0
  for x in 0..<mu.cols {
    let qx = @markov.at(q, 0, x)
    if qx > 0.0 {
      let w = @markov.at(mu, 0, x) * @markov.at(o, x, y)
      if w <= 0.0 {
        acc = acc - 1.0e300
      } else {
        acc = acc + qx * @math.ln(w / qx)
      }
    }
  }
  acc
}

///|
/// ELBO 落差：ln ν(y) − ELBO(q)（恒等式 = KL(q‖p) ≥ 0）。
pub fn elbo_gap(
  mu : @markov.Kernel,
  o : @markov.Kernel,
  y : Int32,
  q : @markov.Kernel,
) -> Double {
  let nu = @markov.pushforward(mu, o)
  let w = @markov.at(nu, 0, y)
  if w <= 1.0e-15 {
    abort("elbo_gap: observation has zero marginal mass")
  }
  @math.ln(w) - elbo(mu, o, y, q)
}

///|
/// 變分族投影：把 p 限制在遮罩 S（位元遮罩於 X）上歸一化（S須含 p 之質量）。
pub fn project_to_support(p : @markov.Kernel, s_mask : Int32) -> @markov.Kernel {
  let mut z = 0.0
  for x in 0..<p.cols {
    if ((s_mask >> x) & 1) == 1 {
      z = z + @markov.at(p, 0, x)
    }
  }
  if z <= 1.0e-15 {
    abort("project_to_support: mask carries no mass")
  }
  @markov.Kernel::dist(p.cols, fn(x) {
    if ((s_mask >> x) & 1) == 1 {
      @markov.at(p, 0, x) / z
    } else {
      0.0
    }
  })
}

///|
/// KL(q‖p)，p = 後驗(·|y)（ELBO 落差的恒等式另一邊）。
pub fn kl_q_post(
  mu : @markov.Kernel,
  o : @markov.Kernel,
  y : Int32,
  q : @markov.Kernel,
) -> Double {
  let eb = ExactBayes(prior=mu, likelihood=o)
  let p = ex_post(eb, y)
  @markov.kl(q, p)
}

///|
/// ===== 三空間特化（普適定理置換：T2-vb-1..2 → 正交／對偶／商） =====
///   [正交空間] T2-vb-3 `vb_orth_check`：反向 KL 在族 Q_S 上的 I-投影——
///     q* = p|_S 為全域極小（隨機擾動皆劣）且一階駐點（乘性切向 FD ≈ 0）。
///   [對偶空間] T2-vb-4 `vb_dual_check`：ELBO 的 Fenchel 對偶——
///     弱間隙 ln ν − ELBO(q) ≥ 0（全體 q）、後驗達等（強間隙 0）、
///     配對形式 ELBO = ⟨q, ln(μ·o)⟩ + H(q)。
///   [商空間]   T2-vb-5 `vb_quot_check`：支撐投影 P_S 為冪等商投影——
///     P_S² = P_S、商掉 S 外質量（q* 之外恰為 0）、偵測支撐外質量
///     （gap > 0 ⟺ p(X∖S) > 0；S = 全域時 gap = 0）。

///|
/// T2-vb-3 正交特化：I-投影極小＋駐點。
pub fn vb_orth_check() -> Bool {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.4, 0.3, 0.2, 0.1][x] })
  let o = @markov.random_kernel(4, 2, 362)
  let eb = ExactBayes(prior=mu, likelihood=o)
  let p = ex_post(eb, 1)
  let s_mask = 0b0111
  if @markov.at(p, 0, 3) <= 1.0e-6 {
    return false // 夾具前提：p 在 S 外有質量
  }
  let qs = project_to_support(p, s_mask)
  let k0 = kl_q_post(mu, o, 1, qs)
  if k0.is_nan() {
    return false
  }
  let mut ok = true
  // 極小：乘性擾動（S 內）皆不優於 q*
  let factor = [1.3, 0.7, 1.1]
  let qp = Array::makei(4, fn(x) {
    if x < 3 {
      @markov.at(qs, 0, x) * factor[x]
    } else {
      0.0
    }
  })
  let mut zp = 0.0
  for v in qp {
    zp = zp + v
  }
  let qpp = @markov.Kernel::dist(4, fn(x) { qp[x] / zp })
  if !(kl_q_post(mu, o, 1, qpp) >= k0 - 1.0e-12) {
    ok = false
  }
  if kl_q_post(mu, o, 1, qpp) - k0 < 1.0e-9 {
    ok = false // 嚴格次優見證
  }
  // 駐點：乘性切向 v = [1,−1,0,0] 之 FD 梯度 ≈ 0
  let eps = 1.0e-4
  let mk_pm = fn(sgn : Double) -> @markov.Kernel {
    let raw = Array::makei(4, fn(x) {
      let base = @markov.at(qs, 0, x)
      if x < 3 {
        let vv = if x == 0 { 1.0 } else if x == 1 { -1.0 } else { 0.0 }
        base * @math.exp(sgn * eps * vv)
      } else {
        0.0
      }
    })
    let mut z2 = 0.0
    for w in raw {
      z2 = z2 + w
    }
    @markov.Kernel::dist(4, fn(x) { raw[x] / z2 })
  }
  let fd = (kl_q_post(mu, o, 1, mk_pm(1.0)) - kl_q_post(mu, o, 1, mk_pm(-1.0))) /
    (2.0 * eps)
  if fd.abs() > 1.0e-6 || fd.is_nan() {
    ok = false
  }
  ok
}

///|
/// T2-vb-4 對偶特化：Fenchel 弱／強對偶 + 配對形式。
pub fn vb_dual_check() -> Bool {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let o = @markov.Kernel(rows=3, cols=2, fn(x, y) {
    [[0.6, 0.4], [0.3, 0.7], [0.5, 0.5]][x][y]
  })
  let y0 = 0
  let nu = @markov.pushforward(mu, o)
  let ln_nu = @math.ln(@markov.at(nu, 0, y0))
  let eb = ExactBayes(prior=mu, likelihood=o)
  let post = ex_post(eb, y0)
  let mut ok = true
  // 強對偶：後驗達等
  let gap_strong = ln_nu - elbo(mu, o, y0, post)
  if gap_strong.abs() > 1.0e-12 || gap_strong.is_nan() {
    ok = false
  }
  // 弱對偶：掃描 q 皆不為負間隙
  let qs = [
    @markov.Kernel::dist(3, fn(x) { [0.5, 0.25, 0.25][x] }),
    @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] }),
    @markov.Kernel::dist(3, fn(x) { [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0][x] }),
    project_to_support(post, 0b011),
  ]
  for q in qs {
    let gap = ln_nu - elbo(mu, o, y0, q)
    if gap < -1.0e-9 || gap.is_nan() {
      ok = false
    }
  }
  // 配對形式：ELBO = ⟨q, ln(μ·o)⟩ + H(q)
  let q = @markov.Kernel::dist(3, fn(x) { [0.5, 0.25, 0.25][x] })
  let mut pair = 0.0
  for x in 0..<3 {
    let w = @markov.at(mu, 0, x) * @markov.at(o, x, y0)
    if w > 0.0 && @markov.at(q, 0, x) > 0.0 {
      pair = pair + @markov.at(q, 0, x) * @math.ln(w)
    }
  }
  let elbo_direct = elbo(mu, o, y0, q)
  let pairing = pair + @markov.entropy(q)
  if !((elbo_direct - pairing).abs() <= 1.0e-12) {
    ok = false
  }
  ok
}

///|
/// T2-vb-5 商特化：支撐投影冪等商 + 支撐外質量偵測。
pub fn vb_quot_check() -> Bool {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.4, 0.3, 0.2, 0.1][x] })
  let o = @markov.random_kernel(4, 2, 362)
  let eb = ExactBayes(prior=mu, likelihood=o)
  let p = ex_post(eb, 1)
  let s_mask = 0b0111
  let qs = project_to_support(p, s_mask)
  let qss = project_to_support(qs, s_mask)
  if @markov.max_diff(qs, qss) > 1.0e-12 {
    return false // 冪等
  }
  // 商掉 S 外質量：q*(S∖) = 0
  let off = @markov.at(qs, 0, 3)
  if !(off.abs() <= 1.0e-15) {
    return false
  }
  // 偵測：p 在 S 外有質量 ⟺ gap(q*) > 0
  let gap_off = kl_q_post(mu, o, 1, qs)
  if gap_off <= 1.0e-6 || gap_off.is_nan() {
    return false
  }
  // S = 全域：投影為恆等、gap = 0
  let full = project_to_support(p, 0b1111)
  if !(@markov.max_diff(full, p) <= 1.0e-12) {
    return false
  }
  let gap_full = kl_q_post(mu, o, 1, full)
  gap_full.abs() <= 1.0e-12 && !gap_full.is_nan()
}
