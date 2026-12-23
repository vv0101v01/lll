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
