///|
/// ---------------- 範疇2：拉回預測誤差與散度反饋（動態系統反饋） ----------------
/// 反饋環：先驗 μ、似然 o、後驗提案 q；橋接路徑
///     p_τ(x|y) ∝ p(x|y)^τ · q(x)^(1−τ)，τ ∈ [0,1]（τ=0 為 q、τ=1 為後驗）。
/// 定理：
///   T2-fb-1 τ=1 橋接 = 精確後驗（與 T2-ex 精確性閉環）。
///   T2-fb-2 橋恆等式：E_{y∼ν}[KL(p_y‖q)] = H(μ) + KL(μ‖q) − H(X|Y)（散度反饋守恆）。
///   T2-fb-3 τ↑1 收斂：橋接 → 精確後驗（拉回誤差 → 0；τ=1 精確）。

///|
pub struct FeedbackLoop {
  d : ExactBayes
  q : @markov.Kernel // 1×X 提案（τ<1 時零支撐以 eps 下限保護）
}

///|
pub fn FeedbackLoop::FeedbackLoop(
  d : ExactBayes,
  guess~ : @markov.Kernel,
) -> FeedbackLoop {
  if guess.rows != 1 || guess.cols != d.x || !@markov.is_stochastic(guess) {
    abort("FeedbackLoop: guess must be a Dist on X")
  }
  { d, q: guess, }
}

///|
/// 橋接分佈 p_τ(·|y)（1×X）；以對數權重穩定歸一化。
pub fn fb_post_tau(l : FeedbackLoop, tau : Double, y : Int32) -> @markov.Kernel {
  let p = ex_post(l.d, y)
  let eps = 1.0e-300
  let mut m = -1.0e300
  let raw = Array::make(l.d.x, 0.0)
  for x in 0..<l.d.x {
    let px = @markov.at(p, 0, x)
    let qx = @markov.at(l.q, 0, x)
    let lw = tau * @math.ln(if px <= eps { eps } else { px }) +
      (1.0 - tau) * @math.ln(if qx <= eps { eps } else { qx })
    raw[x] = lw
    if lw > m {
      m = lw
    }
  }
  let mut z = 0.0
  for x in 0..<l.d.x {
    raw[x] = @math.exp(raw[x] - m)
    z = z + raw[x]
  }
  @markov.Kernel::dist(l.d.x, fn(x) { raw[x] / z })
}

///|
/// T2-fb-1：‖p_τ=1(·|y) − 後驗(·|y)‖（應為 0）。
pub fn fb_bridge_residual(l : FeedbackLoop, y : Int32) -> Double {
  fb_pullback_residual(l, 1.0, y)
}

///|
/// 橋恆等式右式：H(μ) + KL(μ‖q) − H(X|Y)。
pub fn fb_bridge_rhs(l : FeedbackLoop) -> Double {
  let o = l.d.o
  let nu = ex_predict(l.d)
  let mut hxy = 0.0
  for x in 0..<l.d.x {
    for y in 0..<l.d.y {
      let w = @markov.at(l.d.mu, 0, x) * @markov.at(o, x, y)
      if w > 1.0e-300 || w.is_nan() {
        hxy = hxy -
          w *
          @math.ln(
            @markov.at(l.d.mu, 0, x) *
            @markov.at(o, x, y) /
            @markov.at(nu, 0, y),
          )
      }
    }
  }
  let mut hmu = 0.0
  for x in 0..<l.d.x {
    let mx = @markov.at(l.d.mu, 0, x)
    if mx > 1.0e-300 || mx.is_nan() {
      hmu = hmu - mx * @math.ln(mx)
    }
  }
  hmu + @markov.kl(l.d.mu, l.q) - hxy
}

///|
/// 橋恆等式左式：E_{y∼ν}[KL(p_y‖q)]。
pub fn fb_bridge_lhs(l : FeedbackLoop) -> Double {
  let nu = ex_predict(l.d)
  let mut acc = 0.0
  for y in 0..<l.d.y {
    let w = @markov.at(nu, 0, y)
    if w.is_nan() {
      return w // ex_post 無法在 NaN 質量上建分佈
    }
    if w > 1.0e-300 {
      acc = acc + w * @markov.kl(ex_post(l.d, y), l.q)
    }
  }
  acc
}

///|
/// T2-fb-3 殘差：‖p_τ(·|y) − 後驗(·|y)‖（τ ↑ 1 → 0）。
pub fn fb_pullback_residual(
  l : FeedbackLoop,
  tau : Double,
  y : Int32,
) -> Double {
  @markov.max_diff(fb_post_tau(l, tau, y), ex_post(l.d, y))
}
