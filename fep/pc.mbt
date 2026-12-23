///|
/// ---------------- 範疇3：預測編碼訊息傳遞（線性高斯層級） ----------------
/// 模型：x₀ ~ N(m0, p0)；x₁ = a·x₀ + w、w ~ N(0,q)；y = x₁ + v、v ~ N(0,r)。
/// 預測編碼：以精度加權預測誤差 ε 的梯度下降迭代
///     ∂F/∂x₀ = ε₀/p₀ − a·ε₁/q、∂F/∂x₁ = ε₁/q − ε₂/r，
///     ε₀ = x₀ − m0、ε₁ = x₁ − a·x₀、ε₂ = y − x₁。
/// 定理：
///   T3-pc-1 固定點 = 閉式後驗均值（mean/x₁ 雙分量殘差 ≈ 0）；
///           迭代中自由能單調不增（下降見證）。

///|
pub struct PCParams {
  m0 : Double
  p0 : Double
  a : Double
  q : Double
  r : Double
}

///|
/// 線性高斯鏈 x₀ ~ N(m0, p0)、x₁ = a·x₀ + N(0, q)、y = x₁ + N(0, r)；方差皆須為正。
pub fn PCParams::PCParams(
  m0~ : Double,
  p0~ : Double,
  a~ : Double,
  q~ : Double,
  r~ : Double,
) -> PCParams {
  if !(p0 > 0.0 && q > 0.0 && r > 0.0) {
    abort("PCParams: variances must be positive")
  }
  { m0, p0, a, q, r, }
}

///|
/// 閉式後驗均值 (x₀*, x₁*)。
pub fn pc_closed_form(p : PCParams, y : Double) -> (Double, Double) {
  if p.p0 <= 0.0 || p.q <= 0.0 || p.r <= 0.0 {
    abort("pc_closed_form: variances must be positive")
  }
  let s1 = p.a * p.a * p.p0 + p.q // x₁ 的先驗方差
  let prec = 1.0 / s1 + 1.0 / p.r
  let m1 = (p.a * p.m0 / s1 + y / p.r) / prec
  let m0p = p.m0 + p.p0 * p.a / s1 * (m1 - p.a * p.m0)
  (m0p, m1)
}

///|
/// 自由能 F(x₀,x₁; y)（二次形式）。
pub fn pc_free_energy(
  p : PCParams,
  x0 : Double,
  x1 : Double,
  y : Double,
) -> Double {
  let e0 = x0 - p.m0
  let e1 = x1 - p.a * x0
  let e2 = y - x1
  e0 * e0 / (2.0 * p.p0) + e1 * e1 / (2.0 * p.q) + e2 * e2 / (2.0 * p.r)
}

///|
/// 自由能梯度 ∇F(x₀,x₁)（精度加權預測誤差形式）。
fn pc_grad(
  p : PCParams,
  x0 : Double,
  x1 : Double,
  y : Double,
) -> (Double, Double) {
  let e0 = x0 - p.m0
  let e1 = x1 - p.a * x0
  let e2 = y - x1
  (e0 / p.p0 - p.a * e1 / p.q, e1 / p.q - e2 / p.r)
}

///|
/// 預測編碼迭代（步長 rate、n 步）：回傳末態 (x₀, x₁)。
pub fn pc_iterate(
  p : PCParams,
  y : Double,
  steps : Int32,
  rate : Double,
) -> (Double, Double) {
  if steps < 1 || rate <= 0.0 {
    abort("pc_iterate: bad steps/rate")
  }
  let mut x0 = p.m0
  let mut x1 = p.a * p.m0
  for _ in 0..<steps {
    let (g0, g1) = pc_grad(p, x0, x1, y)
    x0 = x0 - rate * g0
    x1 = x1 - rate * g1
  }
  (x0, x1)
}

///|
/// T3-pc-1 殘差：‖pc_iterate − 閉式後驗‖_max。
pub fn pc_convergence_residual(
  p : PCParams,
  y : Double,
  steps : Int32,
  rate : Double,
) -> Double {
  let (a, b) = pc_iterate(p, y, steps, rate)
  let (c, d) = pc_closed_form(p, y)
  let d0 = (a - c).abs()
  let d1 = (b - d).abs()
  if d0 > d1 {
    d0
  } else {
    d1
  }
}

///|
/// T3-pc-1 單調性：前 n 步自由能序列的最大上升量（應 ≤ 1e-12）。
/// 回傳 max_k (F_{k+1} − F_k)。
pub fn pc_free_energy_rise(
  p : PCParams,
  y : Double,
  steps : Int32,
  rate : Double,
) -> Double {
  if steps < 1 || rate <= 0.0 {
    abort("pc_free_energy_rise: bad steps/rate")
  }
  let mut x0 = p.m0
  let mut x1 = p.a * p.m0
  let mut fprev = pc_free_energy(p, x0, x1, y)
  let mut rise = -1.0e300
  for _ in 0..<steps {
    let (g0, g1) = pc_grad(p, x0, x1, y)
    x0 = x0 - rate * g0
    x1 = x1 - rate * g1
    let f = pc_free_energy(p, x0, x1, y)
    let dr = f - fprev
    if dr > rise || dr.is_nan() {
      rise = dr
    }
    fprev = f
  }
  rise
}
