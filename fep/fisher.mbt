///|
/// ---------------- 範疇3：費雪資訊度量與自然梯度 ----------------
/// 高斯族 N(μ, σ²)（二參數 θ = (μ, σ²)）：
///     費雪資訊 F(θ) = diag(1/σ², 2/σ²)。
/// 自然梯度步 Δθ = F⁻¹∇L。
/// 定理：
///   T3-fig-1 重參數化不變性：對可逆映射 φ = h(θ)、J = ∂h/∂θ，
///     自然梯度為逆變向量：F_φ⁻¹∇_φ L = J·(F_θ⁻¹∇_θ L)（精確代數恆等），
///     即 Δφ ≈ JΔθ 與 h(θ+Δθ) 一階相容（坐標無關）；
///     對照：一般梯度 ∇_φ L = J⁻ᵀ∇_θ L ≠ J·∇_θ L（非向量 → 坐標依賴見證）。

///|
/// 費雪矩陣（2×2，row-major 長度 4）。
pub fn fisher_gaussian(_mu : Double, sig2 : Double) -> Array[Double] {
  if sig2 <= 0.0 {
    abort("fisher_gaussian: variance must be positive")
  }
  [1.0 / sig2, 0.0, 0.0, 2.0 / sig2]
}

///|
/// 2×2 逆（row-major）。
pub fn inv2(m : Array[Double]) -> Array[Double] {
  if m.length() != 4 {
    abort("inv2: need 2×2")
  }
  let det = m[0] * m[3] - m[1] * m[2]
  if det.abs() < 1.0e-300 {
    abort("inv2: singular")
  }
  [m[3] / det, -m[1] / det, -m[2] / det, m[0] / det]
}

///|
/// 2×2 乘 2×2（row-major）。
pub fn mul2(a : Array[Double], b : Array[Double]) -> Array[Double] {
  [
    a[0] * b[0] + a[1] * b[2],
    a[0] * b[1] + a[1] * b[3],
    a[2] * b[0] + a[3] * b[2],
    a[2] * b[1] + a[3] * b[3],
  ]
}

///|
/// 2×2 乘 2 向量。
pub fn mv2(a : Array[Double], v : Array[Double]) -> Array[Double] {
  [a[0] * v[0] + a[1] * v[1], a[2] * v[0] + a[3] * v[1]]
}

///|
/// 自然梯度步 F⁻¹g。
pub fn natural_step(f : Array[Double], g : Array[Double]) -> Array[Double] {
  mv2(inv2(f), g)
}

///|
/// T3-fig-1 殘差：‖F_φ⁻¹g_φ − J⁻¹(F_θ⁻¹g_θ)‖_max。
/// h(θ) = (θ₀ + 2θ₁, 3θ₀ + θ₁)（J = [[1,2],[3,1]]，非對稱 → 普通梯度不變性失效）。
pub fn natural_invariance_residual(
  mu : Double,
  sig2 : Double,
  g : Array[Double],
) -> Double {
  if g.length() != 2 {
    abort("natural_invariance_residual: g must have length 2")
  }
  let f = fisher_gaussian(mu, sig2)
  let step = natural_step(f, g)
  // J = [[1,2],[3,1]]：det = −5、J⁻¹ = (1/det)·[[1,−2],[−3,1]]
  let jd = 1.0 * 1.0 - 2.0 * 3.0 // det = −5
  let ji = [1.0 / jd, -2.0 / jd, -3.0 / jd, 1.0 / jd]
  let j = [1.0, 2.0, 3.0, 1.0]
  // 自然梯度是逆變向量：n_φ = J·n_θ（Δφ ≈ JΔθ 與 h(θ+Δθ) 一階相容）
  let expect = mv2(j, step)
  // g_φ = J⁻ᵀ g_θ；J⁻ᵀ = transpose of ji
  let jit = [ji[0], ji[2], ji[1], ji[3]]
  let gphi = mv2(jit, g)
  // F_φ = J⁻ᵀ F_θ J⁻¹
  let fphi = mul2(mul2(jit, f), ji)
  let got = natural_step(fphi, gphi)
  let d0 = (got[0] - expect[0]).abs()
  let d1 = (got[1] - expect[1]).abs()
  if d0 > d1 {
    d0
  } else {
    d1
  }
}

///|
/// T3-fig-1 見證：一般梯度不按向量變換 —— 正確變換 J⁻ᵀg ≠ J·g（非對稱 J 下必異），
/// 故普通梯度下降不具坐標無關性（自然梯度才有）。
pub fn plain_gradient_coord_witness(g : Array[Double]) -> Bool {
  let j = [1.0, 2.0, 3.0, 1.0]
  let jd = -5.0
  let ji = [1.0 / jd, -2.0 / jd, -3.0 / jd, 1.0 / jd]
  let jit = [ji[0], ji[2], ji[1], ji[3]]
  let correct = mv2(jit, g) // 條件變換（餘變）
  let as_vector = mv2(j, g) // 若梯度是向量應有的變換
  (correct[0] - as_vector[0]).abs() > 1.0e-9 ||
  (correct[1] - as_vector[1]).abs() > 1.0e-9
}
