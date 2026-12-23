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
/// 費雪矩陣（2×2，row-major 長度 4）；高斯族費雪與 μ 無關（僅依 σ²）。
pub fn fisher_gaussian(sig2 : Double) -> Array[Double] {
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
/// T3-fig-1 殘差：‖F_φ⁻¹g_φ − J·(F_θ⁻¹g_θ)‖_max（自然梯度逆變）。
/// h(θ) = (θ₀ + 2θ₁, 3θ₀ + θ₁)（J = [[1,2],[3,1]]，非對稱 → 普通梯度不變性失效）。
pub fn natural_invariance_residual(sig2 : Double, g : Array[Double]) -> Double {
  if g.length() != 2 {
    abort("natural_invariance_residual: g must have length 2")
  }
  let f = fisher_gaussian(sig2)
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
  @markov.max_err(d0, d1)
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

///|
/// ===== 三空間特化（普適定理置換：T3-fig-1 → 正交／對偶／商） =====
///   [正交空間] T3-fig-5 `fig_orth_check`：費雪矩陣之重參數化
///     F_φ = J⁻ᵀF_θJ⁻¹ 保對稱正定（合同變換）；自然步不變
///     F_φ⁻¹g_φ = J·F_θ⁻¹g_θ（FΔ = g 面）。
///   [對偶空間] T3-fig-6 `fig_dual_check`：兩變換路徑——餘變路徑
///     g_φ = J⁻ᵀg_θ 經 F_φ⁻¹ 後與向量路徑 J·(F_θ⁻¹g_θ) 同值；
///     普通梯度之非向量見證（坐標依賴）。
///   [商空間]   T3-fig-7 `fig_quot_check`：物理能量在重參數化下不變
///     L̂(h(θ)) = L(θ)（商＝規範自由度）；未經 h 之裸坐標識別
///     不變性失效見證（gauge artifact）。

///|
/// 費雪之合同重參數化：F_φ = J⁻ᵀ F_θ J⁻¹（2×2 row-major）。
fn congruence_f(ji : Array[Double], f : Array[Double]) -> Array[Double] {
  let jit = [ji[0], ji[2], ji[1], ji[3]] // J⁻ᵀ
  mul2(mul2(jit, f), ji)
}

///|
/// T3-fig-5 正交特化：F_φ 對稱正定 + 自然步不變。
pub fn fig_orth_check() -> Bool {
  let f = fisher_gaussian(2.5)
  // J = [[1,2],[3,1]]、J⁻¹（det = −5）
  let jd = -5.0
  let ji = [1.0 / jd, -2.0 / jd, -3.0 / jd, 1.0 / jd]
  let fphi = congruence_f(ji, f)
  let mut ok = true
  // 對稱
  if !((fphi[1] - fphi[2]).abs() <= 1.0e-12) {
    ok = false
  }
  // 正定：det > 0 且 trace > 0
  let det = fphi[0] * fphi[3] - fphi[1] * fphi[2]
  let tr = fphi[0] + fphi[3]
  if !(det > 0.0) || !(tr > 0.0) {
    ok = false
  }
  // FΔ = g：自然步不變（掃描多組 g）
  for g in [[1.0, 0.5], [-2.0, 3.0], [0.7, -1.4]] {
    let r = natural_invariance_residual(2.5, g)
    if !(r <= 1.0e-9) {
      ok = false
    }
  }
  // 正定性之直接面：F_φ⁻¹ 存在且 F_φ·F_φ⁻¹ = I
  let fi = inv2(fphi)
  let id2 = mul2(fphi, fi)
  if !((id2[0] - 1.0).abs() <= 1.0e-12) || !((id2[3] - 1.0).abs() <= 1.0e-12) {
    ok = false
  }
  if !(id2[1].abs() <= 1.0e-12) || !(id2[2].abs() <= 1.0e-12) {
    ok = false
  }
  ok
}

///|
/// T3-fig-6 對偶特化：餘變／向量兩路徑同值 + 普通梯度見證。
pub fn fig_dual_check() -> Bool {
  let mut ok = true
  for g in [[1.0, 0.0], [0.0, 1.0], [2.0, -3.0]] {
    let f = fisher_gaussian(1.7)
    let jd = -5.0
    let ji = [1.0 / jd, -2.0 / jd, -3.0 / jd, 1.0 / jd]
    let j = [1.0, 2.0, 3.0, 1.0]
    // 向量路徑：J·(F_θ⁻¹ g_θ)
    let step = natural_step(f, g)
    let as_vec = mv2(j, step)
    // 餘變路徑：g_φ = J⁻ᵀ g_θ，再 F_φ⁻¹ g_φ
    let jit = [ji[0], ji[2], ji[1], ji[3]]
    let gphi = mv2(jit, g)
    let fphi = congruence_f(ji, f)
    let as_covec = natural_step(fphi, gphi)
    if !((as_vec[0] - as_covec[0]).abs() <= 1.0e-9) {
      ok = false
    }
    if !((as_vec[1] - as_covec[1]).abs() <= 1.0e-9) {
      ok = false
    }
    // 普通梯度不按向量變換（嚴格失配見證）
    if !plain_gradient_coord_witness(g) {
      ok = false
    }
  }
  ok
}

///|
/// T3-fig-7 商特化：能量不變 + 裸坐標識別失效見證。
pub fn fig_quot_check() -> Bool {
  // 物理能量 L(θ) = 0.5(θ₀² + 2θ₁²)
  let l = fn(t0 : Double, t1 : Double) -> Double {
    0.5 * (t0 * t0 + 2.0 * t1 * t1)
  }
  let h = fn(t0 : Double, t1 : Double) -> (Double, Double) {
    (t0 + 2.0 * t1, 3.0 * t0 + t1)
  }
  let mut ok = true
  // L̂(φ) := L(h⁻¹(φ))：商映射下能量良定（與坐標選擇無關）
  let hinv = fn(p0 : Double, p1 : Double) -> (Double, Double) {
    let jd = -5.0
    let t0 = (1.0 * p0 + -2.0 * p1) / jd
    let t1 = (-3.0 * p0 + 1.0 * p1) / jd
    (t0, t1)
  }
  for t0 in [1.0, -2.5, 0.3] {
    for t1 in [2.0, 0.7, -1.1] {
      let (p0, p1) = h(t0, t1)
      let (u0, u1) = hinv(p0, p1)
      // L̂(h(θ)) = L(θ)：經 h⁻¹ 復原後同物理能量
      if !((l(u0, u1) - l(t0, t1)).abs() <= 1.0e-12) {
        ok = false
      }
      // h⁻¹∘h = id（商映射可逆）
      if !((u0 - t0).abs() <= 1.0e-12) || !((u1 - t1).abs() <= 1.0e-12) {
        ok = false
      }
    }
  }
  // 見證：存在 θ 使「未經 h 的裸值」L(φ) ≠ L(θ)（gauge artifact）
  let t0 = 1.0
  let t1 = 1.0
  let (p0, p1) = h(t0, t1)
  let raw_phi = 0.5 * (p0 * p0 + 2.0 * p1 * p1)
  if !((raw_phi - l(t0, t1)).abs() > 1.0e-6) {
    ok = false
  }
  // h 可逆（det ≠ 0）：商映射良定
  let jd = 1.0 * 1.0 - 2.0 * 3.0
  if !(jd.abs() >= 1.0e-12) {
    ok = false
  }
  ok
}
