///|
/// ---------------- 範疇3：精度與精度加權預測誤差 ----------------
/// 精度 Γ = 噪聲方差之逆（信息矩陣）；精度加權平方誤差
///     SWE(Γ, ε) = Σ_i Γ_i·ε_i²。
/// 定理：
///   T3-prec-1 最優精度：以精度為權重的加權平均，
///     w* = Γ* = 1/σ² 達到最小方差 var* = 1/Σ(1/σ²)（擾動見證 ≥）。
///   T3-prec-2 緮性：SWE(cΓ, ε) = c·SWE(Γ, ε)；零誤差 → 0。

///|
/// 精度加權平方誤差 SWE = Σ Γ_i ε_i²（Γ ≥ 0、同長度）。
pub fn swe(gammas : Array[Double], errors : Array[Double]) -> Double {
  if gammas.length() != errors.length() || gammas.length() < 1 {
    abort("swe: shape mismatch")
  }
  let mut acc = 0.0
  for i in 0..<gammas.length() {
    if gammas[i] < 0.0 {
      abort("swe: precision must be non-negative")
    }
    acc = acc + gammas[i] * errors[i] * errors[i]
  }
  acc
}

///|
/// 最優精度 Γ* = 1/σ²（逆方差）。
pub fn optimal_precision(variances : Array[Double]) -> Array[Double] {
  if variances.length() < 1 {
    abort("optimal_precision: empty")
  }
  Array::makei(variances.length(), fn(i) {
    if variances[i] <= 0.0 {
      abort("optimal_precision: variance must be positive")
    }
    1.0 / variances[i]
  })
}

///|
/// 以 w 為權重的加權平均估計方差：var = Σ w_i²σ_i² / (Σ w)²。
pub fn weighted_mean_var(
  w : Array[Double],
  variances : Array[Double],
) -> Double {
  if w.length() != variances.length() || w.length() < 1 {
    abort("weighted_mean_var: shape mismatch")
  }
  let mut sw = 0.0
  let mut num = 0.0
  for i in 0..<w.length() {
    sw = sw + w[i]
    num = num + w[i] * w[i] * variances[i]
  }
  if sw <= 0.0 {
    abort("weighted_mean_var: weights must sum positive")
  }
  num / (sw * sw)
}

///|
/// T3-prec-1 殘差：|var(w*) − 1/Σ(1/σ²)|（閉式等號）。
pub fn precision_optimality_residual(variances : Array[Double]) -> Double {
  let w = optimal_precision(variances)
  let v = weighted_mean_var(w, variances)
  let mut s = 0.0
  for i in 0..<variances.length() {
    s = s + 1.0 / variances[i]
  }
  (v - 1.0 / s).abs()
}

///|
/// T3-prec-1 見證：對最優權重的確定性擾動皆不更優（≥ var* − eps）。
pub fn precision_perturbation_witness(
  variances : Array[Double],
  delta : Array[Double],
) -> Bool {
  let w = optimal_precision(variances)
  let base = weighted_mean_var(w, variances)
  if w.length() != delta.length() {
    abort("precision_perturbation_witness: shape mismatch")
  }
  let wp = Array::makei(w.length(), fn(i) { w[i] + delta[i] })
  let mut sw = 0.0
  for i in 0..<wp.length() {
    sw = sw + wp[i]
  }
  if sw <= 0.0 {
    return true // 非法權重方向：視作不更優
  }
  weighted_mean_var(wp, variances) >= base - 1.0e-12
}
