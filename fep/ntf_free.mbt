///|
/// ---------------- 範疇3 · 融合層之對偶空間自由能步（演算法 A2） ----------------
/// 自由能原理觀點：張量儲存 T 之自由能梯度即預測誤差
///     E = K − T（觀測 K、儲存 T），
/// 在對偶（伴隨）空間中回投：PE = P·E（P = QᵀQ 為正交投影子）。
/// 沿 PE 之最優步長 η* = ⟨PE, E⟩/‖PE‖²（Cauchy–Schwarz），
///     T' = T + η*·PE。
/// 定理：
///   T-ntf-free-1【配對恆等式】⟨PE, E⟩ = ‖PE‖²（P 自伴且冪等）。
///   T-ntf-free-2【單調與一步歸零】‖E'‖ ≤ ‖E‖；且 E ∈ range(P) 時 ‖E'‖ = 0。
///   T-ntf-free-3【最優性】η* 使 ‖E − ηPE‖² 取極小（對 η 之駐點）。
///
/// 對應 eDSL 語法：e_ntf_free（fep/edsl3.mbt 語法十七）。

///|
/// 對偶空間自由能步：回傳 (更新後儲存、更新前誤差範數、更新後誤差範數)。
/// 實作委派範疇2（optics）之 `@optics.ntf_dual_step`（單一真實來源，避免雙份實作漂移）。
pub fn ntf_free_step(
  k : @markov.Kernel,
  t : @markov.Kernel,
  q : @markov.Kernel,
) -> (@markov.Kernel, Double, Double) {
  @optics.ntf_dual_step(k, t, q)
}

///|
/// T-ntf-free-1 配對恆等式殘差 |⟨PE, E⟩ − ‖PE‖²| / max(1, ‖PE‖²)。
/// 委派 `@optics.dual_pairing_residual_n`。
pub fn ntf_free_pairing_residual(
  e : @markov.Kernel,
  q : @markov.Kernel,
) -> Double {
  @optics.dual_pairing_residual_n(e, q)
}

///|
/// T-ntf-free-3 最優步長 η* = ⟨PE, E⟩/‖PE‖²（‖PE‖ = 0 時取 0）。
/// 委派 `@optics.dual_optimal_eta`。
pub fn ntf_free_optimal_eta(e : @markov.Kernel, q : @markov.Kernel) -> Double {
  @optics.dual_optimal_eta(e, q)
}

///|
/// T-ntf-free-2 下降比：after/before（≤ 1；一步歸零時為 0）。
pub fn ntf_free_descent_ratio(
  k : @markov.Kernel,
  t : @markov.Kernel,
  q : @markov.Kernel,
) -> Double {
  let (_, before, after) = ntf_free_step(k, t, q)
  if before <= 1.0e-300 {
    0.0
  } else {
    after / before
  }
}
