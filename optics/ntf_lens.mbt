///|
/// ---------------- 範疇2 · 神經張量融合層之雙向光學（貝氏透鏡語意） ----------------
/// 融合層之「讀出／寫回」構成雙向光學（optic）：
///     get : K ↦ C = K·Qᵀ       （自張量讀出座標，rows×r）
///     put : C ↦ C·Q            （座標寫回張量）
/// 寫回前先套自由能駐點收縮（範疇1 ntf.mbt 之 T-ntf-1），使「寫」亦遵守
/// 自由能最小化——此即貝氏透鏡 put 之自由能版本。
///
/// 定理：
///   T-ntf-lens-1 put∘get = id：Q 張滿 K 之列空間（r ≥ rank K）時
///                ‖put(get(K)) − K‖ = 0（透鏡 put-get 律）。
///   T-ntf-lens-2 收縮律：以譜 σ*(λ) 寫回時能量比
///                ρ = Σσ*²/Σσ² ≤ 1，且 λ = 0 ⇒ ρ = 1（無損透鏡）。
///
/// 對應 eDSL 語法：e_ntf_lens（optics/edsl2.mbt 語法十八）。

///|
/// get：讀出座標 C = K·Qᵀ（rows×r）。
pub fn ntf_lens_get(k : @markov.Kernel, q : @markov.Kernel) -> @markov.Kernel {
  @markov.matmul(k, @markov.transpose(q))
}

///|
/// put：座標寫回 C·Q（rows×cols）。
pub fn ntf_lens_put(c : @markov.Kernel, q : @markov.Kernel) -> @markov.Kernel {
  @markov.matmul(c, q)
}

///|
/// T-ntf-lens-1 put-get 律殘差：‖put(get(K)) − K‖。
pub fn ntf_lens_roundtrip_residual(
  k : @markov.Kernel,
  q : @markov.Kernel,
) -> Double {
  @markov.max_diff(ntf_lens_put(ntf_lens_get(k, q), q), k)
}

///|
/// T-ntf-lens-2 自由能收縮之能量比 ρ = Σσ*²/Σσ²（σ* 為 λ 下之駐點譜）。
/// 委派範疇1 `@markov.ntf_fe_store`（單一真實來源）。
pub fn ntf_lens_shrink_ratio(
  k : @markov.Kernel,
  lambda : Double,
  eps : Double,
) -> Double {
  let (_, rho) = @markov.ntf_fe_store(k, lambda, eps)
  rho
}

///|
/// T-ntf-lens-2 收縮律殘差：max(0, ρ − 1)（ρ ≤ 1 之違反量，恆為 0）。
pub fn ntf_lens_shrink_residual(
  k : @markov.Kernel,
  lambda : Double,
  eps : Double,
) -> Double {
  let rho = ntf_lens_shrink_ratio(k, lambda, eps)
  if rho > 1.0 {
    rho - 1.0
  } else {
    0.0
  }
}

///|
/// 融合層寫回（put 之完整版）：以自由能駐點譜寫回，回傳 (寫回張量、能量比 ρ)。
/// 委派 `@markov.ntf_fe_store`。
pub fn ntf_lens_put_free(
  k : @markov.Kernel,
  lambda : Double,
  eps : Double,
) -> (@markov.Kernel, Double) {
  @markov.ntf_fe_store(k, lambda, eps)
}
