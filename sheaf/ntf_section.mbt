///|
/// ---------------- 範疇4 · 部分張量之截面黏合（商空間演算法 A3 之層論語義） ----------------
/// 層論讀法：部分張量（帶觀測遮罩之張量）是「觀測站點上的截面」；黏合把截面延拓
/// 到全部模態。截面在未觀測補空間上沒有資訊，延拓在該處不唯一，而且任何指定單一
/// 延拓的作法都依賴座標（T-ntf-2）。故黏合的結果是（期望張量, 變異數預算）：
/// 期望張量在觀測模態上等於截面，補空間只給各向同性的能量。
///
/// 定理：
///   T-ntf-sec-1【限制—黏合律】λ = 0 時 glue(s) 的期望張量 = s；
///               前 r 個模態的限制 = s 當且僅當 r ≥ 觀測秩。
///   T-ntf-sec-2【容量單調】λ = 0 時期望能量 E‖glue(s)‖² = ‖s‖² + 預算 ≥ ‖s‖²。
///   T-ntf-sec-3【模態計數】層的模態數 = r_obs = #{i : σ_i > τ}；其餘
///               min(rows, cols) − r_obs 個模態只計入預算，不指派方向。
///
/// 對應 eDSL 語法：NtfSection（sheaf/edsl.mbt）。

///|
/// 以遮罩取截面：s = K ⊙ mask（mask 長度 = rows·cols，列主序）。
pub fn ntf_section_mask(
  k : @markov.Kernel,
  mask : Array[Bool],
) -> @markov.Kernel {
  if mask.length() != k.rows * k.cols {
    abort("ntf_section_mask: mask length must be rows*cols")
  }
  @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    if mask[i * k.cols + j] {
      @markov.at(k, i, j)
    } else {
      0.0
    }
  })
}

///|
/// T-ntf-sec-3 觀測模態數 r_obs = #{i : σ_i > τ}。
pub fn ntf_section_rank(s : @markov.Kernel, tau : Double) -> Int32 {
  @optics.svd_small(s).s.filter(x => x > tau).length()
}

///|
/// 黏合：對截面 s 作自由能融合（不截斷），未觀測模態的能量記入預算。
pub fn ntf_section_glue(
  s : @markov.Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
) -> @optics.NtfLayer {
  @optics.ntf_fuse(s, lambda, eps, tau, 0.0)
}

///|
/// T-ntf-sec-1 限制—黏合殘差：黏合後取前 r 個模態，與截面的最大差（λ = 0 時應為 0）。
pub fn ntf_section_restrict_residual(
  s : @markov.Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
  r_obs : Int32,
) -> Double {
  let layer = ntf_section_glue(s, lambda, eps, tau)
  @markov.max_diff(@optics.ntf_read(layer, modes=r_obs), s)
}

///|
/// T-ntf-sec-2 容量增益：E‖glue(s)‖² − ‖s‖²（λ = 0 時 = 預算 ≥ 0）。
pub fn ntf_section_capacity_gain(
  s : @markov.Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
) -> Double {
  ntf_section_glue(s, lambda, eps, tau).energy() - @markov.fro2(s)
}
