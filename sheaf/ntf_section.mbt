///|
/// ---------------- 範疇4 · 部分張量之截面黏合（商空間演算法 A3 之層論語義） ----------------
/// 層論讀法：部分張量（帶觀測遮罩之張量）是「觀測站點上的截面」；
/// 自由能奇異值補全即「黏合（gluing）」——把截面延拓到全部模態。
/// 限制（restrict）取融合層座標之前 r 個模態（r = 觀測數值秩），
/// 黏合（glue）補上正交補方向之容量先驗譜。
///
/// 何以限制必須在**層座標**中定義：黏合把未觀測模態一律補成容量先驗 σ̄，
/// 故黏合後之譜可退化（多個模態等值 σ̄）。退化譜之重新分解不唯一，
/// 「取首模態」不再是黏合之左逆；因此在融合層自身之正交基
/// （u_t, v_t, σ*_t）中取前 r 模態，限制—黏合律才成立。
/// 此即商空間語意：黏合 ≅ 商映射之截面，限制 ≅ 商座標之投影。
///
/// 定理：
///   T-ntf-sec-1【限制—黏合律】restrict_r(glue(s)) = s：
///               λ = 0 時 ‖prefix_r(glue(s)) − s‖ = 0（黏合不擾動既有截面）。
///   T-ntf-sec-2【容量單調】黏合後總能量 ≥ 截面能量（正交補方向只增不減）。
///   T-ntf-sec-3【模態計數】觀測模態數 r_obs = #{i : σ_i > τ}，
///               glue 之模態數 = min(rows, cols)（補至滿維）。
///
/// 對應 eDSL 語法：e_ntf_section（sheaf/edsl4.mbt 語法二十二）。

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
  let sp = @optics.svd_small(s, 64)
  let mut r = 0
  for i in 0..<sp.s.length() {
    if sp.s[i] > tau {
      r = r + 1
    }
  }
  r
}

///|
/// 黏合（層句柄）：對截面 s 作自由能奇異值補全，回傳融合層。
pub fn ntf_section_glue_layer(
  s : @markov.Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
) -> @optics.NtfLayer {
  @optics.ntf_fuse(s, lambda, eps, tau, 0.0)
}

///|
/// 黏合（張量）：回傳 (黏合張量、觀測模態數 r_obs)。
pub fn ntf_section_glue(
  s : @markov.Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
) -> (@markov.Kernel, Int32) {
  let layer = ntf_section_glue_layer(s, lambda, eps, tau)
  (@optics.ntf_read(layer), ntf_section_rank(s, tau))
}

///|
/// 限制：在融合層座標中取前 r 個模態之部分和 Σ_{t<r} σ*_t u_t v_tᵀ。
pub fn ntf_section_restrict(
  layer : @optics.NtfLayer,
  r : Int32,
) -> @markov.Kernel {
  let rmax = layer.sigma.length()
  let rr = if r < 0 { 0 } else if r > rmax { rmax } else { r }
  @markov.Kernel(rows=layer.dims[0], cols=layer.dims[1], fn(i, j) {
    let mut acc = 0.0
    for t in 0..<rr {
      acc = acc +
        layer.sigma[t] * @markov.at(layer.u, i, t) * @markov.at(layer.q, t, j)
    }
    acc
  })
}

///|
/// T-ntf-sec-1 限制—黏合殘差：‖prefix_r(glue(s)) − s‖（層座標；
/// λ = 0 時應為 0）。
pub fn ntf_section_restrict_residual(
  s : @markov.Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
  r_obs : Int32,
) -> Double {
  let layer = ntf_section_glue_layer(s, lambda, eps, tau)
  @markov.max_diff(ntf_section_restrict(layer, r_obs), s)
}

///|
/// T-ntf-sec-2 容量增益：‖glue(s)‖² − ‖s‖²（≥ 0；補全只增加容量）。
pub fn ntf_section_capacity_gain(
  s : @markov.Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
) -> Double {
  let (glued, _) = ntf_section_glue(s, lambda, eps, tau)
  @optics.fro2(glued) - @optics.fro2(s)
}
