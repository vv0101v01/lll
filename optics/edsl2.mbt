///|
/// ---------------- 範疇2 eDSL：18 種新語法（15 高階 + 3 底層優化） ----------------
/// 沿用範疇1 eDSL 慣例：以馬可夫範疇公理（@markov）為基底，
/// 每個詞條封裝一個範疇2 結構的構造或定理殘差，可組合、可驗證。
///
/// 高階（14，語法 → 模組 → 定理）：
/// | 語法     | 模組        | 定理            |
/// |----------|-------------|-----------------|
/// | e_action   | action.mbt    | T2-ac-1..2   |
/// | e_pdouble  | pdouble.mbt   | T2-pd-1..3   |
/// | e_repar2   | pdouble.mbt   | T2-pd-2（重參數化 2-態射）|
/// | e_optic    | optic.mbt     | T2-op-1..3   |
/// | e_coend    | coend.mbt     | T2-co-1..2   |
/// | e_residual | residual.mbt  | T2-rs-1..2   |
/// | e_tambara  | tambara.mbt   | T2-tm-1..2   |
/// | e_six      | six.mbt       | T2-sx-1..2   |
/// | e_groth    | groth.mbt     | T2-gr-1..3   |
/// | e_blex     | blex.mbt      | T2-ex-1..2   |
/// | e_bvar     | bvar.mbt      | T2-vb-1..2   |
/// | e_popt     | popt.mbt      | T2-po-1..2   |
/// | e_fb       | fb.mbt        | T2-fb-1..3   |
/// | e_dyn      | dynamic.mbt   | T2-dy-1..4   |
/// | e_ntf_lens | ntf_lens.mbt  | T-ntf-lens-1..2（融合層 = 貝氏透鏡）|
///
/// 底層（3）：
/// | e_cl   | perf.mbt | T2-pf-1（Cache Line 命中率）|
/// | e_dma  | perf.mbt | T2-pf-2（DMA 分段預取）    |
/// | e_db   | perf.mbt | T2-pf-3（雙緩衝 zero-copy） |
///
/// 習慣：高階詞條回報定理殘差（0 ⇔ 定理成立）或構造物件；
/// 低層詞條回報可觀測的效能語意（統計、搬運結果、緩衝句柄）。

///|
/// 範疇2 eDSL 語法配額：18（15 高階 + 3 底層；T-dsl-4 分斷言用）。
pub fn edsl2_export() -> Int32 {
  18
}

///|
/// 語法一：作用範疇等變檢驗 —— max ‖f∘σ − τ∘f‖（T2-ac-1）。
pub fn e_action(
  sigma : @markov.Kernel,
  tau : @markov.Kernel,
  f : @markov.Kernel,
) -> Double {
  action_hom_residual(sigma, tau, f)
}

///|
/// 語法二：雙參數化態射的重參數化封閉殘差（2-cell v : f ⇒ g；T2-pd-1/pd-2）。
pub fn e_pdouble(v : @markov.Kernel, f : Param1, g : Param1) -> Double {
  repar2_residual(v, f, g)
}

///|
/// 語法三：重參數化 2-態射 —— 以參數同構 u : P≅P 構造 Param1（f = id⊗u；T2-pd-2）。
pub fn e_repar2(u : @markov.Kernel, s : Int32) -> Param1 {
  if !@markov.is_stochastic_iso(u) {
    abort("e_repar2: u must be a permutation")
  }
  mk_param1(s, s, u.rows, @markov.tensor(@markov.idn(s), u))
}

///|
/// 語法四：雙向光學合成封閉 —— 合成後三律殘差最大值（T2-op-2）。
pub fn e_optic(l1 : @markov.Lens, l2 : @markov.Lens) -> Double {
  lens_law_max(comp_lens(l1, l2))
}

///|
/// 語法五：餘端商的類數（π₀ 實例；T2-co-2）。
pub fn e_coend(d : CoendData) -> Int32 {
  n_classes(coend_classes(d))
}

///|
/// 語法六：殘差物件（上下文記憶）全概率復原殘差（T2-rs-1）。
pub fn e_residual(mu : @markov.Kernel, f : @markov.Kernel) -> Double {
  total_probability_residual(remember(mu, f))
}

///|
/// 語法七：坦巴拉模組自然性殘差（T2-tm-2；g : y→y′）。
pub fn e_tambara(d : Int32, x : Int32, g : @markov.Kernel) -> Double {
  tambara_natural_residual(d, x, g.rows, g)
}

///|
/// 語法八：狀態索引族的律殘差最大值（T2-sx-1）。
pub fn e_six(fl : FiberLens) -> Double {
  fiber_lens_residual(fl)
}

///|
/// 語法九：格羅滕迪克總空間透鏡的律殘差（T2-gr-3）。
pub fn e_groth(fl : FiberLens) -> Double {
  lens_law_max(groth_total(fl))
}

///|
/// 語法十：精確貝氏透鏡精確性殘差（GetPut/全概率，T2-ex-1）。
pub fn e_blex(mu : @markov.Kernel, o : @markov.Kernel) -> Double {
  ex_getput_residual(mk_exact(mu, o))
}

///|
/// 語法十一：ELBO 恆等式殘差 |ln ν − ELBO − KL(q‖p)|（T2-vb-1）。
pub fn e_bvar(
  mu : @markov.Kernel,
  o : @markov.Kernel,
  y : Int32,
  q : @markov.Kernel,
) -> Double {
  (elbo_gap(mu, o, y, q) - kl_q_post(mu, o, y, q)).abs()
}

///|
/// 語法十二：參數化光學三律殘差最大值（T2-po-1）。
pub fn e_popt(l : ParamLens) -> Double {
  popt_law_max(l)
}

///|
/// 語法十三：散度反饋橋恆等式殘差 |E_y[KL(p‖q) − (H(μ)+KL(μ‖q)−H(X|Y))]|（T2-fb-2）。
pub fn e_fb(
  mu : @markov.Kernel,
  o : @markov.Kernel,
  q : @markov.Kernel,
) -> Double {
  let l = mk_feedback(mk_exact(mu, o), q)
  (fb_bridge_lhs(l) - fb_bridge_rhs(l)).abs()
}

///|
/// 語法十四：動態系統深度 k 軌跡不變量失配數（T2-dy-4）。
pub fn e_dyn(l : DynLens, g : DynLens, k : Int32) -> Double {
  dyn_trace_residual(l, g, k)
}

///|
/// 語法十五（底層）：Cache Line 命中/未命中率（行主序 vs stride 可比較，T2-pf-1）。
pub fn e_cl(
  arr : Array[Double],
  lines : Int32,
  window : Int32,
) -> (Double, Double) {
  cl_stats(arr, lines, window)
}

///|
/// 語法十六（底層）：DMA 分段預取搬運（= 直接複製，T2-pf-2）。
pub fn e_dma(
  src : Array[Double],
  off : Int32,
  len : Int32,
  staging : Array[Double],
  stage_len : Int32,
) -> Array[Double] {
  dma_stage(src, off, len, staging, stage_len)
}

///|
/// 語法十七（底層）：雙緩衝區句柄（front 寫入 + swap 零拷貝，T2-pf-3）。
pub fn e_db(n : Int32) -> DblBuf {
  mk_dbl_buf(n)
}

///|
/// 語法十八（高階，第四輪）：神經張量融合層之雙向光學——
/// get（讀出座標）／put（自由能收縮寫回）之 put-get 律殘差
/// （T-ntf-lens-1：r ≥ rank K 時為 0）與收縮律殘差（T-ntf-lens-2：恆 0）。
pub fn e_ntf_lens(
  k : @markov.Kernel,
  q : @markov.Kernel,
  lambda : Double,
  eps : Double,
) -> (Double, Double) {
  (ntf_lens_roundtrip_residual(k, q), ntf_lens_shrink_residual(k, lambda, eps))
}
