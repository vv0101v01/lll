///|
/// ---------------- 範疇4：層論與黏合原理 eDSL（22 種） ----------------
/// 19 種高階（原 14 + 新 4：e_chord / e_jtree / e_hyper / e_coglue
/// + 第四輪 e_ntf_section：部分張量截面之黏合）+
/// 3 種底層優化（e_bsr / e_dirty / e_zview，實作見 perf4.mbt）。
/// 馬可夫範疇公理基底：同 cat1–3（局部可執行公理套件，不公設 copy 自然性）。
/// 定理 T4-DSL1：21 種語法全可調用（edsl4_export = 21），底層等值由 T4-pf-* 覆蓋。
///
/// 新增高階語法 → 模組 → 定理：
/// | 語法        | 模組            | 定理         |
/// |-------------|-----------------|--------------|
/// | e_chord     | chordal.mbt     | T4-ch-1..2   |
/// | e_jtree     | junction.mbt    | T4-jt-1..4   |
/// | e_hyper     | hypergraph.mbt  | T4-hg-1..4   |
/// | e_coglue    | cosheaf.mbt     | T4-coh-1..3  |
/// | e_ntf_section | ntf_section.mbt | T-ntf-sec-1..3 |

///|
/// e_restrict —— 預層限制映射（函式層截斷）。
pub fn e_restrict(
  v : Array[Double],
  mask_u : Int32,
  mask_v : Int32,
) -> Array[Double] {
  fn_restrict(v, mask_u, mask_v)
}

///|
/// e_site —— 景：格羅滕迪克拓撲公理 (J1)(J2)(J3)。
pub fn e_site(s : Site) -> Bool {
  j_axioms(s)
}

///|
/// e_descent —— 層條件：相容下降數據唯一黏合。
pub fn e_descent(
  su : Array[Double],
  mask_u : Int32,
  sv : Array[Double],
  mask_v : Int32,
) -> Bool {
  fn_glue_unique(su, mask_u, sv, mask_v)
}

///|
/// e_germ —— 芽：限制保芽殘差。
pub fn e_germ(v : Array[Double], mask_u : Int32, mask_v : Int32) -> Double {
  germ_restrict_residual(v, mask_u, mask_v)
}

///|
/// e_sheafify —— 層化函子：單位自然性殘差。
pub fn e_sheafify(
  c : Double,
  mask_u : Int32,
  mask_v : Int32,
  n : Int32,
) -> Double {
  sheafify_unit_natural(c, mask_u, mask_v, n)
}

///|
/// e_pullback —— 幾何態射拉回：自然性殘差。
pub fn e_pullback(
  s : Array[Double],
  mask_a : Int32,
  mask_u : Int32,
  mask_w : Int32,
) -> Double {
  pullback_natural_residual(s, mask_a, mask_u, mask_w)
}

///|
/// e_pushforward —— 幾何態射前推：單位自然性殘差。
pub fn e_pushforward(
  s : Array[Double],
  mask_a : Int32,
  mask_v : Int32,
  mask_vp : Int32,
) -> Double {
  unit_natural_residual(s, mask_a, mask_v, mask_vp)
}

///|
/// e_cellular —— 胞腔層：上邊界複形 δ¹δ⁰ = 0 殘差。
pub fn e_cellular(c : CellSheaf) -> Double {
  coboundary_residual(c)
}

///|
/// e_laplacian —— 層拉普拉斯：正半定恆等殘差。
pub fn e_laplacian(c : CellSheaf, x : Array[Double]) -> Double {
  let d0 = lap_psd_residual0(c, x)
  let d1 = lap_psd_residual1(c, x)
  if d0 > d1 {
    d0
  } else {
    d1
  }
}

///|
/// e_cech —— 切赫上同調：H⁰ 維數。
pub fn e_cech(cov : Array[Int32], n : Int32) -> Int32 {
  cech_h0_dim(cov, n)
}

///|
/// e_vorobev —— 沃羅比約夫：連結樹判定。
pub fn e_vorobev(contexts : Array[Int32]) -> Bool {
  has_join_tree(contexts)
}

///|
/// e_ci —— 條件獨立黏合：IPFP 邊緣復原殘差。
pub fn e_ci(
  margs : Array[@markov.Kernel],
  masks : Array[Int32],
  n_vars : Int32,
  n_pass : Int32,
) -> Double {
  let p = ipfp(margs, masks, n_vars, n_pass)
  ipfp_marginal_residual(p, margs, masks)
}

///|
/// e_maxent —— 最大熵提升：同邊緣 q 之 KL(q‖p*) ≥ 0。
pub fn e_maxent(
  p_star : @markov.Kernel,
  q : @markov.Kernel,
  masks : Array[Int32],
) -> Bool {
  maxent_witness(p_star, q, masks) && maxent_entropy_order(p_star, q)
}

///|
/// e_behaviour —— 時間區間行為層：限制函子性殘差。
pub fn e_behaviour(n : Int32) -> Double {
  behaviour_functorial_residual(n)
}

///|
/// e_bsr —— 分塊稀疏行 matvec（底層優化 1）。
pub fn e_bsr(
  full : Array[Double],
  n : Int32,
  bs : Int32,
  x : Array[Double],
) -> Double {
  bsr_residual(full, n, bs, x)
}

///|
/// e_dirty —— 髒標記局部擴散：增量 = 全量（底層優化 2）。
pub fn e_dirty(
  dag : Array[Array[Int32]],
  weight : Array[Array[Double]],
  bias : Array[Double],
  value : Array[Double],
  changed : Int32,
  new_val : Double,
) -> Double {
  dirty_equivalence_residual(dag, weight, bias, value, changed, new_val)
}

///|
/// e_zview —— zero-copy 視圖：切片/複合（底層優化 3）。
pub fn e_zview(v : ZView, i : Int32, m : Int32) -> Double {
  let a = zview_readslice_residual(v)
  let b = zview_compose_residual(v, i, m)
  if a > b {
    a
  } else {
    b
  }
}

///|
/// e_chord —— 弦圖轉化：MCS 三角化見證（弦性 ∧ 邊單調；T4-ch-1）。
pub fn e_chord(g : Graph) -> (Bool, Bool) {
  triangulation_witness(g)
}

///|
/// e_jtree —— 樹分解：團樹 running intersection 殘差（T4-jt-1）。
pub fn e_jtree(g : Graph) -> Double {
  let (bags, par) = junction_tree(g)
  running_intersection_residual(bags, par, g.n)
}

///|
/// e_hyper —— 超圖轉化：α-非循環（primal 弦） ∧ 對偶對合（T4-hg-1..2）。
pub fn e_hyper(h : Hypergraph) -> Bool {
  is_acyclic(h) && dual_involution_witness(h)
}

///|
/// e_coglue —— 超圖餘層黏合：分割函數等值殘差（T4-coh-1）。
pub fn e_coglue(c : Cosheaf) -> Double {
  cosheaf_glue_residual(c)
}

///|

///|
/// 語法二十二（高階，第四輪）：部分張量之截面黏合——
/// 限制—黏合律殘差（T-ntf-sec-1，λ = 0 時為 0）與容量增益（T-ntf-sec-2）。
pub fn e_ntf_section(
  s : @markov.Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
  r_obs : Int32,
) -> (Double, Double) {
  (
    ntf_section_restrict_residual(s, lambda, eps, tau, r_obs),
    ntf_section_capacity_gain(s, lambda, eps, tau),
  )
}

///|
/// eDSL 總數匯出（= 22 = 19 高階 + 3 底層）。
pub fn edsl4_export() -> Int32 {
  22
}
