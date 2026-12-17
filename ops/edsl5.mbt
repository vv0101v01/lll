///|
/// ---------------- 範疇5：操作元與動力系統 eDSL（19 種） ----------------
/// 14 種高階（原 12 + e_coarsen 有界損失商圖壓縮 + 第三輪 e_colgen 列生成）
/// + 5 種底層優化（e_sram / e_fuse / e_tile / e_pim
///   + 第四輪 e_ntf_sched：Tile 分塊＋V128 f64x2 FMA 硬體加速，實作見 ntf_sched.mbt）。
/// 馬可夫範疇公理基底：同 cat1–4（局部可執行公理套件，不公設 copy 自然性）。
/// 定理 T5-DSL1：18 種語法全可調用（edsl5_export = 18），底層等值由 T5-pf-* 覆蓋。
///
/// 新增高階語法 → 模組 → 定理：
/// | 語法       | 模組        | 定理        |
/// |------------|-------------|-------------|
/// | e_coarsen  | coarsen.mbt | T5-qc-1..4  |
/// | e_colgen   | colgen.mbt  | T-cg-1..5   |
/// | e_ntf_sched | ntf_sched.mbt | T-ntf-sch-1..3（底層硬體加速）|

///|
/// e_typed —— 有型操作元：交換律殘差。
pub fn e_typed(f : TypedOp, g : TypedOp, fp : TypedOp, gp : TypedOp) -> Double {
  interchange_residual(f, g, fp, gp)
}

///|
/// e_circuit —— 線路圖：串聯融合重寫殘差。
pub fn e_circuit(a : Array[TypedOp], b : Array[TypedOp]) -> Double {
  fuse_rewrite_residual(a, b)
}

///|
/// e_opalg —— 操作元代數：馬可夫算子複合封閉殘差。
pub fn e_opalg(ops : Array[TypedOp]) -> Double {
  markov_closure_residual(ops)
}

///|
/// e_trace —— 跡么半範疇：曳尾公理殘差。
pub fn e_trace(x : Int32) -> Double {
  trace_yanking_residual(x)
}

///|
/// e_poly —— 多項式函子：單位律見證 (P∘1) ≅ P ≅ (1∘P)（對 p、q 皆驗）。
pub fn e_poly(p : Poly, q : Poly) -> Bool {
  poly_equiv(poly_compose(p, poly_unit()), p) &&
  poly_equiv(poly_compose(poly_unit(), p), p) &&
  poly_equiv(poly_compose(q, poly_unit()), q) &&
  poly_equiv(poly_compose(poly_unit(), q), q)
}

///|
/// e_dynorg —— 動態組織：輸送涵子性殘差。
pub fn e_dynorg(
  f : Array[Int32],
  nb : Int32,
  g : Array[Int32],
  nc : Int32,
  s : Array[Double],
) -> Double {
  transport_functorial_residual(f, nb, g, nc, s)
}

///|
/// e_odsys —— 開放動力系統：串聯結合律殘差。
pub fn e_odsys(s1 : OpenSys, s2 : OpenSys, s3 : OpenSys) -> Double {
  series_associative_residual(s1, s2, s3)
}

///|
/// e_flow —— 切叢與流：流半群殘差。
pub fn e_flow(m : Array[Double], n : Int32, s : Double, t : Double) -> Double {
  flow_semigroup_residual(m, n, s, t)
}

///|
/// e_dyncat —— 動力系統雙範疇：交換律殘差。
pub fn e_dyncat(
  s1 : Array[Double],
  s2 : Array[Double],
  t1 : Array[Double],
  t2 : Array[Double],
  n1 : Int32,
  n2 : Int32,
) -> Double {
  interchange_law_residual(s1, s2, t1, t2, n1, n2)
}

///|
/// e_bisim —— 互模擬：最大互模擬之等價性殘差（0 = 等價）。
pub fn e_bisim(f : Array[Int32], obs : Array[Int32], n : Int32) -> Double {
  bisim_equivalence_residual(f, obs, n)
}

///|
/// e_sds —— 隨機動力系統：Chapman–Kolmogorov 殘差。
pub fn e_sds(p : @markov.Kernel, k : Int32, m : Int32) -> Double {
  chapman_kolmogorov_residual(p, k, m)
}

///|
/// e_behav —— 行為函子：恆等行為殘差。
pub fn e_behav(n : Int32, inputs : Array[Array[Double]]) -> Double {
  behavior_identity_residual(n, inputs)
}

///|
/// e_sram —— SRAM 暫存器駐留（底層優化 1）：省下之 DRAM 存取數。
pub fn e_sram(seq : Array[Int32], n_addrs : Int32, cap : Int32) -> Int32 {
  sram_saved_accesses(seq, n_addrs, cap)
}

///|
/// e_fuse —— 算子融合（底層優化 2）：融合等值殘差。
pub fn e_fuse(
  f : (Double) -> Double,
  g : (Double) -> Double,
  x : Array[Double],
) -> Double {
  fuse_residual(f, g, x)
}

///|
/// e_tile —— Tile 分塊（底層優化 3）：分塊乘等值殘差。
pub fn e_tile(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
  bs : Int32,
) -> Double {
  tile_residual(a, b, n, bs)
}

///|
/// e_pim —— PIM 近存計算（底層優化 4）：歸約等值殘差。
pub fn e_pim(x : Array[Double], banks : Int32) -> Double {
  pim_sum_residual(x, banks)
}

///|
/// e_coarsen —— 有界損失商圖壓縮：粗粒化缺陷 r(K, π)（T5-qc-1..2）。
pub fn e_coarsen(k : @markov.Kernel, part : Partition) -> Double {
  coarsening_residual(k, part)
}

///|
/// e_colgen —— 列生成（revised simplex + 定價）：回傳 (obj, 最優, 對偶間隙)。
pub fn e_colgen(
  lp : Lp,
  init_basis : Array[Int32],
  max_iter : Int32,
) -> (Double, Bool, Double) {
  let r = cg_solve(lp, init_basis, max_iter)
  (r.obj, r.optimal, cg_duality_gap(lp, r))
}

///|

///|
/// e_ntf_sched —— 神經張量融合層之排程與硬體加速（底層優化 5）：
/// Tile 分塊 + V128 f64x2 融合乘加的投影儲存；回傳與 naive 投影之等值殘差
/// （T-ntf-sch-1，恆 < 1e-12）與 lane 覆蓋率（T-ntf-sch-2）。
pub fn e_ntf_sched(
  k : @markov.Kernel,
  q : @markov.Kernel,
  bs : Int32,
) -> (Double, Double) {
  (ntf_sched_residual(k, q, bs), ntf_sched_lane_coverage(k.cols))
}

///|
/// eDSL 總數匯出（= 19 = 14 高階 + 5 底層）。
pub fn edsl5_export() -> Int32 {
  19
}
