///|
/// ---------------- 範疇5 · 融合投影之排程與硬體加速（V128 f64x2 FMA） ----------------
/// 底層優化語意：融合層之投影儲存 store = K·Qᵀ·Q 以
///   ① Tile 分塊（列塊 bs）控制工作集大小，
///   ② V128（f64x2）融合乘加計算內積（每迭代 2 個 lane），
/// 三層記憶體（L1/Tile/DRAM）流量因此下降。
/// 定理：
///   T-ntf-sch-1【等值】分塊＋V128 投影 = naive 投影（殘差 < 1e-12）。
///   T-ntf-sch-2【lane 覆蓋】n 維向量之 V128 覆蓋率 = 2·⌊n/2⌋/n ≤ 1，
///               尾段以純量補齊（故恆等值）。
///   T-ntf-sch-3【工作集】分塊後單次活動列數 = bs ≤ rows（Tile 上界）。
///
/// 對應 eDSL 語法：e_ntf_sched（ops/edsl5.mbt 語法十九）。

///|
/// T-ntf-sch-1 分塊＋V128 融合投影：與 naive 投影等值之張量儲存。
pub fn ntf_sched_block(
  k : @markov.Kernel,
  q : @markov.Kernel,
  bs : Int32,
) -> @markov.Kernel {
  @markov.ntf_block_project(k, q, bs)
}

///|
/// T-ntf-sch-1 等值殘差：max |block_project − naive_project|。
pub fn ntf_sched_residual(
  k : @markov.Kernel,
  q : @markov.Kernel,
  bs : Int32,
) -> Double {
  @markov.block_project_residual(k, q, bs)
}

///|
/// T-ntf-sch-2 V128 lane 覆蓋率 = 2·⌊n/2⌋/n（n = 0 時定義為 0）。
pub fn ntf_sched_lane_coverage(n : Int32) -> Double {
  if n < 1 {
    0.0
  } else {
    (2 * (n / 2)).to_double() / n.to_double()
  }
}

///|
/// T-ntf-sch-3 分塊工作集列數（Tile 上界）：min(bs, rows)。
pub fn ntf_sched_working_set(rows : Int32, bs : Int32) -> Int32 {
  let b = if bs < 1 { 1 } else { bs }
  if b < rows {
    b
  } else {
    rows
  }
}
