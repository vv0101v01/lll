///|
/// ---------------- 範疇5 · 底層語法整合（與操作元/線路圖/動力系統同封裝） ----------------
/// 五引擎歸一：計算圖重寫、記憶體零拷貝與視圖、稀疏與增量擴散、
/// 數值計算加速、硬體快取與存算一體；連同全部底層 eDSL（ll_*）。

///| ================= 計算圖重寫引擎 =================

///|
/// 圖重寫優化（root rewrite.mbt）。
pub fn eng_rewrite(e : @markov.Expr) -> @markov.Expr {
  @markov.optimize(e)
}

///|
/// 重寫後求值（root）。
pub fn eng_eval(e : @markov.Expr) -> @markov.Kernel {
  @markov.eval(e)
}

///|
/// 表達式規模（root）。
pub fn eng_expr_size(e : @markov.Expr) -> Int32 {
  @markov.expr_size(e)
}

///| ================= 記憶體零拷貝與視圖組件 =================

///|
/// 列視圖（root zerocopy）。
pub fn eng_zrow(k : @markov.Kernel, i : Int32) -> @markov.ZView {
  @markov.zrow(k, i)
}

///|
/// 跨距切片視圖（root）。
pub fn eng_zsub(
  v : @markov.ZView,
  off : Int32,
  len : Int32,
  stride : Int32,
) -> @markov.ZView {
  @markov.zsub(v, off, len, stride)
}

///|
/// 視圖讀（root）。
pub fn eng_zget(v : @markov.ZView, i : Int32) -> Double {
  @markov.zget(v, i)
}

///|
/// 視圖寫（root，原地寫回底層緩衝）。
pub fn eng_zset(v : @markov.ZView, i : Int32, x : Double) -> Unit {
  @markov.zset(v, i, x)
}

///|
/// Kernel 行視圖（root eDSL view）。
pub fn eng_view(k : @markov.Kernel, i : Int32) -> @markov.ZView {
  @markov.view(k, i)
}

///|
/// 函式層零拷貝視圖（sheaf perf4 ZView）。
pub fn eng_szview(
  base : Array[Double],
  off : Int32,
  len : Int32,
) -> @sheaf.ZView {
  @sheaf.zview(base, off, len)
}

///|
/// 函式層視圖切片（sheaf）。
pub fn eng_szview_sub(v : @sheaf.ZView, i : Int32, m : Int32) -> @sheaf.ZView {
  @sheaf.zview_sub(v, i, m)
}

///| ================= 稀疏與增量擴散引擎 =================

///|
/// 稠密 → BSR 分塊壓縮（sheaf perf4）。
pub fn eng_sparse_from_dense(
  full : Array[Double],
  n : Int32,
  bs : Int32,
) -> @sheaf.Bsr {
  @sheaf.bsr_from_dense(full, n, bs)
}

///|
/// BSR 矩陣向量乘（sheaf）。
pub fn eng_sparse_matvec(a : @sheaf.Bsr, x : Array[Double]) -> Array[Double] {
  @sheaf.bsr_matvec(a, x)
}

///|
/// 增量擴散：全量計算（sheaf dirty）。
pub fn eng_incr_full(
  dag : Array[Array[Int32]],
  weight : Array[Array[Double]],
  bias : Array[Double],
) -> Array[Double] {
  @sheaf.dirty_compute(dag, weight, bias)
}

///|
/// 增量擴散：局部髒更新（sheaf dirty）。
pub fn eng_incr_delta(
  dag : Array[Array[Int32]],
  weight : Array[Array[Double]],
  bias : Array[Double],
  value : Array[Double],
  changed : Int32,
) -> Array[Double] {
  @sheaf.dirty_recompute(dag, weight, bias, value, changed)
}

///|
/// 影響域閉包（sheaf）。
pub fn eng_influence(dag : Array[Array[Int32]], changed : Int32) -> Array[Bool] {
  @sheaf.influence_domain(dag, changed)
}

///| ================= 數值計算加速組件 =================

///|
/// 融合 axpy（fep perf）。
pub fn eng_axpy(a : Double, x : Array[Double], y : Array[Double]) -> Unit {
  @fep.axpy_into(a, x, y)
}

///|
/// 對數查表（fep perf：預計算網格 + 線性插值）。
pub fn eng_logtab(lo : Double, hi : Double, n : Int32) -> @fep.LogTab {
  @fep.mk_logtab(lo, hi, n)
}

///|
/// 對數查表求值（fep）。
pub fn eng_logtab_eval(t : @fep.LogTab, x : Double) -> Double {
  @fep.logtab_eval(t, x)
}

///|
/// 對稱半存儲 matvec（fep perf：packed 上三角）。
pub fn eng_sypack_matvec(
  packed : Array[Double],
  n : Int32,
  x : Array[Double],
) -> Array[Double] {
  @fep.sypack_matvec(packed, n, x)
}

///|
/// 朴素矩陣乘（本包 perf5）。
pub fn eng_matmul(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
) -> Array[Double] {
  matmul_naive(a, b, n)
}

///|
/// Tile 分塊矩陣乘（本包 perf5）。
pub fn eng_matmul_tiled(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
  bs : Int32,
) -> Array[Double] {
  matmul_tiled(a, b, n, bs)
}

///| ================= 硬體快取與存算一體組件 =================

///|
/// Cache line 統計（optics perf）。
pub fn eng_cl_stats(
  arr : Array[Double],
  lines : Int32,
  window : Int32,
) -> (Double, Double) {
  @optics.cl_stats(arr, lines, window)
}

///|
/// DMA 分段搬運入暫存（optics perf）。
pub fn eng_dma_stage(
  src : Array[Double],
  off : Int32,
  len : Int32,
  staging : Array[Double],
  stage_len : Int32,
) -> Array[Double] {
  @optics.dma_stage(src, off, len, staging, stage_len)
}

///|
/// 雙緩衝建立（optics perf）。
pub fn eng_mk_dbl_buf(n : Int32) -> @optics.DblBuf {
  @optics.mk_dbl_buf(n)
}

///|
/// 雙緩衝寫作用面（optics perf）。
pub fn eng_write_active(b : @optics.DblBuf, i : Int32, v : Double) -> Unit {
  @optics.write_active(b, i, v)
}

///|
/// 雙緩衝交換（optics perf）。
pub fn eng_swap_buf(b : @optics.DblBuf) -> Unit {
  @optics.swap_buf(b)
}

///|
/// SRAM 熱點駐留省存取（本包 perf5）。
pub fn eng_sram_saved(
  seq : Array[Int32],
  n_addrs : Int32,
  cap : Int32,
) -> Int32 {
  sram_saved_accesses(seq, n_addrs, cap)
}

///|
/// SRAM 駐留方案（本包 perf5）。
pub fn eng_pin_hot(
  seq : Array[Int32],
  n_addrs : Int32,
  cap : Int32,
) -> Array[Bool] {
  pin_hot(seq, n_addrs, cap)
}

///|
/// PIM bank 部分和（本包 perf5：存算一體）。
pub fn eng_pim_sums(x : Array[Double], banks : Int32) -> Array[Double] {
  pim_partial_sums(x, banks)
}

///|
/// 融合寫流量量測（本包 perf5）。
pub fn eng_fuse_traffic(
  f : (Double) -> Double,
  g : (Double) -> Double,
  x : Array[Double],
) -> Array[Int32] {
  fuse_write_traffic(f, g, x)
}

///| ================= 底層 eDSL 歸一（ll_*：五包底層語法同此封裝） =====

///|
/// root 底層：計算圖重寫語法。
pub fn ll_rewrite(e : @markov.Expr) -> @markov.Expr {
  @markov.rewrite(e)
}

///|
/// root 底層：零拷貝視圖語法。
pub fn ll_view(k : @markov.Kernel, i : Int32) -> @markov.ZView {
  @markov.view(k, i)
}

///|
/// optics 底層：Cache Line 統計。
pub fn ll_cl(
  arr : Array[Double],
  lines : Int32,
  window : Int32,
) -> (Double, Double) {
  @optics.e_cl(arr, lines, window)
}

///|
/// optics 底層：DMA 分段搬運。
pub fn ll_dma(
  src : Array[Double],
  off : Int32,
  len : Int32,
  staging : Array[Double],
  stage_len : Int32,
) -> Array[Double] {
  @optics.e_dma(src, off, len, staging, stage_len)
}

///|
/// optics 底層：雙緩衝。
pub fn ll_db(n : Int32) -> @optics.DblBuf {
  @optics.e_db(n)
}

///|
/// fep 底層：暫存器駐留 axpy。
pub fn ll_scratch(a : Double, x : Array[Double], y : Array[Double]) -> Unit {
  @fep.e_scratch(a, x, y)
}

///|
/// fep 底層：對數查表。
pub fn ll_logtab(t : @fep.LogTab, x : Double) -> Double {
  @fep.e_logtab(t, x)
}

///|
/// fep 底層：對稱半存儲。
pub fn ll_sypack(
  packed : Array[Double],
  n : Int32,
  x : Array[Double],
) -> Array[Double] {
  @fep.e_sypack(packed, n, x)
}

///|
/// sheaf 底層：BSR 稀疏。
pub fn ll_bsr(
  full : Array[Double],
  n : Int32,
  bs : Int32,
  x : Array[Double],
) -> Double {
  @sheaf.e_bsr(full, n, bs, x)
}

///|
/// sheaf 底層：髒標記增量擴散。
pub fn ll_dirty(
  dag : Array[Array[Int32]],
  weight : Array[Array[Double]],
  bias : Array[Double],
  value : Array[Double],
  changed : Int32,
  new_val : Double,
) -> Double {
  @sheaf.e_dirty(dag, weight, bias, value, changed, new_val)
}

///|
/// sheaf 底層：zero-copy 視圖。
pub fn ll_zview(v : @sheaf.ZView, i : Int32, m : Int32) -> Double {
  @sheaf.e_zview(v, i, m)
}

///|
/// ops 底層：SRAM 暫存器駐留。
pub fn ll_sram(seq : Array[Int32], n_addrs : Int32, cap : Int32) -> Int32 {
  e_sram(seq, n_addrs, cap)
}

///|
/// ops 底層：算子融合。
pub fn ll_fuse(
  f : (Double) -> Double,
  g : (Double) -> Double,
  x : Array[Double],
) -> Double {
  e_fuse(f, g, x)
}

///|
/// ops 底層：Tile 分塊。
pub fn ll_tile(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
  bs : Int32,
) -> Double {
  e_tile(a, b, n, bs)
}

///|
/// ops 底層：PIM 存算一體。
pub fn ll_pim(x : Array[Double], banks : Int32) -> Double {
  e_pim(x, banks)
}

///|
/// 底層 eDSL 總數（root 4 + optics 3 + fep 3 + sheaf 3 + ops 5 = 18；
/// 第四輪新增 root e_ntf_pack（融合打包）與 ops e_ntf_sched（V128 排程）；
/// 第七輪新增 root e_ntf_tcore（雙緩衝不物化 FMA））。
pub fn ll_export() -> Int32 {
  18
}
