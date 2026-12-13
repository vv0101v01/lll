// 底層四語法（SRAM/融合/Tile/PIM）與 eDSL 冒煙

///|
test "T5-sram-1 熱點駐留省 DRAM 存取（>0 且方案 ≤ 朴素）" {
  let seq : Array[Int32] = [0, 1, 0, 2, 0, 1, 0, 3, 0, 1]
  let saved = @ops.sram_saved_accesses(seq, 4, 2)
  assert_true(saved > 0, msg="重複熱點嚴格省")
  assert_true(
    saved <= @ops.dram_accesses_naive(seq),
    msg="方案不劣於朴素",
  )
  // 極端：cap = 全部 → DRAM = 0 → saved = |seq|
  assert_true(
    @ops.sram_saved_accesses(seq, 4, 4) == @ops.dram_accesses_naive(seq),
    msg="全駐留零 DRAM",
  )
}

///|
test "T5-fuse-1 融合等值 + 寫流量省 n" {
  let f = fn(x : Double) -> Double { x * x }
  let g = fn(x : Double) -> Double { 2.0 * x + 1.0 }
  let x = [1.0, -2.0, 0.5, 3.0]
  close5(@ops.fuse_residual(f, g, x), 0.0, 1.0e-12)
  close5(@ops.fuse_writes_saved(8).to_double(), 8.0, 1.0e-12)
}

///|
test "T5-tile-1 分塊矩陣乘 = 朴素乘" {
  let n = 4
  let a = Array::makei(n * n, fn(t) { ((t * 3 + 1) % 7).to_double() / 7.0 })
  let b = Array::makei(n * n, fn(t) { ((t * 5 + 2) % 6).to_double() / 6.0 })
  close5(@ops.tile_residual(a, b, n, 2), 0.0, 1.0e-12)
  close5(@ops.tile_residual(a, b, n, 4), 0.0, 1.0e-12)
}

///|
test "T5-pim-1 PIM 部分和 = 全和；搬運 k < n" {
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  close5(@ops.pim_sum_residual(x, 3), 0.0, 1.0e-12)
  assert_true(@ops.pim_moves(8, 3) < @ops.naive_moves(8), msg="搬運量 k < n")
  assert_true(@ops.pim_moves(8, 3) == 3, msg="PIM 搬運 = bank 數")
}

///|
test "T5-DSL1 eDSL 16 種全可調用" {
  // 高階 12
  let f = @ops.mk_op(2, 3, [1.0, 0.5, 0.0, 2.0, 1.0, 0.0])
  let g = @ops.mk_op(2, 2, [0.0, 1.0, 1.0, 0.0])
  let fp = @ops.mk_op(3, 2, [1.0, 0.0, 0.0, 1.0, 2.0, 0.0])
  let gp = @ops.mk_op(2, 4, [1.0, 0.0, 0.0, 1.0, 0.5, 0.0, 0.0, 2.0])
  let _e1 = @ops.e_typed(f, g, fp, gp)
  let _e2 = @ops.e_circuit([f], [fp, gp])
  let p = @ops.markov_op([0.7, 0.2, 0.1, 0.1, 0.8, 0.1, 0.2, 0.2, 0.6], 3)
  let _e3 = @ops.e_opalg([p])
  let _e4 = @ops.e_trace(3)
  assert_true(
    @ops.e_poly(@ops.mk_poly([2, 1]), @ops.mk_poly([1, 1])),
    msg="e_poly",
  )
  let _e5 = @ops.e_dynorg([0, 1, 2], 4, [0, 1, 2, 3], 5, [1.0, 2.0, 3.0])
  let o1 = @ops.mk_opensys(1, 1, 1, [0.5], [1.0], [1.0], [0.0])
  let o2 = @ops.mk_opensys(1, 1, 1, [0.3], [1.0], [1.0], [0.5])
  let o3 = @ops.mk_opensys(1, 1, 1, [0.2], [1.0], [1.0], [0.0])
  let _e6 = @ops.e_odsys(o1, o2, o3)
  let _e7 = @ops.e_flow([0.0, -1.0, 1.0, 0.0], 2, 0.3, 0.5)
  let _e8 = @ops.e_dyncat(
    [2.0, 1.0, 0.0, 2.0],
    [3.0, 1.0, 0.0, 3.0],
    [3.0, 0.0, 0.0, 5.0],
    [6.0, 0.0, 0.0, 7.0],
    2,
    2,
  )
  let _e9 = @ops.e_bisim([1, 0, 3, 2], [0, 0, 1, 1], 4)
  let _e10 = @ops.e_sds(@ops.ergodic_kernel2(0.3), 2, 3)
  let _e11 = @ops.e_behav(2, [[1.0, 0.0], [0.0, 1.0]])
  // 底層 4
  let _e12 = @ops.e_sram([0, 1, 0, 1], 2, 1)
  let _e13 = @ops.e_fuse(
    fn(x : Double) -> Double { x + 1.0 },
    fn(x : Double) -> Double { x * 2.0 },
    [1.0, 2.0],
  )
  let a4 = Array::makei(16, fn(t) { (t % 4).to_double() })
  let b4 = Array::makei(16, fn(t) { ((t + 1) % 4).to_double() })
  let _e14 = @ops.e_tile(a4, b4, 4, 2)
  let _e15 = @ops.e_pim([1.0, 2.0, 3.0, 4.0], 2)
  assert_true(@ops.edsl5_export() == 16, msg="eDSL 總數 = 16")
}
