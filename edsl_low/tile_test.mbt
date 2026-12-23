// 底層四語法（SRAM/融合/Tile/PIM）與 eDSL 冒煙

///|
test "T5-sram-1 熱點駐留省 DRAM 存取（>0、全駐留、空序列邊界）" {
  let seq : Array[Int32] = [0, 1, 0, 2, 0, 1, 0, 3, 0, 1]
  let saved = @edsl_low.sram_saved_accesses(seq, 4, 2)
  assert_true(saved > 0, msg="重複熱點嚴格省")
  // 極端：cap = 全部 → DRAM = 0 → saved = |seq|
  assert_true(
    @edsl_low.sram_saved_accesses(seq, 4, 4) ==
    @edsl_low.dram_accesses_naive(seq),
    msg="全駐留零 DRAM",
  )
  // 邊界：空序列無存取可省
  let empty : Array[Int32] = []
  assert_true(
    @edsl_low.sram_saved_accesses(empty, 4, 2) == 0,
    msg="空序列省 0",
  )
}

///|
test "T5-fuse-1 融合等值 + 寫流量（以實際物化長度計）" {
  let f = fn(x : Double) -> Double { x * x }
  let g = fn(x : Double) -> Double { 2.0 * x + 1.0 }
  let x = [1.0, -2.0, 0.5, 3.0]
  check_close(@edsl_low.fuse_residual(f, g, x), 0.0, 1.0e-12)
  let traffic = @edsl_low.fuse_write_traffic(f, g, x)
  // 未融合 = 中間 + 輸出 = 2|x|；融合 = 輸出 = |x|；省 = |x|
  assert_true(traffic[0] == 2 * x.length(), msg="未融合寫 2n")
  assert_true(traffic[1] == x.length(), msg="融合寫 n")
  assert_true(traffic[0] - traffic[1] == x.length(), msg="省 n 筆中間寫")
}

///|
test "T5-tile-1 分塊矩陣乘 = 朴素乘" {
  let n = 4
  let a = Array::makei(n * n, fn(t) { ((t * 3 + 1) % 7).to_double() / 7.0 })
  let b = Array::makei(n * n, fn(t) { ((t * 5 + 2) % 6).to_double() / 6.0 })
  check_close(@edsl_low.tile_residual(a, b, n, 2), 0.0, 1.0e-12)
  check_close(@edsl_low.tile_residual(a, b, n, 4), 0.0, 1.0e-12)
}

///|
test "T5-pim-1 PIM 部分和 = 全和；搬運 k < n；banks ≥ n 邊界" {
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  check_close(@edsl_low.pim_sum_residual(x, 3), 0.0, 1.0e-12)
  check_close(@edsl_low.pim_sum_residual(x, 8), 0.0, 1.0e-12)
  // banks > |x|：多出 bank 為空部分和，總和不變
  let y = [1.0, 2.0, 3.0, 4.0]
  check_close(@edsl_low.pim_sum_residual(y, 6), 0.0, 1.0e-12)
  assert_true(
    @edsl_low.pim_moves(8, 3) < @edsl_low.naive_moves(8),
    msg="搬運量 k < n",
  )
  assert_true(@edsl_low.pim_moves(8, 3) == 3, msg="PIM 搬運 = bank 數")
  assert_true(@edsl_low.pim_moves(4, 8) == 4, msg="banks>n 搬運夾到 n")
}
