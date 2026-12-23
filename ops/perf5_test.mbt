// 底層四語法（SRAM/融合/Tile/PIM）與 eDSL 冒煙

///|
test "T5-sram-1 熱點駐留省 DRAM 存取（>0、全駐留、空序列邊界）" {
  let seq : Array[Int32] = [0, 1, 0, 2, 0, 1, 0, 3, 0, 1]
  let saved = @ops.sram_saved_accesses(seq, 4, 2)
  assert_true(saved > 0, msg="重複熱點嚴格省")
  // 極端：cap = 全部 → DRAM = 0 → saved = |seq|
  assert_true(
    @ops.sram_saved_accesses(seq, 4, 4) == @ops.dram_accesses_naive(seq),
    msg="全駐留零 DRAM",
  )
  // 邊界：空序列無存取可省
  let empty : Array[Int32] = []
  assert_true(@ops.sram_saved_accesses(empty, 4, 2) == 0, msg="空序列省 0")
}

///|
test "T5-fuse-1 融合等值 + 寫流量（以實際物化長度計）" {
  let f = fn(x : Double) -> Double { x * x }
  let g = fn(x : Double) -> Double { 2.0 * x + 1.0 }
  let x = [1.0, -2.0, 0.5, 3.0]
  close5(@ops.fuse_residual(f, g, x), 0.0, 1.0e-12)
  let traffic = @ops.fuse_write_traffic(f, g, x)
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
  close5(@ops.tile_residual(a, b, n, 2), 0.0, 1.0e-12)
  close5(@ops.tile_residual(a, b, n, 4), 0.0, 1.0e-12)
}

///|
test "T5-pim-1 PIM 部分和 = 全和；搬運 k < n；banks ≥ n 邊界" {
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  close5(@ops.pim_sum_residual(x, 3), 0.0, 1.0e-12)
  close5(@ops.pim_sum_residual(x, 8), 0.0, 1.0e-12)
  // banks > |x|：多出 bank 為空部分和，總和不變
  let y = [1.0, 2.0, 3.0, 4.0]
  close5(@ops.pim_sum_residual(y, 6), 0.0, 1.0e-12)
  assert_true(@ops.pim_moves(8, 3) < @ops.naive_moves(8), msg="搬運量 k < n")
  assert_true(@ops.pim_moves(8, 3) == 3, msg="PIM 搬運 = bank 數")
  assert_true(@ops.pim_moves(4, 8) == 4, msg="banks>n 搬運夾到 n")
}

///|
test "T5-DSL1 eDSL 19 種全可調用（含 e_ntf_sched）" {
  // 高階 12
  let f = @ops.TypedOp(inn=2, out=3, [1.0, 0.5, 0.0, 2.0, 1.0, 0.0])
  let g = @ops.TypedOp(inn=2, out=2, [0.0, 1.0, 1.0, 0.0])
  let fp = @ops.TypedOp(inn=3, out=2, [1.0, 0.0, 0.0, 1.0, 2.0, 0.0])
  let gp = @ops.TypedOp(inn=2, out=4, [1.0, 0.0, 0.0, 1.0, 0.5, 0.0, 0.0, 2.0])
  close5(@ops.e_typed(f, g, fp, gp), 0.0, 1.0e-12)
  close5(@ops.e_circuit([f], [fp, gp]), 0.0, 1.0e-12)
  let p = @ops.markov_op([0.7, 0.2, 0.1, 0.1, 0.8, 0.1, 0.2, 0.2, 0.6], 3)
  close5(@ops.e_opalg([p]), 0.0, 1.0e-12)
  close5(@ops.e_trace(3), 0.0, 1.0e-12)
  assert_true(
    @ops.e_poly(@ops.Poly([2, 1]), @ops.Poly([1, 1])),
    msg="e_poly",
  )
  close5(
    @ops.e_dynorg([0, 1, 2], 4, [0, 1, 2, 3], 5, [1.0, 2.0, 3.0]),
    0.0,
    1.0e-12,
  )
  let o1 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.5], b=[1.0], c=[1.0], d=[0.0])
  let o2 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.3], b=[1.0], c=[1.0], d=[0.5])
  let o3 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.2], b=[1.0], c=[1.0], d=[0.0])
  close5(@ops.e_odsys(o1, o2, o3), 0.0, 1.0e-12)
  close5(@ops.e_flow([0.0, -1.0, 1.0, 0.0], 2, 0.3, 0.5), 0.0, 1.0e-12)
  close5(
    @ops.e_dyncat(
      [2.0, 1.0, 0.0, 2.0],
      [3.0, 1.0, 0.0, 3.0],
      [3.0, 0.0, 0.0, 5.0],
      [6.0, 0.0, 0.0, 7.0],
      2,
      2,
    ),
    0.0,
    1.0e-12,
  )
  close5(@ops.e_bisim([1, 0, 3, 2], [0, 0, 1, 1], 4), 0.0, 1.0e-12)
  close5(@ops.e_sds(@ops.ergodic_kernel2(0.3), 2, 3), 0.0, 1.0e-12)
  close5(@ops.e_behav(2, [[1.0, 0.0], [0.0, 1.0]]), 0.0, 1.0e-12)
  // 底層 4
  assert_true(@ops.e_sram([0, 1, 0, 1], 2, 1) > 0, msg="e_sram saves > 0")
  close5(
    @ops.e_fuse(
      fn(x : Double) -> Double { x + 1.0 },
      fn(x : Double) -> Double { x * 2.0 },
      [1.0, 2.0],
    ),
    0.0,
    1.0e-12,
  )
  let a4 = Array::makei(16, fn(t) { (t % 4).to_double() })
  let b4 = Array::makei(16, fn(t) { ((t + 1) % 4).to_double() })
  close5(@ops.e_tile(a4, b4, 4, 2), 0.0, 1.0e-12)
  close5(@ops.e_pim([1.0, 2.0, 3.0, 4.0], 2), 0.0, 1.0e-12)
  // 高階 2 新：有界損失商圖壓縮 + 列生成
  let (lk, lp_part) = lumpable_chain()
  let cr = @ops.e_coarsen(lk, lp_part)
  assert_true(cr < 1.0e-12, msg="e_coarsen 可集中鏈缺陷 0")
  let lp = @ops.Lp(a=[1.0, 1.0, 0.0, 0.0, 1.0, 1.0], b=[1.0, 1.0], c=[
    2.0, 1.0, 3.0,
  ])
  let (obj, opt, gap) = @ops.e_colgen(lp, [0, 1], 30)
  assert_true(opt && (obj - 1.0).abs() < 1.0e-9 && gap < 1.0e-9, msg="e_colgen")
  // 底層 1 新：e_ntf_sched（語法十九）
  let nk = @markov.random_kernel(4, 4, 19)
  let (_, nq) = @markov.orth_factor(nk)
  let (sched_err, cov) = @ops.e_ntf_sched(nk, nq, 2)
  assert_true(sched_err < 1.0e-12 && cov > 0.99, msg="e_ntf_sched")
  assert_true(@ops.edsl5_export() == 19, msg="eDSL 總數 = 19")
}
