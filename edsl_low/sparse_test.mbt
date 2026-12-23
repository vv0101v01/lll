// 底層三語法（BSR / 髒標記 / zero-copy）與 eDSL 冒煙

///|
fn sparse4() -> Array[Double] {
  // 4×4、bs=2：僅塊 (0,0) 與 (1,1) 非零（塊對角）
  let full = Array::make(16, 0.0)
  // 塊 (0,0)
  full[0] = 1.0
  full[1] = 2.0
  full[4] = 3.0
  full[5] = 4.0
  // 塊 (1,1)
  full[10] = 5.0
  full[11] = 6.0
  full[14] = 7.0
  full[15] = 8.0
  full
}

///|
test "T4-pf-1 BSR matvec = 稠密；存儲省空間" {
  let full = sparse4()
  let x = [1.0, -2.0, 0.5, 3.0]
  check_close(@edsl_low.bsr_residual(full, 4, 2, x), 0.0, 1.0e-12)
  assert_true(@edsl_low.bsr_saves_storage(full, 4, 2), msg="存儲 < 稠密")
}

///|
fn dag3() -> (Array[Array[Int32]], Array[Array[Double]], Array[Double]) {
  // 0→1→2 鏈（節點編號即拓撲序）
  let dag = [[], [0], [1]]
  let w = [[0.0], [2.0], [3.0]]
  let bias = [1.0, 0.5, -1.0]
  (dag, w, bias)
}

///|
test "T4-pf-2 髒擴散：增量 = 全量；髒集合 = 影響域閉包" {
  let (dag, w, bias) = dag3()
  let value = [1.0, 2.5, 6.5] // 一致初值：v1=0.5+2·1=2.5、v2=−1+3·2.5=6.5
  check_close(
    @edsl_low.dirty_equivalence_residual(dag, w, bias, value, 0, 4.0),
    0.0,
    1.0e-12,
  )
  check_close(@edsl_low.dirty_closure_residual(dag, 0), 0.0, 1.0e-12)
}

///|
test "T4-pf-3 zero-copy 視圖：切片、複合、別名" {
  let base = [10.0, 20.0, 30.0, 40.0, 50.0]
  let v = @edsl_low.ZView(base, off=1, len=3) // [20,30,40]
  assert_eq([ for i in 0..<3 => @edsl_low.zget(v, i) ], [20.0, 30.0, 40.0])
  check_close(@edsl_low.zview_compose_residual(v, 1, 2), 0.0, 1.0e-12)
  assert_true(
    @edsl_low.zview_alias_witness(v, 0, 99.0),
    msg="底層變更即時可見",
  )
  check_close(@edsl_low.zget(v, 0), 99.0, 1.0e-12)
}

///|
test "T4-pf-2a 中間節點當外生輸入：增量 = 全量" {
  let (dag, w, bias) = dag3()
  let value = [1.0, 2.5, 6.5]
  // changed=1（有前驅 0）：全量須把 1 視為外生輸入（前驅不再注入），
  // 否則全量會算成 6 而增量為 4，殘差非零。
  check_close(
    @edsl_low.dirty_equivalence_residual(dag, w, bias, value, 1, 4.0),
    0.0,
    1.0e-12,
  )
  // 結果應為 [1, 4, 11]（dirty_recompute 的 value 須已帶入新值）
  let v1 = [1.0, 4.0, 6.5]
  let out = @edsl_low.dirty_recompute(dag, w, bias, v1, 1)
  check_close(out[0], 1.0, 1.0e-12)
  check_close(out[1], 4.0, 1.0e-12)
  check_close(out[2], 11.0, 1.0e-12)
}
