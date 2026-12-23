// 範疇5 · 融合投影之排程與硬體加速（T-ntf-sch-1..3）

///|
test "T-ntf-sch-1 分塊＋V128 融合投影 = naive 投影" {
  let k = @markov.random_kernel(5, 6, 931)
  let (_, q) = @optics.ntf_project_store(k, 3)
  for bs in [1, 2, 3, 7] {
    assert_true(
      @edsl_low.ntf_sched_residual(k, q, bs) < 1.0e-12,
      msg="分塊大小 \{bs} 之等值殘差須為 0",
    )
  }
  // 分塊投影張量本身與 naive 一致（逐元素）
  let naive = @markov.matmul(@markov.matmul(k, @markov.transpose(q)), q)
  assert_true(
    @markov.max_diff(@edsl_low.ntf_block_project(k, q, 2), naive) < 1.0e-12,
    msg="張量逐元素等值",
  )
  // 投影子語意：分塊版仍冪等於投影（二次投影不變）
  let store = @edsl_low.ntf_block_project(k, q, 2)
  assert_true(
    @markov.max_diff(@edsl_low.ntf_block_project(store, q, 2), store) < 1.0e-12,
    msg="分塊投影冪等",
  )
}

///|
test "T-ntf-sch-2 V128 lane 覆蓋率與純量尾段" {
  assert_eq(@edsl_low.ntf_sched_lane_coverage(0), 0.0)
  assert_eq(@edsl_low.ntf_sched_lane_coverage(1), 0.0) // 奇數長度全走尾段
  assert_eq(@edsl_low.ntf_sched_lane_coverage(6), 1.0)
  assert_eq(@edsl_low.ntf_sched_lane_coverage(7), 6.0 / 7.0)
  // 等值：奇偶長度之 V128 內積皆等於純量
  let x = [1.0, 2.0, 3.0, 4.0, 5.0]
  let y = [-1.0, 0.5, 2.0, 0.25, 3.0]
  assert_true(
    @edsl_low.v128_dot_residual(x, y) < 1.0e-12,
    msg="奇數長度等值",
  )
  let x2 = [1.0, 2.0, 3.0, 4.0]
  let y2 = [-1.0, 0.5, 2.0, 0.25]
  assert_true(
    @edsl_low.v128_dot_residual(x2, y2) < 1.0e-12,
    msg="偶數長度等值",
  )
}

///|
test "T-ntf-sch-3 工作集（Tile）上界" {
  assert_eq(@edsl_low.ntf_sched_working_set(5, 2), 2)
  assert_eq(@edsl_low.ntf_sched_working_set(5, 9), 5)
  assert_eq(@edsl_low.ntf_sched_working_set(5, 0), 1) // 非法分塊退化為 1
  // eDSL 語法：回報 (等值殘差, lane 覆蓋率)
  let k = @markov.random_kernel(4, 6, 932)
  let (_, q) = @optics.ntf_project_store(k, 2)
  let (res, cov) = @edsl_low.NtfSched(k, onto=q, tile=2).run()
  assert_true(res < 1.0e-12, msg="eDSL 等值殘差為 0")
  assert_eq(cov, 1.0)
}
