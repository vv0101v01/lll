///|
test "回歸：後驗集中在少數箱時，分箱稽核不得中止" {
  // 只落在 8 箱中的第 0、7 箱
  let post = [0.01, 0.02, 0.99, 0.98]
  assert_eq(wbin_partition(post, 8).class_of, [0, 0, 1, 1])
  let k = @markov.Kernel::flat(rows=4, cols=4, [
    0.4, 0.4, 0.1, 0.1, 0.4, 0.4, 0.1, 0.1, 0.1, 0.1, 0.4, 0.4, 0.1, 0.1, 0.4, 0.4,
  ])
  let (r2, r4, r8, bounded) = coarsen_audit(k, post)
  // 三種箱數誘導同一分割，且此核對它可精確聚併
  for r in [r2, r4, r8] {
    assert_true(r < 1.0e-12, msg="defect \{r}")
  }
  assert_true(bounded, msg="L¹ 損失不超過缺陷")
}
