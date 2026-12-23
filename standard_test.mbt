// 標準馬可夫範疇實例定理（T-std-1..3）

///|
test "T-std-1 公理總檢：(A1)-(A4) 全 PASS、(A5) 非自然性為正" {
  let report = @markov.axiom_report()
  assert_true(report.length() == 13, msg="報告應有 13 條")
  for line in report {
    assert_true(line.contains("PASS"), msg="report: \{line}")
    assert_true(!line.contains("FAIL"), msg="report: \{line}")
  }
}

///|
test "T-std-2/3 線路圖：合成核對、恆等層不變、確定封閉" {
  let sizes = [2, 2]
  let b1 = [
    @markov.Kernel::det([1, 0], cod=2),
    @markov.Kernel::det([0, 1], cod=2),
  ]
  let perm1 = [1, 0] // 交換兩線
  let b2 = [
    @markov.Kernel::det([0, 1], cod=2),
    @markov.Kernel::det([1, 0], cod=2),
  ]
  let perm2 = [0, 1]
  let w = @markov.Wiring(sizes~, layers=[b1, b2], perms=[perm1, perm2])
  let ev = @markov.eval_wiring(w)
  assert_true(@markov.is_deterministic(ev), msg="確定盒 + 置換 ⇒ 確定")
  let g1 = @markov.layer_kernel(sizes, b1, perm1)
  let g2 = @markov.layer_kernel(sizes, b2, perm2)
  check_kernel(ev, @markov.compose(g2, g1), 1.0e-12)
  // 恆等層插入不變（結合律推論）
  let idbox = [@markov.idn(2), @markov.idn(2)]
  let w2 = @markov.Wiring(sizes~, layers=[b1, idbox, b2], perms=[
    perm1,
    [0, 1],
    perm2,
  ])
  check_kernel(@markov.eval_wiring(w2), ev, 1.0e-12)
  // 隨機盒版：求值 = 層核合成
  let rb = [@markov.random_kernel(2, 2, 191), @markov.random_kernel(2, 2, 192)]
  let rw = @markov.Wiring(sizes~, layers=[rb], perms=[[0, 1]])
  check_kernel(
    @markov.eval_wiring(rw),
    @markov.layer_kernel(sizes, rb, [0, 1]),
    1.0e-12,
  )
}
