// 共用測試輔助（黑箱測試包內共享）

///|
fn check_close(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() <= eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

///|
fn check_kernel(
  a : @markov.Kernel,
  b : @markov.Kernel,
  eps : Double,
) -> Unit raise {
  assert_true(
    @markov.max_diff(a, b) <= eps,
    msg="kernel mismatch, maxdiff = \{@markov.max_diff(a, b)}",
  )
}

// ---------- 公理層：(A1)–(A5) 可執行定律 ----------

///|
test "A1 範疇公理：單位與結合" {
  let f = @markov.random_kernel(2, 3, 11)
  let g = @markov.random_kernel(3, 4, 12)
  let h = @markov.random_kernel(4, 2, 13)
  check_close(@markov.law_id_left(f), 0.0, 1.0e-9)
  check_close(@markov.law_id_right(f), 0.0, 1.0e-9)
  check_close(@markov.law_assoc(f, g, h), 0.0, 1.0e-9)
}

///|
test "A2 單範疇公理：交換、重括號、張量函子性與單位" {
  check_close(@markov.law_swap_involute(3, 2), 0.0, 1.0e-9)
  check_close(@markov.law_reassoc(2, 3, 4), 0.0, 1.0e-9)
  let f1 = @markov.random_kernel(2, 3, 21)
  let g1 = @markov.random_kernel(3, 2, 22)
  let f2 = @markov.random_kernel(3, 2, 23)
  let g2 = @markov.random_kernel(2, 3, 24)
  check_close(@markov.law_tensor_functorial(f1, g1, f2, g2), 0.0, 1.0e-9)
  check_close(@markov.law_tensor_unit(f1), 0.0, 1.0e-9)
}

///|
test "A3 餘代數公理：Δ 結合/餘交換/餘單位" {
  check_close(@markov.law_copy_coassoc(3), 0.0, 1.0e-9)
  check_close(@markov.law_copy_counit(4), 0.0, 1.0e-9)
  check_close(@markov.law_copy_swap(3), 0.0, 1.0e-9)
}

///|
test "A4 單位終結：X→1 唯一" {
  let f = @markov.random_kernel(5, 1, 31)
  check_close(@markov.law_discard_unique(f), 0.0, 1.0e-9)
}

///|
test "A5 謹慎宣告：copy 自然性不成立於隨機態射、成立於確定態射" {
  let stoch = @markov.random_kernel(2, 3, 41)
  assert_true(
    @markov.law_copy_naturality(stoch) > 1.0e-9,
    msg="隨機態射必破壞 copy 自然性（否則塌縮為確定性範疇）",
  )
  let det = @markov.mk_det(2, [0, 1, 1, 0])
  check_close(@markov.law_copy_naturality(det), 0.0, 1.0e-9)
}

///|
test "建構不變量：random_kernel/mk_dist 皆列隨機" {
  assert_true(
    @markov.is_stochastic(@markov.random_kernel(4, 5, 51)),
    msg="random_kernel",
  )
  assert_true(@markov.is_stochastic(@markov.uniform(6)), msg="uniform")
  assert_true(@markov.is_stochastic(@markov.dirac(3, 2)), msg="dirac")
  check_kernel(
    @markov.pushforward(@markov.dirac(3, 1), @markov.random_kernel(3, 2, 52)),
    @markov.mk_kernel(1, 2, fn(_, j) {
      @markov.at(@markov.random_kernel(3, 2, 52), 1, j)
    }),
    1.0e-12,
  )
}
