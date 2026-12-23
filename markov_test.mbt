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
  let det = @markov.Kernel::det([0, 1, 1, 0], cod=2)
  check_close(@markov.law_copy_naturality(det), 0.0, 1.0e-9)
}

///|
test "建構不變量：random_kernel/Kernel::dist 皆列隨機" {
  assert_true(
    @markov.is_stochastic(@markov.random_kernel(4, 5, 51)),
    msg="random_kernel",
  )
  assert_true(@markov.is_stochastic(@markov.uniform(6)), msg="uniform")
  assert_true(@markov.is_stochastic(@markov.dirac(3, 2)), msg="dirac")
  check_kernel(
    @markov.pushforward(@markov.dirac(3, 1), @markov.random_kernel(3, 2, 52)),
    @markov.Kernel(rows=1, cols=2, fn(_, j) {
      @markov.at(@markov.random_kernel(3, 2, 52), 1, j)
    }),
    1.0e-12,
  )
}

///|
test "回歸：殘差度量遇 NaN 須傳播（不得回報 0）" {
  let a = @markov.Kernel::flat(rows=1, cols=2, [0.0 / 0.0, 0.5])
  let b = @markov.Kernel::flat(rows=1, cols=2, [0.5, 0.5])
  let mu = @markov.Kernel::flat(rows=1, cols=1, [1.0])
  assert_true(@markov.max_diff(a, b).is_nan(), msg="max_diff")
  assert_true(@markov.max_diff(b, a).is_nan(), msg="max_diff 對稱")
  assert_true(@markov.ae_gap(a, b, mu).is_nan(), msg="ae_gap")
  assert_true(@markov.zc_max_abs(a).is_nan(), msg="zc_max_abs")
  let cell = [0.0]
  assert_true(
    @markov.zc_max_diff_into(cell, a, b).is_nan(),
    msg="zc_max_diff_into",
  )
}

///|
test "回歸：任意種子之 random_kernel 皆為列隨機" {
  for seed in -200..<0 {
    assert_true(@markov.is_stochastic(@markov.random_kernel(3, 4, seed)))
  }
  assert_true(@markov.is_stochastic(@markov.random_kernel(3, 4, 2000000000)))
}

///|
test "回歸：資訊量遇 NaN 須傳播（不得當作 0 質量略過）" {
  let nan = 0.0 / 0.0
  let p = @markov.Kernel::flat(rows=1, cols=2, [nan, 0.5])
  let q = @markov.Kernel::flat(rows=1, cols=2, [0.5, 0.5])
  assert_true(@markov.kl(p, q).is_nan(), msg="kl p")
  assert_true(@markov.kl(q, p).is_nan(), msg="kl q")
  assert_true(@markov.entropy(p).is_nan(), msg="entropy")
  let j = @markov.Kernel::flat(rows=1, cols=4, [nan, 0.25, 0.25, 0.25])
  assert_true(@markov.cond_mi(j, 1, 2, 0).is_nan(), msg="cond_mi")
  let k = @markov.Kernel::flat(rows=2, cols=2, [nan, 0.5, 0.5, 0.5])
  assert_true(@markov.entropy_rate(k, q).is_nan(), msg="entropy_rate")
}

///|
test "回歸：多項殘差取最大與列比對遇 NaN 須傳播" {
  let nan = 0.0 / 0.0
  let f = @markov.idn(2)
  let g = @markov.Kernel::flat(rows=2, cols=2, [nan, 0.5, 0.5, 0.5])
  // 反同態項為 NaN、對合項為 0：取大不得回報 0
  assert_true(@markov.dual_chain_residual(f, g).is_nan(), msg="dual_chain")
  // 含 NaN 的列不與任何列相等
  let e = @markov.Kernel::flat(rows=2, cols=2, [nan, 1.0, 0.0, 1.0])
  assert_eq(@markov.fiber_class(e), [0, 1])
}
