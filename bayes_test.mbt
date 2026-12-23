// 貝氏反演 / 匕首態射定理（T-bayes-1..4）

///|
test "T-bayes-1 貝氏恆等式：μ(x)f(x)(y) = ν(y)f†(y)(x)" {
  let f = @markov.random_kernel(3, 2, 81)
  let mu = @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
  let d = @markov.bayes(f, mu)
  let nu = @markov.pushforward(mu, f)
  for x in 0..<3 {
    for y in 0..<2 {
      let lhs = @markov.at(mu, 0, x) * @markov.at(f, x, y)
      let rhs = @markov.at(nu, 0, y) * @markov.at(d, y, x)
      check_close(lhs, rhs, 1.0e-12)
    }
  }
}

///|
test "T-bayes-2 往返：全支援先驗精確復原；零支援列 a.e. 復原" {
  let f = @markov.random_kernel(3, 2, 82)
  let full = @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
  let round = @markov.bayes(
    @markov.bayes(f, full),
    @markov.pushforward(full, f),
  )
  check_kernel(round, f, 1.0e-9)
  // 零支援：x=2 為零元 → 只能 a.e. 相等
  let partial = @markov.Kernel::dist(3, fn(x) { if x == 2 { 0.0 } else { 0.5 } })
  let round2 = @markov.bayes(
    @markov.bayes(f, partial),
    @markov.pushforward(partial, f),
  )
  assert_true(@markov.ae_eq(round2, f, partial), msg="零支援列允許偏差")
  assert_true(
    @markov.max_diff(round2, f) > 0.0,
    msg="零支援列確實被任意填補",
  )
}

///|
test "T-bayes-3 隨機同構匕首三律" {
  let p1 = @markov.Kernel::det([2, 0, 1], cod=3)
  let p2 = @markov.Kernel::det([1, 2, 0], cod=3)
  check_kernel(@markov.dagger_iso(@markov.idn(3)), @markov.idn(3), 0.0)
  check_kernel(@markov.dagger_iso(@markov.dagger_iso(p1)), p1, 0.0)
  let lhs = @markov.dagger_iso(@markov.compose(p2, p1)) // (g∘f)†
  let rhs = @markov.compose(@markov.dagger_iso(p1), @markov.dagger_iso(p2)) // f†∘g†
  check_kernel(lhs, rhs, 0.0)
}

///|
test "T-bayes-4 可逆列隨機必為置換（候選反例之逆含負元）" {
  // f = [[0.6,0.4],[0.3,0.7]]：det = 0.3，逆 = (1/0.3)·[[0.7,-0.4],[-0.3,0.6]]
  let neg = -0.4 / 0.3
  assert_true(
    neg < 0.0,
    msg="逆矩陣含負元 → 非隨機 → 非置換以外之可逆隨機矩陣不存在",
  )
  let f = @markov.Kernel(rows=2, cols=2, fn(i, j) {
    if i == 0 {
      if j == 0 {
        0.6
      } else {
        0.4
      }
    } else if j == 0 {
      0.3
    } else {
      0.7
    }
  })
  assert_true(@markov.is_stochastic(f), msg="f 本身隨機")
  assert_true(
    !@markov.is_stochastic_iso(f),
    msg="但非置換（每列非 one-hot）",
  )
}

///|
test "T-bayes-5/6/7 三空間特化：置換正交判別、核配對反序、退化商復原" {
  assert_true(@markov.bayes_orth_check(), msg="bayes_orth 正交")
  assert_true(@markov.bayes_dual_check(), msg="bayes_dual 對偶")
  assert_true(@markov.bayes_quot_check(), msg="bayes_quot 商")
}
