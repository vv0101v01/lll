// 隨機餘代數與多項式動力系統定理（T-co-1..3）

///|
test "T-co-1 行為 = 路徑和（n = 1,2,3）" {
  let c = @markov.random_kernel(3, 6, 151) // X=3, Y=2
  for n in [1, 2, 3] {
    check_kernel(
      @markov.behavior(c, 2, n),
      @markov.behavior_paths(c, 2, n),
      1.0e-9,
    )
  }
  // 轉移邊緣一致性：pushforward(μ, step(c)) = 對 pushforward(μ, c) 按輸出因子求和
  let st = @markov.step(c, 2)
  assert_true(@markov.is_stochastic(st), msg="step 列隨機")
  let mu = @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
  let pc = @markov.pushforward(mu, c) // 1×(X×Y)
  let pst = @markov.pushforward(mu, st) // 1×X
  for xp in 0..<3 {
    check_close(
      @markov.at(pst, 0, xp),
      @markov.at(pc, 0, xp * 2) + @markov.at(pc, 0, xp * 2 + 1),
      1.0e-9,
    )
  }
}

///|
test "T-co-2 冪迭代求平穩分布（解析解 4/7, 3/7）" {
  let p = @markov.Kernel(rows=2, cols=2, fn(i, j) {
    if i == 0 {
      if j == 0 {
        0.7
      } else {
        0.3
      }
    } else if j == 0 {
      0.4
    } else {
      0.6
    }
  })
  let pi = @markov.stationary(p, 500)
  check_close(@markov.max_diff(@markov.pushforward(pi, p), pi), 0.0, 1.0e-9)
  check_close(@markov.at(pi, 0, 0), 4.0 / 7.0, 1.0e-6)
}

///|
test "T-co-3 多項式系統：全混雜 ⇒ 平穩均勻、熵率 = ln m" {
  let m = 4
  let noise = @markov.Kernel(rows=m, cols=m, fn(_, _) { 1.0 / m.to_double() })
  // F(x) = round(1 + x) mod 4（coefs = [1, 1]）
  let sys = @markov.poly_system([1.0, 1.0], m, noise)
  assert_true(@markov.is_stochastic(sys), msg="系統列隨機")
  let pi = @markov.stationary(sys, 300)
  check_close(@markov.max_diff(@markov.pushforward(pi, sys), pi), 0.0, 1.0e-9)
  for i in 0..<m {
    check_close(@markov.at(pi, 0, i), 0.25, 1.0e-6)
  }
  check_close(@markov.entropy_rate(sys, pi), @math.ln(4.0), 1.0e-9)
}
