// 邊緣預層與條件獨立黏合定理（T-pf-1..5）

///|
test "T-pf-1 預層定律：限制結合與單位" {
  let j = @markov.random_kernel(1, 8, 161) // 全遮罩 {0,1,2} 之聯合
  let r6 = @markov.restrict(j, 7, 6)
  let via = @markov.restrict(r6, 6, 4)
  let direct = @markov.restrict(j, 7, 4)
  check_kernel(via, direct, 1.0e-12)
  check_kernel(@markov.restrict(j, 7, 7), j, 1.0e-12)
}

///|
test "T-pf-2 兩集黏合：邊緣復原 + 給定交集 CI + CI 耦合選取" {
  let j = @markov.random_kernel(1, 8, 162)
  let mu_m = @markov.restrict(j, 7, 3) // 遮罩 {0,1}（緊密打包：2^{|2|}）
  let mu_n = @markov.restrict(j, 7, 6) // 遮罩 {1,2}；交集 {1}
  let g = @markov.glue2(mu_m, 3, mu_n, 6)
  assert_true(@markov.is_stochastic(g), msg="相容邊緣黏合仍列隨機")
  check_kernel(@markov.restrict(g, 7, 3), mu_m, 1.0e-9)
  check_kernel(@markov.restrict(g, 7, 6), mu_n, 1.0e-9)
  // 給定交集(bit1)條件獨立：A=bit0, C=bit2, B=bit1
  check_close(@markov.cond_mi(g, 1, 4, 2), 0.0, 1.0e-9)
  // 黏合為決定性運算：對自身邊緣再黏合復原
  let g2 = @markov.glue2(
    @markov.restrict(g, 7, 3),
    3,
    @markov.restrict(g, 7, 6),
    6,
  )
  check_kernel(g2, g, 1.0e-9)
  // 一般聯合非 CI：黏合選取 CI 耦合而非復原原聯合（邊緣不決定聯合）
  assert_true(
    @markov.max_diff(g, j) > 1.0e-6,
    msg="黏合 ≠ 原聯合（除非原即 CI）",
  )
}

///|
test "T-pf-3 CI 點黏合之邊緣復原（接 kproduct T-kp-5）" {
  let mu_a = @markov.mk_dist(2, fn(a) { [0.4, 0.6][a] })
  let kb = @markov.mk_kernel(2, 2, fn(a, b) { if a == b { 0.8 } else { 0.2 } })
  let kc = @markov.mk_kernel(2, 2, fn(a, c) { if a == c { 0.7 } else { 0.3 } })
  let j = @markov.glue(mu_a, 1, kb, 2, kc, 4)
  check_kernel(@markov.restrict(j, 7, 1), mu_a, 1.0e-9)
  check_close(@markov.cond_mi(j, 2, 4, 1), 0.0, 1.0e-9)
}

///|
test "T-pf-4 非唯一性：奇偶族相同成對邊緣、相異聯合" {
  let j0 = @markov.mk_dist(8, fn(_) { 0.125 })
  let j1 = @markov.mk_dist(8, fn(k) {
    let bits = k % 2 + k / 2 % 2 + k / 4 % 2
    let sign = if bits % 2 == 0 { 1.0 } else { -1.0 }
    0.125 * (1.0 + 0.5 * sign)
  })
  check_kernel(@markov.restrict(j0, 7, 3), @markov.restrict(j1, 7, 3), 1.0e-12)
  check_kernel(@markov.restrict(j0, 7, 5), @markov.restrict(j1, 7, 5), 1.0e-12)
  check_kernel(@markov.restrict(j0, 7, 6), @markov.restrict(j1, 7, 6), 1.0e-12)
  assert_true(
    @markov.max_diff(j0, j1) > 0.05,
    msg="聯合不同 → 成對邊緣不決定聯合",
  )
}

///|
test "T-pf-5 不相容證書：函式關聯矛盾" {
  // A=bit0, B=bit1, C=bit2，邊緣皆緊密 rank 打包於其遮罩：
  //   μ_AB（遮罩 0b011，rank 索引 = a + 2b）：B=A ⟹ 索引 {0, 3}
  //   μ_AC（遮罩 0b101，rank 索引 = a + 2c）：C=A ⟹ 索引 {0, 3}
  //   μ_BC（遮罩 0b110，rank 索引 = b + 2c）：B≠C ⟹ 索引 {1, 2}；B=C ⟹ {0, 3}
  let mu_ab = @markov.mk_dist(4, fn(k) {
    if k == 0 || k == 3 {
      0.5
    } else {
      0.0
    }
  })
  let mu_ac = @markov.mk_dist(4, fn(k) {
    if k == 0 || k == 3 {
      0.5
    } else {
      0.0
    }
  })
  let mu_bc_bad = @markov.mk_dist(4, fn(k) {
    if k == 1 || k == 2 {
      0.5
    } else {
      0.0
    }
  })
  let mu_bc_ok = @markov.mk_dist(4, fn(k) {
    if k == 0 || k == 3 {
      0.5
    } else {
      0.0
    }
  })
  assert_true(
    @markov.certify_inconsistent(mu_ab, 3, mu_ac, 5, mu_bc_bad, 6),
    msg="矛盾邊緣必被證書識破",
  )
  assert_true(
    !@markov.certify_inconsistent(mu_ab, 3, mu_ac, 5, mu_bc_ok, 6),
    msg="相容邊緣不誤報",
  )
}
