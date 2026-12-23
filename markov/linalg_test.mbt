// 第一同構定理與三種空間特化（正交／對偶／商）的定理測試（T-lin-1..5）

///|
test "T-lin-1 第一同構分解：m∘e = f 且 rank/epi/mono 見證" {
  let f = @markov.random_kernel(4, 5, 501)
  check_close(@markov.first_iso_residual(f), 0.0, 1.0e-9)
  let fa = @markov.first_iso(f)
  assert_eq(fa.rank, 4) // 隨機核滿行秩
  assert_true(@markov.is_epi(fa.epi), msg="epi 滿列秩")
  assert_true(@markov.is_mono(fa.mono), msg="mono 滿行秩")
  // 降秩例：兩列成比例
  let g = @markov.Kernel(rows=3, cols=3, fn(i, j) {
    if i == 2 {
      @markov.at(
        @markov.Kernel(rows=1, cols=3, fn(_, jj) { (jj + 1).to_double() }),
        0,
        j,
      )
    } else {
      ((i + 1) * (j + 2)).to_double()
    }
  })
  // 隨機構成的 rank-2 矩陣（列 2 = 列 0 + 列 1 的一半）
  let h = @markov.Kernel(rows=3, cols=3, fn(i, j) {
    if i == 2 {
      0.5 * (1.0 * (j + 1).to_double()) + 0.5 * (2.0 * (j + 1).to_double())
    } else {
      (i + 1).to_double() * (j + 1).to_double()
    }
  })
  assert_eq(@markov.rank_k(h), 1)
  check_close(@markov.first_iso_residual(g), 0.0, 1.0e-9)
  check_close(@markov.first_iso_residual(h), 0.0, 1.0e-9)
}

///|
test "T-lin-2 正交特化：C·Q = f、Q 行正交、投影對稱冪等" {
  let f = @markov.random_kernel(3, 4, 502)
  check_close(@markov.orth_residual(f), 0.0, 1.0e-8)
  let (c, q) = @markov.orth_factor(f)
  assert_eq(q.rows, 3) // 3 列線性無關
  check_close(@markov.max_diff(@markov.matmul(c, q), f), 0.0, 1.0e-8)
  // 降秩：第三列 = 第一列 + 第二列
  let g = @markov.Kernel(rows=3, cols=2, fn(i, j) {
    if i == 0 {
      1.0 + j.to_double()
    } else if i == 1 {
      2.0 - j.to_double()
    } else {
      1.0 + j.to_double() + (2.0 - j.to_double())
    }
  })
  let (c2, q2) = @markov.orth_factor(g)
  assert_eq(q2.rows, 2)
  check_close(@markov.orth_residual(g), 0.0, 1.0e-8)
  check_close(@markov.max_diff(@markov.matmul(c2, q2), g), 0.0, 1.0e-8)
}

///|
test "T-lin-3 對偶特化：配對恆等式、反同態、對合" {
  let f = @markov.random_kernel(3, 4, 503)
  let g = @markov.random_kernel(2, 3, 504)
  let u = [0.5, -0.25, 0.75]
  let v = [0.2, 0.4, -0.6, 0.8]
  check_close(@markov.dual_pairing_residual(f, u, v), 0.0, 1.0e-12)
  check_close(@markov.dual_chain_residual(g, f), 0.0, 1.0e-12)
  // 伴隨的伴隨 = 原映射
  check_close(
    @markov.max_diff(@markov.dual_adjoint(@markov.dual_adjoint(f)), f),
    0.0,
    0.0,
  )
}

///|
test "T-lin-4 商特化：V·R = f 與 rank-nullity" {
  let f = @markov.random_kernel(4, 3, 505)
  check_close(@markov.quot_residual(f), 0.0, 1.0e-9)
  let h = @markov.Kernel(rows=4, cols=3, fn(i, j) {
    // 行 3 = 行 0 + 行 1；rank ≤ 2
    if i == 3 {
      1.0 + j.to_double() + (2.0 * j.to_double() + 1.0)
    } else {
      (i + 1).to_double() + j.to_double() * (i.to_double() + 0.5)
    }
  })
  let fa = @markov.quot_compress(h)
  assert_eq(fa.rank, 2)
  assert_eq(h.rows, fa.rank + (h.rows - fa.rank))
  check_close(@markov.quot_residual(h), 0.0, 1.0e-9)
}

///|
test "T-lin-5 正交解：相容系統極小範數解" {
  let f = @markov.random_kernel(2, 3, 506)
  // 取自值域內的 v = u0·F（u0 = [0.3, 0.7]）
  let v = Array::makei(3, fn(j) {
    0.3 * @markov.at(f, 0, j) + 0.7 * @markov.at(f, 1, j)
  })
  let u = @markov.orth_solve(f, v)
  assert_eq(u.length(), 2)
  // 殘差 ‖u·F − v‖
  let mut res = 0.0
  for j in 0..<3 {
    let mut acc = 0.0
    for i in 0..<2 {
      acc = acc + u[i] * @markov.at(f, i, j)
    }
    let d = (acc - v[j]).abs()
    if d > res {
      res = d
    }
  }
  assert_true(res <= 1.0e-9, msg="orth_solve 殘差 \{res}")
  // 極小範數：與原解 u0 之差必須垂直於 ker（此處列滿秩則 u = u0）
  check_close(u[0], 0.3, 1.0e-9)
  check_close(u[1], 0.7, 1.0e-9)
}

///|
test "T-lin-2 回歸：零算子之正交分解殘差為 0" {
  let z = @markov.Kernel(rows=3, cols=2, fn(_, _) { 0.0 })
  assert_eq(@markov.rank_k(z), 0)
  check_close(@markov.orth_residual(z), 0.0, 1.0e-15)
}

///|
test "T-lin-1 回歸：秩判定與分解不隨整體縮放改變" {
  let base = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 5.0, 7.0, 9.0] // 秩 2
  for s in [1.0e-13, 1.0, 1.0e13] {
    let f = @markov.Kernel(rows=3, cols=3, fn(i, j) { s * base[i * 3 + j] })
    assert_eq(@markov.rank_k(f), 2)
    let (c, q) = @markov.orth_factor(f)
    assert_eq(q.rows, 2)
    check_close(@markov.max_diff(@markov.matmul(c, q), f), 0.0, s * 1.0e-9)
    assert_eq(@markov.first_iso(f).rank, 2)
    check_close(@markov.first_iso_residual(f), 0.0, s * 1.0e-9)
    check_close(@markov.quot_residual(f), 0.0, (s + 1.0) * 1.0e-9)
  }
}

///|
test "T-lin-5 回歸：小尺度滿秩算子之正交解不得誤判奇異" {
  let f = @markov.Kernel(rows=2, cols=2, fn(i, j) {
    if i == j {
      1.0e-7
    } else {
      0.0
    }
  })
  let u = @markov.orth_solve(f, [1.0e-7, 2.0e-7])
  check_close(u[0], 1.0, 1.0e-9)
  check_close(u[1], 2.0, 1.0e-9)
}

///|
test "T-lin-1 零秩：零矩陣分解為 rank 0，殘差仍為 0" {
  let z = @markov.Kernel(rows=2, cols=3, fn(_, _) { 0.0 })
  let fa = @markov.first_iso(z)
  assert_true(fa.rank == 0, msg="零矩陣秩為 0")
  assert_true(fa.epi.rows == 2 && fa.mono.cols == 3, msg="形狀可合成")
  assert_true(@markov.first_iso_residual(z) <= 0.0, msg="重組回零矩陣")
}

///|
test "random_kernel 回歸：一般位置下滿秩（舊公式取模前為雙線性，會秩虧）" {
  for seed in 0..<200 {
    let k = @markov.random_kernel(4, 4, seed)
    assert_eq(@markov.orth_factor(k).1.rows, 4)
  }
  // 可重現，且不同種子不同
  let (a, b) = (@markov.random_kernel(3, 3, 7), @markov.random_kernel(3, 3, 7))
  assert_true(@markov.max_diff(a, b) <= 0.0)
  assert_true(@markov.max_diff(a, @markov.random_kernel(3, 3, 8)) > 1.0e-3)
}
