// 幾乎處等定理（T-ae-1..3）

///|
test "T-ae-1 =_μ 為等價關係（零測列可任意差異）" {
  let base = @markov.random_kernel(3, 2, 91)
  // g：僅 x=0（零測）列不同
  let g = @markov.Kernel(rows=3, cols=2, fn(i, j) {
    if i == 0 {
      1.0 - @markov.at(base, i, j)
    } else {
      @markov.at(base, i, j)
    }
  })
  // h：與 base 同於支援、與 g 差於零測列（三者兩兩於零測列相異）
  let h = @markov.Kernel(rows=3, cols=2, fn(i, j) {
    if i == 0 {
      0.5
    } else {
      @markov.at(base, i, j)
    }
  })
  let mu = @markov.Kernel::dist(3, fn(x) { if x == 0 { 0.0 } else { 0.5 } })
  assert_true(@markov.ae_eq(base, base, mu), msg="反身")
  assert_true(@markov.ae_eq(base, g, mu), msg="對稱（零測差異）")
  assert_true(@markov.ae_eq(g, base, mu), msg="對稱（反向）")
  assert_true(@markov.ae_eq(g, h, mu), msg="傳遞性中介")
  assert_true(@markov.ae_eq(base, h, mu), msg="傳遞性結論")
  assert_true(@markov.ae_gap(base, g, mu) == 0.0, msg="支援上零差距")
}

///|
test "T-ae-2 a.e. 相等 ⟹ 推前分佈相等" {
  let f = @markov.random_kernel(3, 2, 92)
  let g = @markov.Kernel(rows=3, cols=2, fn(i, j) {
    if i == 1 {
      0.0
    } else {
      @markov.at(f, i, j)
    }
  })
  // μ 使 x=1 為零元，但 f,g 僅 x=1 不同 → a.e. 相等
  let mu = @markov.Kernel::dist(3, fn(x) { if x == 1 { 0.0 } else { 0.5 } })
  assert_true(@markov.ae_eq(f, g, mu), msg="a.e. 相等")
  check_kernel(@markov.pushforward(mu, f), @markov.pushforward(mu, g), 1.0e-12)
}

///|
test "T-ae-3 解體零測約定差異僅 a.e. 相等" {
  // f 使 (x=0, y∈{1,2}) 邊緣為零
  let f = @markov.Kernel(rows=3, cols=6, fn(x, c) {
    let y = c / 2
    let z = c % 2
    if x == 0 {
      if y == 0 {
        if z == 0 {
          0.5
        } else {
          0.5
        }
      } else {
        0.0
      }
    } else {
      1.0 / 6.0
    }
  })
  let d = @markov.disintegrate(f, 2)
  // 另一約定：零邊緣列以 δ₀ 填補
  let alt = @markov.Kernel(rows=9, cols=2, fn(r, z) {
    let m = @markov.at(d.marginal, r / 3, r % 3)
    if m > 1.0e-12 {
      @markov.at(d.given, r, z)
    } else if z == 0 {
      1.0
    } else {
      0.0
    }
  })
  // a.e. 基準：以邊緣分佈（於 X×Y）為 μ
  let mu = @markov.Kernel::dist(9, fn(k) {
    @markov.at(d.marginal, k / 3, k % 3) / 3.0
  })
  assert_true(@markov.ae_eq(d.given, alt, mu), msg="零測約定差異僅 a.e.")
  assert_true(@markov.max_diff(d.given, alt) > 0.0, msg="全域上確實不同")
}
