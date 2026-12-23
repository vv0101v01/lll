// 條件化與解體定理（T-dis-1..3）

///|
test "T-dis-1/2 解體重建與條件核隨機性（含零邊緣列）" {
  // f : X→Y×Z，刻意讓某些 (x,y) 邊緣為 0
  let f = @markov.Kernel(rows=3, cols=6, fn(x, c) {
    // Z=2, Y=3；x=0 時僅 y=0 有質量 → (0,1),(0,2) 為零邊緣
    let y = c / 2
    let z = c % 2
    if x == 0 {
      if y == 0 {
        if z == 0 {
          0.6
        } else {
          0.4
        }
      } else {
        0.0
      }
    } else {
      1.0 / 6.0
    }
  })
  assert_true(@markov.is_stochastic(f), msg="f 列隨機")
  let d = @markov.disintegrate(f, 2)
  assert_true(
    @markov.is_stochastic(d.given),
    msg="條件核列隨機（含零列均勻）",
  )
  check_kernel(@markov.reconstruct(d, 2), f, 1.0e-9)
}

///|
test "T-dis-1 一般隨機核之解體重建" {
  let f = @markov.random_kernel(4, 6, 71) // X=4, Y=3, Z=2
  let d = @markov.disintegrate(f, 2)
  check_kernel(@markov.reconstruct(d, 2), f, 1.0e-9)
}

///|
test "T-dis-3 條件核即貝氏後驗 P(z | x, y)" {
  let f = @markov.random_kernel(3, 12, 72) // Y=3, Z=4
  let d = @markov.disintegrate(f, 4)
  for x in 0..<3 {
    for y in 0..<3 {
      let m = @markov.at(d.marginal, x, y)
      if m > 1.0e-9 {
        for z in 0..<4 {
          let h = @markov.at(d.given, x * 3 + y, z)
          check_close(h, @markov.at(f, x, y * 4 + z) / m, 1.0e-9)
        }
      }
    }
  }
}
