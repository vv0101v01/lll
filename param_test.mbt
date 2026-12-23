// 參數化範疇定理（T-par-1..4）

///|
test "T-par-1 Kleisli 單位律：Dirac 為單位、族合成逐點滿足範疇律" {
  let f = @markov.random_kernel(3, 2, 101)
  // 左單位：δ 輸入再 f = 取 f 的對應列
  let row1 = @markov.Kernel(rows=1, cols=2, fn(_, j) { @markov.at(f, 1, j) })
  check_kernel(@markov.pushforward(@markov.dirac(3, 1), f), row1, 1.0e-12)
  // 族合成結合律逐纖維化歸 (A1)
  let fs = @markov.Family([
    @markov.random_kernel(2, 3, 102),
    @markov.random_kernel(2, 3, 103),
  ])
  let gs = @markov.Family([
    @markov.random_kernel(3, 2, 104),
    @markov.random_kernel(3, 2, 105),
  ])
  let hs = @markov.Family([
    @markov.random_kernel(2, 2, 106),
    @markov.random_kernel(2, 2, 107),
  ])
  let lhs = @markov.fam_seq(@markov.fam_seq(fs, gs), hs)
  let rhs = @markov.fam_seq(fs, @markov.fam_seq(gs, hs))
  for p in 0..<2 {
    check_kernel(lhs.ks[p], rhs.ks[p], 1.0e-9)
  }
  // 左單位：id_Y ∘ f = f；右單位：f ∘ id_X = f
  let idy = @markov.fam_id(2, 3)
  let idx = @markov.fam_id(2, 2)
  let fi = @markov.fam_seq(fs, idy)
  let fx = @markov.fam_seq(idx, fs)
  for p in 0..<2 {
    check_kernel(fi.ks[p], fs.ks[p], 1.0e-9)
    check_kernel(fx.ks[p], fs.ks[p], 1.0e-9)
  }
}

///|
test "T-par-2 強制子定律：P 保留、邊緣復原、丟棄 P 還原 f" {
  let f = @markov.random_kernel(2, 3, 111)
  let nu = @markov.Kernel::dist(2, fn(p) { [0.25, 0.75][p] })
  let st = @markov.strength(f, nu)
  let mu_x = @markov.Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
  let joint = @markov.pushforward(@markov.kproduct(mu_x, nu), st) // 於 Y×P（3×2）
  check_kernel(
    @markov.marginal(joint, 3, 0),
    @markov.pushforward(mu_x, f),
    1.0e-9,
  )
  check_kernel(@markov.marginal(joint, 3, 1), nu, 1.0e-9)
  // 丟棄輸出 P 與「先輸入丟 P 再 f」一致（同為 X×P→1）
  check_kernel(
    @markov.compose(@markov.discard(3 * 2), st),
    @markov.compose(@markov.discard(3), @markov.compose(f, @markov.fst(2, 2))),
    1.0e-12,
  )
}

///|
test "T-par-3/4 共享參數：混合分解 + 給定 P 條件獨立" {
  let fs = @markov.Family([
    @markov.random_kernel(2, 2, 121),
    @markov.random_kernel(2, 2, 122),
  ])
  let gs = @markov.Family([
    @markov.random_kernel(2, 2, 123),
    @markov.random_kernel(2, 2, 124),
  ])
  let nu = @markov.Kernel::dist(2, fn(p) { [0.3, 0.7][p] })
  let mu1 = @markov.Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
  let mu2 = @markov.Kernel::dist(2, fn(x) { [0.5, 0.5][x] })
  // 聯合（Y, Y', P）編碼 (y·2 + y')·2 + p
  let j3 = @markov.Kernel::dist(8, fn(k) {
    let p = k % 2
    let t = k / 2
    let y2 = t % 2
    let y = t / 2
    let fy = @markov.pushforward(mu1, fs.ks[p])
    let gy = @markov.pushforward(mu2, gs.ks[p])
    @markov.at(nu, 0, p) * @markov.at(fy, 0, y) * @markov.at(gy, 0, y2)
  })
  // T-par-4：I(Y;Y'|P) = 0（編碼 k=(y·2+y')·2+p：Y=bit2, Y'=bit1, P=bit0）
  check_close(@markov.cond_mi(j3, 4, 2, 1), 0.0, 1.0e-9)
  // T-par-3：marginal_{Y,Y'} = pushforward(μ1⊗μ2⊗ν, shared_param)
  let input = @markov.kproduct(@markov.kproduct(mu1, mu2), nu)
  let out = @markov.pushforward(input, @markov.shared_param(fs, gs))
  let j3_marg = @markov.Kernel(rows=1, cols=4, fn(_, c) {
    @markov.at(j3, 0, c * 2) + @markov.at(j3, 0, c * 2 + 1)
  })
  check_kernel(out, j3_marg, 1.0e-9)
}
