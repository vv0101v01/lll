// 範疇3 測試共用輔助（黑盒：僅公開 API）

///|
fn close3(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() < eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

// —— 變分自由能（T3-vfe-1..2）——

///|
test "T3-vfe-1 下界恆等式：F = KL(q‖post) − ln ν；q=post 等號；F ≥ −ln ν" {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
  let o = @markov.random_kernel(3, 4, 501)
  let v = @fep.VarFree(prior=mu, likelihood=o)
  let q = @markov.Kernel::dist(3, fn(x) { [0.6, 0.1, 0.3][x] })
  for yy in 0..<v.y {
    assert_true(
      @fep.vfe_bound_residual(v, q, yy) < 1.0e-9,
      msg="bound identity",
    )
    // 下界：F ≥ −ln ν
    let nu = @fep.vfe_predict(v)
    let w = @markov.at(nu, 0, yy)
    if w > 1.0e-9 {
      assert_true(
        @fep.vfe(v, q, yy) >= -@math.ln(w) - 1.0e-9,
        msg="F ≥ −ln ν",
      )
    }
  }
  // q = post：等號（F = −ln ν）
  let p = @fep.vfe_post(v, 1)
  let nu = @fep.vfe_predict(v)
  close3(@fep.vfe(v, p, 1), -@math.ln(@markov.at(nu, 0, 1)), 1.0e-9)
  // ELBO 恆等式：ELBO = −F = ln ν − KL(q‖post)；證據上界 ELBO ≤ ln ν；q = post 取等
  for yy in 0..<v.y {
    close3(@fep.elbo_vfe(v, q, yy), -@fep.vfe(v, q, yy), 1.0e-12)
    assert_true(
      @fep.elbo_vfe(v, q, yy) <= @math.ln(@markov.at(nu, 0, yy)) + 1.0e-9,
      msg="ELBO ≤ ln ν（證據上界）",
    )
  }
  close3(@fep.elbo_vfe(v, p, 1), @math.ln(@markov.at(nu, 0, 1)), 1.0e-9)
}

///|
test "T3-vfe-2 分解：F = 複雜度 − 準確度" {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.4, 0.4, 0.2][x] })
  let o = @markov.random_kernel(3, 3, 502)
  let v = @fep.VarFree(prior=mu, likelihood=o)
  let q = @markov.Kernel::dist(3, fn(x) { [0.1, 0.7, 0.2][x] })
  for yy in 0..<v.y {
    assert_true(@fep.vfe_decomp_residual(v, q, yy) < 1.0e-9, msg="F = C − A")
    assert_true(@fep.complexity(v, q) >= -1.0e-12, msg="C = KL ≥ 0")
  }
}

// —— 驚奇度 / 自資訊（T3-sur-1）——

///|
test "T3-sur-1 鏈式法則：H(X,Y) = H(X) + H(Y|X)" {
  // 聯合分佈 1×(3*2)
  let j = @markov.Kernel::dist(6, fn(i) { [0.1, 0.2, 0.15, 0.25, 0.1, 0.2][i] })
  assert_true(@fep.surprisal_chain_residual(j, 3, 2) < 1.0e-9, msg="chain rule")
  // 自資訊：δ 點 I = 0？對均勻 3 元：I = ln 3
  let u = @markov.uniform(3)
  close3(@fep.surprisal(u, 0), @math.ln(3.0), 1.0e-12)
  close3(@fep.expected_surprisal(u), @math.ln(3.0), 1.0e-12)
}

// —— 精度與精度加權誤差（T3-prec-1..2）——

///|
test "T3-prec-1 最優精度：w*=1/σ² 方差最小（閉式等號 + 擾動見證）" {
  let vars = [1.0, 2.0, 4.0]
  assert_true(
    @fep.precision_optimality_residual(vars) < 1.0e-12,
    msg="var* = 1/Σ(1/σ²)",
  )
  // 確定性擾動皆不更優
  assert_true(
    @fep.precision_perturbation_witness(vars, [0.1, -0.05, 0.02]),
    msg="擾動 1",
  )
  assert_true(
    @fep.precision_perturbation_witness(vars, [-0.3, 0.2, 0.1]),
    msg="擾動 2",
  )
  assert_true(
    @fep.precision_perturbation_witness(vars, [0.5, 0.5, -0.4]),
    msg="擾動 3",
  )
}

///|
test "T3-prec-2 線性與零點：SWE(cΓ) = c·SWE(Γ)；SWE(Γ,0) = 0" {
  let g = [2.0, 0.5, 1.0]
  let e = [1.0, -2.0, 0.5]
  let g2 = Array::makei(3, fn(i) { 3.0 * g[i] })
  close3(@fep.swe(g2, e), 3.0 * @fep.swe(g, e), 1.0e-12)
  let z = [0.0, 0.0, 0.0]
  close3(@fep.swe(g, z), 0.0, 1.0e-12)
}

///|
test "回歸：驚奇度與貝特能量遇 NaN 須傳播" {
  let nan = 0.0 / 0.0
  let p = @markov.Kernel::flat(rows=1, cols=2, [nan, 0.5])
  assert_true(@fep.expected_surprisal(p).is_nan(), msg="expected_surprisal")
  let c = @fep.BetheChain(
    u0=[1.0, 1.0],
    u1=[1.0, 1.0],
    u2=[1.0, 1.0],
    p01=[1.0, 2.0, 2.0, 1.0],
    p12=[1.0, 2.0, 2.0, 1.0],
  )
  let (mab, mcb) = @fep.bethe_messages(c)
  let (b0, b1, b2, b01, b12) = @fep.bethe_beliefs(c, mab, mcb)
  b1[0] = nan
  assert_true(
    @fep.bethe_free_energy(c, b0, b1, b2, b01, b12).is_nan(),
    msg="bethe",
  )
}

///|
test "T3-DSL1 Precision ⇔ 1/σ²（描述與底層公式一致）" {
  let g = @fep.Precision([2.0], err=[1.0]).run()
  close3(g, 2.0, 1.0e-12) // Γ=[1/σ²]：σ²=0.5 → Γ=2 → eᵀΓe=2
  let vars = [1.0, 2.0, 4.0]
  let gamma = Array::makei(3, fn(i) { 1.0 / vars[i] })
  let e = [1.0, -1.0, 0.5]
  close3(@fep.Precision(gamma, err=e).run(), @fep.swe(gamma, e), 1.0e-12)
}
