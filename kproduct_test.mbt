// 柯爾莫哥洛夫乘積與資訊論定理（T-kp-1..5）

///|
test "T-kp-1 乘積邊緣復原" {
  let mu = @markov.Kernel::dist(2, fn(x) { [0.3, 0.7][x] })
  let nu = @markov.Kernel::dist(3, fn(y) { [0.2, 0.5, 0.3][y] })
  let j = @markov.kproduct(mu, nu)
  assert_true(@markov.is_stochastic(j), msg="乘積列隨機")
  check_kernel(@markov.marginal(j, 2, 0), mu, 1.0e-12)
  check_kernel(@markov.marginal(j, 2, 1), nu, 1.0e-12)
}

///|
test "T-kp-2 KL 可加性" {
  let mu = @markov.Kernel::dist(2, fn(x) { [0.3, 0.7][x] })
  let rho = @markov.Kernel::dist(2, fn(x) { [0.6, 0.4][x] })
  let nu = @markov.Kernel::dist(3, fn(y) { [0.2, 0.5, 0.3][y] })
  let sig = @markov.Kernel::dist(3, fn(y) { [0.1, 0.1, 0.8][y] })
  let lhs = @markov.kl(@markov.kproduct(mu, nu), @markov.kproduct(rho, sig))
  let rhs = @markov.kl(mu, rho) + @markov.kl(nu, sig)
  check_close(lhs, rhs, 1.0e-12)
}

///|
test "T-kp-3 鏈式法則 KL(p‖μ⊗ν) = KL(p_X‖μ) + KL(p‖p_X⊗ν)" {
  let p = @markov.Kernel::dist(6, fn(k) { [0.1, 0.2, 0.15, 0.25, 0.1, 0.2][k] })
  let mu = @markov.Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
  let nu = @markov.Kernel::dist(3, fn(y) {
    [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0][y]
  })
  let px = @markov.marginal(p, 2, 0)
  let lhs = @markov.kl(p, @markov.kproduct(mu, nu))
  // 鏈式：KL(p‖μ⊗ν) = KL(p_X‖μ) + KL(p‖p_X⊗ν)
  let rhs = @markov.kl(px, mu) + @markov.kl(p, @markov.kproduct(px, nu))
  check_close(lhs, rhs, 1.0e-12)
}

///|
test "T-kp-4 獨立刻畫：I(X;Y)=0 ⟺ 乘積；相依 > 0" {
  let mu = @markov.Kernel::dist(2, fn(x) { [0.3, 0.7][x] })
  let nu = @markov.Kernel::dist(3, fn(y) { [0.2, 0.5, 0.3][y] })
  check_close(@markov.mutual_info(@markov.kproduct(mu, nu), 2), 0.0, 1.0e-12)
  // 相依聯合：質量集中於對角
  let dep = @markov.Kernel::dist(4, fn(k) {
    if k == 0 || k == 3 {
      0.5
    } else {
      0.0
    }
  })
  assert_true(
    @markov.mutual_info(dep, 2) > 0.5,
    msg="相依聯合互信息為正",
  )
  assert_true(@markov.entropy(@markov.kproduct(mu, nu)) > 0.0, msg="熵為正")
}

///|
test "T-kp-5 條件互信息：CI 黏合為 0、相依為正" {
  // B⊥C|A 由 ci_glue 構造：A bit0, B bit1, C bit2（輸出為滿宇宙 3 變數主序乘積）
  let mu_a = @markov.Kernel::dist(2, fn(a) { [0.4, 0.6][a] })
  let kb = @markov.Kernel(rows=2, cols=2, fn(a, b) {
    if a == b {
      0.8
    } else {
      0.2
    }
  })
  let kc = @markov.Kernel(rows=2, cols=2, fn(a, c) {
    if a == c {
      0.7
    } else {
      0.3
    }
  })
  let j = @markov.ci_glue(mu_a, 1, kb, 2, kc, 4)
  assert_true(@markov.is_stochastic(j), msg="黏合分佈")
  check_close(@markov.cond_mi(j, 2, 4, 1), 0.0, 1.0e-9) // I(B;C|A) = 0
  assert_true(
    @markov.cond_mi(j, 2, 4, 0) > 0.001,
    msg="邊緣上 B,C 經共同因 A 相依",
  )
  // 相依例：A 獨立公平、B 公平、C = B → 給定 A 仍共變
  let dep = @markov.Kernel::dist(8, fn(k) {
    let c = k / 4 % 2
    let b = k / 2 % 2
    if b == c {
      0.25
    } else {
      0.0
    }
  })
  assert_true(
    @markov.cond_mi(dep, 2, 4, 1) > 0.1,
    msg="B,C 給定 A 相依（C=B 共變）",
  )
}

///|
test "T-kp-6/7/8 三空間特化：I-投影分解、雙鏈望遠鏡、DPI 縮性" {
  assert_true(@markov.kp_orth_check(), msg="kp_orth 正交")
  assert_true(@markov.kp_dual_check(), msg="kp_dual 對偶")
  assert_true(@markov.kp_quot_check(), msg="kp_quot 商")
}
