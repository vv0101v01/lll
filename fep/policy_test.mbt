// 預期自由能與價值（T3-ef-1、T3-val-1）

///|
fn bandit() -> @fep.Fep {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let l0 = @markov.random_kernel(3, 3, 511)
  let l1 = @markov.random_kernel(3, 3, 512)
  let l2 = @markov.random_kernel(3, 3, 513)
  let pref = @markov.Kernel::dist(3, fn(y) { [0.6, 0.3, 0.1][y] })
  @fep.Fep(prior=mu, likes=[l0, l1, l2], pref~)
}

///|
test "T3-ef-1 預期自由能：精確塌縮 G = E_Q[−ln ν]；G = E[C] − E[A]" {
  let b = bandit()
  for a in 0..<b.na {
    assert_true(@fep.g_collapse_residual(b, a) < 1.0e-9, msg="G 塌縮")
    assert_true(@fep.g_decomp_residual(b, a) < 1.0e-9, msg="G = E[C] − E[A]")
  }
}

///|
test "T3-val-1 認知價值：資訊增益身分 + 非負 + 獨立性零見證" {
  let b = bandit()
  for a in 0..<b.na {
    assert_true(
      @fep.epistemic_identity_residual(b, a) < 1.0e-9,
      msg="V_e 身分",
    )
    assert_true(@fep.epistemic_value(b, a) >= -1.0e-12, msg="V_e ≥ 0")
  }
  // 獨立性見證：likes 各列相同 → V_e = 0
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let row = @markov.Kernel::dist(4, fn(y) { [0.4, 0.3, 0.2, 0.1][y] })
  let lk = @markov.Kernel(rows=3, cols=4, fn(_i, j) { @markov.at(row, 0, j) })
  let b2 = @fep.Fep(prior=mu, likes=[lk], pref=@markov.uniform(4))
  assert_true(@fep.epistemic_value(b2, 0) < 1.0e-9, msg="獨立 → V_e = 0")
}

///|
test "T3-val-2 策略選擇算法：argmin G 與 argmax(V_e+V_p) 可執行" {
  let b = bandit()
  let ag = @fep.select_g(b)
  let av = @fep.select_value(b)
  assert_true(ag >= 0 && ag < b.na, msg="select_g 在範圍")
  assert_true(av >= 0 && av < b.na, msg="select_value 在範圍")
  // argmin 性質：所選動作 G 不大於任何其他動作
  for a in 0..<b.na {
    assert_true(
      @fep.g_expect(b, ag) <= @fep.g_expect(b, a) + 1.0e-12,
      msg="argmin 性質",
    )
    assert_true(
      @fep.epistemic_value(b, av) + @fep.pragmatic_value(b, av) >=
      @fep.epistemic_value(b, a) + @fep.pragmatic_value(b, a) - 1.0e-12,
      msg="argmax 性質",
    )
  }
}

///|
test "T3-val-2 策略選擇：最優動作在後面也選得到；平手取較小索引；G 不看偏好" {
  let mu = @markov.uniform(2)
  let rows = fn(p : Double) {
    @markov.Kernel(rows=2, cols=2, fn(_, j) { if j == 0 { p } else { 1.0 - p } })
  }
  // 結果與狀態獨立（V_e = 0），偏好集中在結果 0
  let pref = @markov.Kernel::dist(2, fn(y) { [0.9, 0.1][y] })
  let noisy = rows(0.5) // G = ln 2
  let good = rows(1.0) // G = 0，必得偏好結果
  let bad = rows(0.0) // G = 0，必得非偏好結果
  let last = @fep.Fep(prior=mu, likes=[noisy, noisy, good], pref~)
  assert_true(@fep.select_g(last) == 2, msg="G 最小在索引 2")
  assert_true(@fep.select_value(last) == 2, msg="價值最大在索引 2")
  let tie = @fep.Fep(prior=mu, likes=[noisy, good, good], pref~)
  assert_true(@fep.select_g(tie) == 1, msg="G 平手取較小索引")
  assert_true(@fep.select_value(tie) == 1, msg="價值平手取較小索引")
  // 兩種準則不等價：G 只看結果熵，偏好只進 V_p
  let split = @fep.Fep(prior=mu, likes=[bad, good], pref~)
  assert_true(
    @fep.select_g(split) == 0,
    msg="G 相同 → 索引 0（非偏好）",
  )
  assert_true(@fep.select_value(split) == 1, msg="V_p 區分偏好")
}

// 費雪資訊與自然梯度（T3-fig-1）

///|
test "T3-fig-1 自然梯度重參數化不變性；普通梯度坐標依賴見證" {
  let g = [0.3, -0.7]
  assert_true(
    @fep.natural_invariance_residual(2.0, g) < 1.0e-12,
    msg="不變性",
  )
  assert_true(
    @fep.natural_invariance_residual(0.25, [1.2, 0.4]) < 1.0e-12,
    msg="不變性 2",
  )
  assert_true(@fep.plain_gradient_coord_witness(g), msg="普通梯度非不變")
}

///|
test "T3-fig-2/3/4 三空間特化：費雪合同正定、雙路徑同值、能量規範不變" {
  assert_true(@fep.fig_orth_check(), msg="fig_orth 正交")
  assert_true(@fep.fig_dual_check(), msg="fig_dual 對偶")
  assert_true(@fep.fig_quot_check(), msg="fig_quot 商")
}
