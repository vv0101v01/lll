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
  }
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
