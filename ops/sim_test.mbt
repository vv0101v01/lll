// 互模擬與半共軛、隨機動力系統、行為函子

// —— 互模擬 ——

///|
fn swap_sys_f() -> Array[Int32] {
  // 0↔1、2↔3（成對互換）
  [1, 0, 3, 2]
}

///|
fn swap_sys_obs() -> Array[Int32] {
  [0, 0, 1, 1]
}

///|
test "T5-bisim-1 最大互模擬為等價關係" {
  close5(
    @ops.bisim_equivalence_residual(swap_sys_f(), swap_sys_obs(), 4),
    0.0,
    1.0e-12,
  )
}

///|
test "T5-bisim-2 商映射為半共軛 h∘f = g∘h" {
  close5(
    @ops.quotient_semiconjugacy_residual(swap_sys_f(), swap_sys_obs(), 4),
    0.0,
    1.0e-12,
  )
}

// —— 隨機動力系統 ——

///|
test "T5-sds-1 Chapman–Kolmogorov P^k·P^m = P^{k+m}" {
  let p = @ops.ergodic_kernel2(0.3)
  close5(@ops.chapman_kolmogorov_residual(p, 2, 3), 0.0, 1.0e-12)
  close5(@ops.chapman_kolmogorov_residual(p, 1, 4), 0.0, 1.0e-12)
}

///|
test "T5-sds-2 不動分佈：邊緣收斂 + 兩初值同極限" {
  let p = @ops.ergodic_kernel2(0.3)
  let pi1 = [1.0, 0.0]
  let pi2 = [0.0, 1.0]
  close5(@ops.stationary_residual(pi1, p, 50), 0.0, 1.0e-9)
  close5(@ops.ergodic_convergence_residual(pi1, pi2, p, 50), 0.0, 1.0e-9)
}

// —— 行為函子 ——

///|
fn lin1() -> @ops.OpenSys {
  @ops.OpenSys(ns=1, ni=1, no=1, a=[0.5], b=[1.0], c=[1.0], d=[0.0])
}

///|
fn lin2() -> @ops.OpenSys {
  @ops.OpenSys(ns=1, ni=1, no=1, a=[0.3], b=[1.0], c=[1.0], d=[0.2])
}

///|
fn inputs3() -> Array[Array[Double]] {
  [[1.0], [0.0], [0.5]]
}

///|
test "T5-behav-1 恆等系統行為 = 恆等流" {
  close5(
    @ops.behavior_identity_residual(2, [[1.0, 0.0], [0.0, 1.0], [0.5, 0.5]]),
    0.0,
    1.0e-12,
  )
}

///|
test "T5-behav-2 串聯行為複合 B(s₂∘s₁) = B(s₂)∘B(s₁)" {
  close5(
    @ops.behavior_series_residual(lin1(), lin2(), [1.0], [0.0], inputs3()),
    0.0,
    1.0e-12,
  )
}

///|
test "T5-behav-3 共軛不變：座標變換下行為相同" {
  let s = @ops.OpenSys(
    ns=2,
    ni=1,
    no=1,
    a=[0.9, 0.1, 0.0, 0.5],
    b=[1.0, 0.5],
    c=[1.0, 0.0],
    d=[0.0],
  )
  close5(
    @ops.behavior_conjugacy_residual(s, [2.0, 3.0], inputs3()),
    0.0,
    1.0e-12,
  )
}

///|
test "回歸：ops 差量度遇 NaN 須傳播；零縮放共軛不得回報 0" {
  let nan = 0.0 / 0.0
  assert_true(@edsl_low.vec_max_diff([nan, 1.0], [0.0, 1.0]).is_nan())
  assert_true(@ops.stream_max_diff([[nan]], [[0.0]]).is_nan())
  let s = @ops.OpenSys(
    ns=2,
    ni=1,
    no=1,
    a=[0.9, 0.1, 0.0, 0.5],
    b=[1.0, 0.5],
    c=[1.0, 0.0],
    d=[0.0],
  )
  let r = @ops.behavior_conjugacy_residual(s, [0.0, 3.0], inputs3())
  assert_false(r <= 1.0e-9, msg="S 不可逆")
}
