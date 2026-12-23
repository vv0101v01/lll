// 動態系統反饋（T2-fb-1..3）

///|
fn fb_loop() -> @optics.FeedbackLoop {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.25, 0.25, 0.25, 0.25][x] })
  let o = @markov.random_kernel(4, 3, 371)
  let d = @optics.ExactBayes(prior=mu, likelihood=o)
  let q = @markov.Kernel::dist(4, fn(x) { [0.7, 0.1, 0.1, 0.1][x] })
  @optics.FeedbackLoop(d, guess=q)
}

///|
test "T2-fb-1 τ=1 橋接 = 精確後驗（與 T2-ex 閉環）" {
  let l = fb_loop()
  for y in 0..<l.d.y {
    check_close2(@optics.fb_bridge_residual(l, y), 0.0, 1.0e-9)
  }
}

///|
test "T2-fb-2 橋恆等式：E_y[KL(p‖q)] = H(X|Y) + H(μ) + KL(μ‖q)" {
  let l = fb_loop()
  check_close2(@optics.fb_bridge_lhs(l), @optics.fb_bridge_rhs(l), 1.0e-9)
}

///|
test "T2-fb-3 τ↑1 拉回誤差 → 0（橋接收斂精確後驗）" {
  let l = fb_loop()
  let e0 = @optics.fb_pullback_residual(l, 0.0, 0) // τ=0：橋 = q
  let e9 = @optics.fb_pullback_residual(l, 0.9, 0)
  let e99 = @optics.fb_pullback_residual(l, 0.99, 0)
  let e1 = @optics.fb_pullback_residual(l, 1.0, 0) // τ=1：橋 = 後驗（精確）
  check_close2(e1, 0.0, 1.0e-9)
  assert_true(e0 > 1.0e-2, msg="τ=0 橋 = q 與後驗有距")
  assert_true(e9 < e0 && e99 < e9, msg="τ↑1 誤差單調下降")
  assert_true(e99 < 1.0e-2, msg="τ 逼近 1 收斂")
}

///|
test "T2-fb 回歸：似然含 NaN 時橋恆等兩側皆為 NaN（不得略過該項）" {
  let mu = @markov.Kernel::flat(rows=1, cols=2, [0.5, 0.5])
  let o = @markov.Kernel::flat(rows=2, cols=2, [0.0 / 0.0, 1.0, 0.5, 0.5])
  let q = @markov.Kernel::flat(rows=1, cols=2, [0.5, 0.5])
  let l = @optics.FeedbackLoop(
    @optics.ExactBayes(prior=mu, likelihood=o),
    guess=q,
  )
  assert_true(@optics.fb_bridge_lhs(l).is_nan(), msg="lhs")
  assert_true(@optics.fb_bridge_rhs(l).is_nan(), msg="rhs")
}

///|
test "T2-fb-4/5/6 三空間特化：邊緣投影冪等、塔推前三恆等、橋參數同值" {
  assert_true(@optics.fb_orth_check(), msg="fb_orth 正交")
  assert_true(@optics.fb_dual_check(), msg="fb_dual 對偶")
  assert_true(@optics.fb_quot_check(), msg="fb_quot 商")
}
