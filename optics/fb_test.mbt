// 動態系統反饋（T2-fb-1..3）

///|
fn fb_loop() -> @optics.FeedbackLoop {
  let mu = @markov.mk_dist(4, fn(x) { [0.25, 0.25, 0.25, 0.25][x] })
  let o = @markov.random_kernel(4, 3, 371)
  let d = @optics.mk_exact(mu, o)
  let q = @markov.mk_dist(4, fn(x) { [0.7, 0.1, 0.1, 0.1][x] })
  @optics.mk_feedback(d, q)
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

// 動態透鏡 / 開放系統（T2-dy-1..4）

///|
fn dyn_sys(noisy : Bool) -> @optics.DynLens {
  // 狀態 4 = 2×2、觀測 = 第二分量 (s%2)、next 恆等
  let o = if noisy {
    @markov.random_kernel(4, 2, 381)
  } else {
    @markov.mk_det(2, [0, 1, 0, 1])
  }
  // 合法 put：put((q, r), a′) = (q, a′) —— 保留商坐標、覆寫觀測位
  // 行 r = s*2 + a′：目標 c = (s/2)*2 + a′
  let put = @markov.mk_kernel(4 * 2, 4, fn(r, c) {
    if c == r / 2 / 2 * 2 + r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let step = @markov.mk_det(4, [0, 1, 2, 3])
  @optics.mk_dyn(4, 2, 4, o, put, step)
}

///|
test "T2-dy-1 動態透鏡三律（確定觀測下合法）" {
  let l = dyn_sys(false)
  check_close2(@optics.dyn_law_getput(l), 0.0, 1.0e-9)
  check_close2(@optics.dyn_law_putget(l), 0.0, 1.0e-9)
  check_close2(@optics.dyn_law_putput(l), 0.0, 1.0e-9)
  // 噪聲觀測破壞 PutGet（obs∘put ≠ π）：put定狀態 0/1，obs 行不全匹配
  let ln = dyn_sys(true)
  assert_true(
    @optics.dyn_law_putget(ln) > 1.0e-3,
    msg="噪聲下 PutGet 一般不成立",
  )
}

///|
test "T2-dy-2/4 雙模擬：不動點與深度軌跡不變量" {
  // 兩系統同構（相同 o/put/step）⇒ 全域雙模擬、軌跡零失配
  let l = dyn_sys(false)
  let g = dyn_sys(false)
  let p = @optics.dyn_bisim(l, g)
  let n = l.x
  let mut diag_ok = true
  for s in 0..<n {
    if p[s * n + s] != 1 {
      diag_ok = false
    }
  }
  assert_true(diag_ok, msg="同構系統：對角雙模擬（自反）")
  check_close2(@optics.dyn_trace_residual(l, g, 3), 0.0, 1.0e-12)
  // 異構系統：軌跡不變量見證雙模擬的必要性
  let g2 = @optics.mk_dyn(
    4,
    2,
    4,
    @markov.mk_det(2, [1, 0, 1, 0]),
    l.put,
    l.step,
  )
  let p2 = @optics.dyn_bisim(l, g2)
  let mut any = false
  for v in p2 {
    if v == 1 {
      any = true
    }
  }
  // 對角狀態對仍可雙模擬（put 相同），但軌跡比對若配對成立應零失配
  if any {
    check_close2(@optics.dyn_trace_residual(l, g2, 2), 0.0, 1.0e-12)
  }
}

///|
test "T2-dy-3 重新打開：標籤化狀態三律保持" {
  let l = dyn_sys(false)
  check_close2(@optics.dyn_reopen_law_max(l), 0.0, 1.0e-9)
  // 對照：原系統律亦為 0
  check_close2(@optics.dyn_law_max(l), 0.0, 1.0e-9)
}
