// 範疇2 測試共用輔助（黑盒：僅公開 API）

///|
fn approx2(a : Double, b : Double) -> Bool {
  let d = if a > b { a - b } else { b - a }
  d < 1.0e-9
}

///|
fn check_close2(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true(
    approx2(a, b) || (a - b).abs() < eps,
    msg="expected \{a} ≈ \{b} (eps \{eps})",
  )
}

///|
fn check_kernel2(
  a : @markov.Kernel,
  b : @markov.Kernel,
  eps : Double,
) -> Unit raise {
  assert_true(
    @markov.max_diff(a, b) < eps,
    msg="kernel maxdiff \{@markov.max_diff(a, b)} ≥ \{eps}",
  )
}

// —— 作用範疇（T2-ac-1..2）——

///|
test "T2-ac-1 等變態射：共軛構造為真、隨機態射為假（反例見證）" {
  let sigma = @markov.random_kernel(3, 3, 301)
  let p = @markov.mk_det(3, [2, 0, 1]) // 置換
  let tau = @optics.conjugate_action(sigma, p)
  assert_true(@optics.is_action_hom(p, sigma, tau), msg="共軛 p 等變")
  // 隨機 f 幾乎必然非等變（機率法反例）
  let f = @markov.random_kernel(3, 3, 302)
  assert_true(!@optics.is_action_hom(f, sigma, tau), msg="隨機 f 非等變")
}

///|
test "T2-ac-2 迭代交換：f∘σⁿ = τⁿ∘f（n = 0..8）" {
  let sigma = @markov.random_kernel(3, 3, 303)
  let p = @markov.mk_det(3, [1, 2, 0])
  let tau = @optics.conjugate_action(sigma, p)
  for n in 0..<=8 {
    check_close2(@optics.action_iter_residual(p, sigma, tau, n), 0.0, 1.0e-9)
  }
}

// —— 參數化雙範疇 / 重參數化 2-態射（T2-pd-1..3）——

///|
test "T2-pd-1 恆等 2-態射" {
  let f = @optics.mk_param1(2, 3, 2, @markov.random_kernel(4, 6, 311))
  assert_true(@optics.repar2(@markov.idn(2), f, f), msg="id_P 是 2-態射")
  check_close2(@optics.repar2_residual(@markov.idn(2), f, f), 0.0, 1.0e-9)
}

///|
test "T2-pd-2 重參數化：共軛方塊成立；2-態射垂直合成封閉" {
  let f = @optics.mk_param1(2, 2, 2, @markov.random_kernel(4, 4, 312))
  let v = @markov.mk_det(2, [1, 0]) // P 上的置換
  let g = @optics.repar1_via(v, f)
  assert_true(@optics.repar2(v, f, g), msg="共軛方塊交換")
  // 垂直黏合：w : g⇒h，則 w∘v : f⇒h
  let w = @markov.mk_det(2, [0, 1]) // 另一置換（Q 上）
  let h = @optics.repar1_via(w, g)
  assert_true(@optics.repar2(w, g, h), msg="第二個 2-態射")
  assert_true(
    @optics.repar2(@markov.compose(w, v), f, h),
    msg="2-態射垂直合成封閉",
  )
}

///|
test "T2-pd-3 見證性：非交換方塊被殘差檢出" {
  let f = @optics.mk_param1(2, 2, 2, @markov.random_kernel(4, 4, 313))
  let g = @optics.mk_param1(2, 2, 2, @markov.random_kernel(4, 4, 314)) // 獨立隨機
  let v = @markov.mk_det(2, [1, 0])
  assert_true(!@optics.repar2(v, f, g), msg="隨機方塊不交換")
  assert_true(@optics.repar2_residual(v, f, g) > 1.0e-6, msg="殘差為正")
}

// —— 單態/雙向光學（T2-op-1..3）——

///|
test "T2-op-1 單態光學合成結合（函子性）" {
  let p = @optics.mk_mono(4, 2, @markov.random_kernel(4, 2, 321))
  let q = @optics.mk_mono(2, 3, @markov.random_kernel(2, 3, 322))
  let r = @optics.mk_mono(3, 2, @markov.random_kernel(3, 2, 323))
  let lhs = @optics.comp_mono(@optics.comp_mono(p, q), r)
  let rhs = @optics.comp_mono(p, @optics.comp_mono(q, r))
  check_kernel2(lhs.get, rhs.get, 1.0e-12)
  assert_true(lhs.s == rhs.s && lhs.a == rhs.a, msg="形狀一致")
}

///|
test "T2-op-2 雙向光學合成封閉：合法 ⇒ 合法" {
  // l1 : 6→3（典範投影，get 確定）；l2 : 3→3（覆寫式 put，合法）
  let l1 = @markov.projection_lens(3, 2)
  let put2 = @markov.mk_kernel(3 * 3, 3, fn(r, c) {
    if c == r % 3 {
      1.0
    } else {
      0.0
    }
  })
  let l2 = @markov.mk_lens(3, 3, @markov.idn(3), put2)
  assert_true(@optics.lens_law_max(l1) < 1.0e-9, msg="l1 合法")
  assert_true(@optics.lens_law_max(l2) < 1.0e-9, msg="l2 合法")
  let c12 = @optics.comp_lens(l1, l2)
  check_close2(@optics.lens_law_max(c12), 0.0, 1.0e-9)
  // 再與第三個合成：l13 = 典範投影（a=2，get 確定非單射），l3 : 2→2
  let put3 = @markov.mk_kernel(2 * 2, 2, fn(r, c) {
    if c == r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let l3 = @markov.mk_lens(2, 2, @markov.idn(2), put3)
  assert_true(@optics.lens_law_max(l3) < 1.0e-9, msg="l3 合法")
  let l13 = @markov.projection_lens(2, 3) // s=6, a=2
  assert_true(@optics.lens_law_max(l13) < 1.0e-9, msg="l13 合法")
  let c = @optics.comp_lens(l13, l3)
  check_close2(@optics.lens_law_max(c), 0.0, 1.0e-9)
}

///|
test "T2-op-3 忘卻函子：mono_of 保 get 與合成" {
  let l1 = @markov.projection_lens(2, 3)
  let m1 = @optics.mono_of(l1)
  check_kernel2(m1.get, l1.get, 1.0e-12)
  // mono 合成與 lens 合成一致（在 get 上）
  let put2 = @markov.mk_kernel(2 * 2, 2, fn(r, c) {
    if c == r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let l2 = @markov.mk_lens(2, 2, @markov.idn(2), put2)
  let m2 = @optics.mono_of(l2)
  let mm = @optics.comp_mono(m1, m2) // l1.a = 2 = l2.s ✓
  let lc = @optics.comp_lens(l1, l2)
  check_kernel2(mm.get, lc.get, 1.0e-12)
}
