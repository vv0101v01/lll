// 格羅滕迪克構造（T2-gr-1..3）

///|
fn groth_family_ok() -> @optics.FiberLens {
  let l0 = @markov.projection_lens(2, 3) // s=6, a=2
  let l1 = @markov.projection_lens(3, 2) // s=6, a=3
  // 值型需常值：取 a 相同的兩纖維 —— l0.a=2、l1.a=3 ✗ 改用同 a
  let put_b = @markov.mk_kernel(3 * 3, 3, fn(r, c) {
    if c == r % 3 {
      1.0
    } else {
      0.0
    }
  })
  let b0 = @markov.mk_lens(3, 3, @markov.idn(3), put_b) // 3→3 合法（置換式）
  let b1 = @markov.projection_lens(3, 1) // s=3, a=3 ✓（fst(3,1)）
  let _ = l0
  let _ = l1
  @optics.mk_fiber_lens([3, 3], [3, 3], [b0, b1])
}

///|
test "T2-gr-1 結構映射：總 get 切片 = 纖維 get" {
  let fl = groth_family_ok()
  check_close2(@optics.groth_structure_residual(fl), 0.0, 1.0e-12)
}

///|
test "T2-gr-2 恆等保持：∫(id 族) = id（總空間；值型須常值）" {
  let put_id2 = @markov.mk_kernel(2 * 2, 2, fn(r, c) {
    if c == r / 2 {
      1.0
    } else {
      0.0
    }
  })
  let id0 = @markov.mk_lens(2, 2, @markov.idn(2), put_id2)
  let id1 = @markov.mk_lens(2, 2, @markov.idn(2), put_id2)
  let ids = @optics.mk_fiber_lens([2, 2], [2, 2], [id0, id1])
  let g = @optics.groth_total(ids)
  // ∫(id族) = 標籤射影型：get[(i,s)][a'] = δ(a' = s 局部值)、put 落回同纖維局部
  let total = 4
  let exp_get = @markov.mk_kernel(total, 2, fn(r, c) {
    if c == r % 2 {
      1.0
    } else {
      0.0
    }
  })
  check_kernel2(g.get, exp_get, 1.0e-12)
  let exp_put = @markov.mk_kernel(total * 2, total, fn(r, c) {
    if c == r / 2 {
      1.0
    } else {
      0.0
    }
  })
  check_kernel2(g.put, exp_put, 1.0e-12)
}

///|
test "T2-gr-3 律保持：合法族 ⇒ 總空間合法；破壞單纖維 ⇒ 殘差為正" {
  let fl = groth_family_ok()
  let g = @optics.groth_total(fl)
  check_close2(@optics.lens_law_max(g), 0.0, 1.0e-9)
  // 破壞：put 改為錯行（非隨機、違 law）
  let bad_put = @markov.mk_kernel(3 * 3, 3, fn(r, c) {
    if c == (r / 3 + 1) % 3 {
      1.0
    } else {
      0.0
    }
  })
  let bad0 = @markov.mk_lens(3, 3, @markov.idn(3), bad_put)
  let fl_bad = @optics.mk_fiber_lens([3, 3], [3, 3], [bad0, fl.ls[1]])
  let g_bad = @optics.groth_total(fl_bad)
  assert_true(
    @optics.lens_law_max(g_bad) > 1.0e-3,
    msg="破壞纖維 → 總空間違律",
  )
}

// 精確貝氏透鏡（T2-ex-1..2）

///|
test "T2-ex-1 精確性：put(get(μ)) = μ（全概率/GetPut）" {
  let mu = @markov.mk_dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
  let o = @markov.random_kernel(3, 4, 351)
  let d = @optics.mk_exact(mu, o)
  check_close2(@optics.ex_getput_residual(d), 0.0, 1.0e-9)
}

///|
test "T2-ex-2 反證法：確定觀測 PutGet=0、噪聲觀測 PutGet>0（矛盾見證）" {
  // 確定觀測：h 為滿射
  let mu = @markov.mk_dist(4, fn(x) { [0.1, 0.2, 0.3, 0.4][x] })
  let o_det = @markov.mk_det(2, [0, 1, 0, 1])
  let d_det = @optics.mk_exact(mu, o_det)
  check_close2(@optics.ex_putget_residual(d_det), 0.0, 1.0e-9)
  // 噪聲觀測：PutGet 殘差 > 0 —— 假設 PutGet 成立 ⇒ 殘差 = 0，與計算矛盾
  let o_noisy = @markov.random_kernel(4, 2, 352)
  let d_noisy = @optics.mk_exact(mu, o_noisy)
  assert_true(
    @optics.ex_putget_residual(d_noisy) > 1.0e-3,
    msg="噪聲破壞 PutGet（反證法）",
  )
}

// 變分／近似貝氏（T2-vb-1..2）

///|
test "T2-vb-1 ELBO 落界恒等式：ln ν − ELBO = KL(p‖q) ≥ 0；q=p 等號" {
  let mu = @markov.mk_dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let o = @markov.random_kernel(3, 2, 361)
  let eb = @optics.mk_exact(mu, o)
  let p = @optics.ex_post(eb, 0)
  let q = @markov.mk_dist(3, fn(x) { [0.5, 0.25, 0.25][x] })
  let gap = @optics.elbo_gap(mu, o, 0, q)
  check_close2(gap, @optics.kl_q_post(mu, o, 0, q), 1.0e-9)
  assert_true(gap >= -1.0e-9, msg="ELBO 落界")
  // q = p：等號
  check_close2(@optics.elbo_gap(mu, o, 0, p), 0.0, 1.0e-9)
}

///|
test "T2-vb-2 機率法：真子族上存在嚴格次優 q（由投影見證）" {
  let mu = @markov.mk_dist(4, fn(x) { [0.4, 0.3, 0.2, 0.1][x] })
  let o = @markov.random_kernel(4, 2, 362)
  let eb = @optics.mk_exact(mu, o)
  let p = @optics.ex_post(eb, 1)
  // 族 Q_S：S 缺少 x=3（p 在其上有質量 ⇒ 嚴格 gap）
  let s_mask = 0b0111
  assert_true(
    @markov.at(p, 0, 3) > 1.0e-6,
    msg="後驗在 S 外有質量（隨機實例）",
  )
  let q = @optics.project_to_support(p, s_mask)
  let gap = @optics.elbo_gap(mu, o, 1, q)
  assert_true(gap > 1.0e-4, msg="存在嚴格次優 q（gap > 0 見證）")
  check_close2(gap, @optics.kl_q_post(mu, o, 1, q), 1.0e-9)
}
