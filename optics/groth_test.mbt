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
