// 範疇4 黑盒輔助

///|
fn close4(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() < eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

// —— 預層與限制映射（T4-res-1）+ 序（T4-poset-1）——

///|
test "T4-poset-1 子集格合法；單調映射判定" {
  let p = @sheaf.subset_poset(3)
  assert_true(p.n == 8, msg="2^3 物件")
  // 恆等映射單調
  let id = [0, 1, 2, 3, 4, 5, 6, 7]
  assert_true(@sheaf.is_monotone(p, p, id), msg="id 單調")
  // 非單調：翻轉
  let bad = [7, 1, 2, 3, 4, 5, 6, 0]
  assert_true(!@sheaf.is_monotone(p, p, bad), msg="非單調")
}

///|
test "T4-res-1 限制函子性：M_ii = I、M_ik = M_ij∘M_jk" {
  // 三物件鏈 0 ≤ 1 ≤ 2；限制 = 逐步縮放
  let le = [true, true, true, false, true, true, false, false, true]
  let pos = @sheaf.Poset(n=3, le)
  let m = 2
  // M_00 = M_11 = M_22 = I；M_01 = A、M_12 = B、M_00? M_02 = A∘B
  let id2 = [1.0, 0.0, 0.0, 1.0]
  let a = [1.0, 0.5, 0.0, 1.0]
  let b = [2.0, 0.0, 1.0, 1.0]
  // M_ij（i≤j）：0≤1→A、1≤2→B、0≤2→A∘B
  let ab = [
    1.0 * 2.0 + 0.5 * 1.0,
    1.0 * 0.0 + 0.5 * 1.0,
    0.0 * 2.0 + 1.0 * 1.0,
    0.0 * 0.0 + 1.0 * 1.0,
  ]
  let slots = [
    id2,
    a,
    ab, // 行 0：0≤0,0≤1,0≤2
    Array::make(0, 0.0),
    id2,
    b, // 行 1
    Array::make(0, 0.0),
    Array::make(0, 0.0),
    id2, // 行 2
  ]
  let f = @sheaf.RestrictionSystem(pos, m~, slots)
  close4(@sheaf.functorial_residual(f), 0.0, 1.0e-12)
  // 施加限制
  let s = [3.0, 4.0]
  let r01 = @sheaf.restrict_sec(f, 0, 1, s)
  close4(r01[0], 3.0 + 0.5 * 4.0, 1.0e-12)
  close4(r01[1], 4.0, 1.0e-12)
}

///|
test "T4-fn-1 函式層限制：結合 + 恆等" {
  let mu = 0b1111
  let mv = 0b0111
  let mw = 0b0011
  let v = [1.0, 2.0, 3.0, 4.0]
  let left = @sheaf.fn_restrict(@sheaf.fn_restrict(v, mu, mv), mv, mw)
  let right = @sheaf.fn_restrict(v, mu, mw)
  assert_true(@sheaf.fn_eq(left, right), msg="限制結合")
  assert_true(
    @sheaf.fn_eq(@sheaf.fn_restrict(v, mu, mu), v),
    msg="恆等限制",
  )
  assert_true(@sheaf.fn_valid(v, mu), msg="合法截面")
}

// —— 景與格羅滕迪克拓撲（T4-site-1）——

///|
test "T4-site-1 子集格聯集覆蓋拓撲滿足 J1∧J2∧J3" {
  let s = @sheaf.subset_coverage(3)
  assert_true(@sheaf.j_axioms(s), msg="J 公理")
  assert_true(@sheaf.j1_maximal(s), msg="J1")
  assert_true(@sheaf.j2_stability(s), msg="J2")
}
