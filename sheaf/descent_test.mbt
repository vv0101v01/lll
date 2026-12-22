// 層條件 / 下降、莖與芽、層化函子

// —— 下降（T4-descent-1a/1b）——

///|
test "T4-descent-1a 函式層：相容截面唯一黏合" {
  let mu = 0b0111 // {0,1,2}
  let mv = 0b1110 // {1,2,3}
  let su = [1.0, 2.0, 3.0, 0.0]
  let sv = [0.0, 2.0, 3.0, 4.0] // 交集 {1,2} 一致
  let (g, ok) = @sheaf.fn_glue(su, mu, sv, mv)
  assert_true(ok, msg="相容")
  assert_true(@sheaf.fn_glue_unique(su, mu, sv, mv), msg="唯一")
  assert_true(@sheaf.fn_eq(g, [1.0, 2.0, 3.0, 4.0]), msg="黏合值")
  // 不相容 → 無黏合
  let sv2 = [0.0, 9.0, 3.0, 4.0]
  let (_, ok2) = @sheaf.fn_glue(su, mu, sv2, mv)
  assert_true(!ok2, msg="不相容")
}

///|
test "T4-descent-1b 分佈預層：存在（glue2）但不唯一（奇偶見證）" {
  assert_true(@sheaf.parity_witness(), msg="奇偶：同邊緣、異聯合")
  assert_true(@sheaf.joint_from_pair_marginals(), msg="glue2 存在性")
}

// —— 莖與芽（T4-germ-1a/1b）——

///|
test "T4-germ-1a 限制保芽" {
  let v = [1.0, 2.0, 3.0, 4.0]
  let mu = 0b1111
  let mv = 0b0111
  close4(@sheaf.germ_restrict_residual(v, mu, mv), 0.0, 1.0e-12)
}

///|
test "T4-germ-1b 芽決定截面（函式層）；分佈預層反例" {
  let mu = 0b0111
  let v1 = [1.0, 2.0, 3.0, 0.0]
  assert_true(@sheaf.germs_determine(v1, v1, mu), msg="自反")
  let v3 = [1.0, 2.0, 3.0, 0.0]
  assert_true(@sheaf.germs_determine(v1, v3, mu), msg="全芽同 ⇒ 相等")
  let v4 = [1.0, 2.0, 9.0, 0.0]
  assert_true(!@sheaf.germs_determine(v1, v4, mu), msg="芽異 ⇒ 相異")
  // 分佈預層：單點芽全同而聯合相異
  assert_true(@sheaf.germ_presheaf_failure(), msg="非層見證")
}

// —— 層化函子（T4-sheaf-1a/1b）——

///|
test "T4-sheaf-1a 常數預層非層（空交覆蓋見證）" {
  assert_true(@sheaf.const_presheaf_failure(), msg="存在性失敗")
}

///|
test "T4-sheaf-1b 層化 = 函式層：可黏合唯一 + 單位自然" {
  let n = 3
  assert_true(
    @sheaf.sheafify_glue_ok(2.5, 0b011, 0b110, n),
    msg="F⁺ 層條件",
  )
  close4(@sheaf.sheafify_unit_natural(2.5, 0b111, 0b011, n), 0.0, 1.0e-12)
}

///|
test "回歸：截面比較與殘差遇 NaN 不得視為相等" {
  let nan = 0.0 / 0.0
  assert_false(@sheaf.fn_eq([nan], [1.0]))
  assert_false(@sheaf.fn_valid([1.0, nan], 0b01))
  assert_true(
    @sheaf.germ_restrict_residual([nan, 1.0, 2.0], 0b111, 0b011).is_nan(),
  )
}

///|
test "回歸：長度 31 之截面可限制與黏合（1 << 31 溢位）" {
  let v = Array::makei(31, fn(i) { i.to_double() })
  let w = @sheaf.fn_restrict(v, 0x7fffffff, 0x40000001)
  assert_eq(w[0], 0.0)
  assert_eq(w[30], 30.0)
  assert_eq(w[1], 0.0)
  let (g, ok) = @sheaf.fn_glue(w, 0x40000001, w, 0x1)
  assert_true(ok)
  assert_eq(g[30], 30.0)
  let (_, bad) = @sheaf.fn_glue([1.0, 0.0 / 0.0], 0b11, [1.0, 2.0], 0b10)
  assert_false(bad, msg="NaN 不相容")
}
