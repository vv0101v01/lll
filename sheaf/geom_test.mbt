// 幾何態射：拉回與前推

///|
test "T4-geo-pull-1 拉回自然性：i* 與限制交換" {
  let a = 0b0111 // A = {0,1,2}
  let u = 0b0011 // U ⊆ A
  let w = 0b0001 // W ⊆ U
  let s = [1.0, 2.0, 0.0, 0.0] // 支撐於 U ⊆ A（拉回入參為 U 上截面）
  close4(@sheaf.pullback_natural_residual(s, a, u, w), 0.0, 1.0e-12)
}

///|
test "T4-geo-push-1 前推餘單位恆等 + 單位自然" {
  let a = 0b0111
  let t = [5.0, 6.0, 7.0, 0.0] // A 上截面
  assert_true(@sheaf.counit_identity(t, a), msg="ε = id")
  let s = [1.0, 2.0, 3.0, 4.0] // V = 全域
  let v = 0b1111
  let vp = 0b0111
  close4(@sheaf.unit_natural_residual(s, a, v, vp), 0.0, 1.0e-12)
}
