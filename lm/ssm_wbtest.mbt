///|
test "norm_mu：NaN 傳播（不得當成 0 再重新歸一）" {
  let out = norm_mu([0.0 / 0.0, 1.0])
  assert_true(out[0].is_nan() && out[1].is_nan())
}
