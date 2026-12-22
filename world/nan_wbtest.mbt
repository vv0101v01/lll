///|
test "ln_safe：NaN 傳播（不得回 −690）" {
  assert_true(ln_safe(0.0 / 0.0).is_nan())
  assert_true(ln_safe(0.0) == -690.0)
}

///|
test "efe_universe：θ 含 NaN 時模糊度項傳播 NaN（不得靜默丟棄）" {
  let th = Array::make(DIM, 0.0)
  th[0] = 0.0 / 0.0
  let esrc = Array::make(KMAX, -1)
  let emode = Array::make(KMAX, 0)
  let cnt = Array::make(1 << 4, 1.0)
  let (masks, gs) = efe_universe(th, esrc, emode, cnt, 4)
  assert_true(gs.length() > 0)
  for i in 0..<gs.length() {
    assert_true(gs[i].is_nan(), msg="mask=\{masks[i]} G=\{gs[i]}")
  }
}
