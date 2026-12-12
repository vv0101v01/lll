// zero-copy 定理（T-zc-1..3）

///|
test "T-zc-1 視圖別名：經視圖寫入立即可見於原核" {
  let k = @markov.random_kernel(3, 4, 171)
  let v = @markov.view(k, 1)
  @markov.zset(v, 0, 0.123)
  check_close(@markov.at(k, 1, 0), 0.123, 1.0e-15)
  // 子視圖共享
  let sub = @markov.zsub(v, 1, 2, 1)
  @markov.zset(sub, 0, 0.456)
  check_close(@markov.at(k, 1, 1), 0.456, 1.0e-15)
}

///|
test "T-zc-2 compose_into：回傳同一緩衝且等值於 compose" {
  let f = @markov.random_kernel(3, 2, 172)
  let g = @markov.random_kernel(2, 4, 173)
  let out = Array::make(12, 0.0)
  let r = @markov.compose_into(out, g, f)
  assert_true(physical_equal(r, out), msg="回傳同一緩衝（零分配）")
  check_kernel(@markov.mk_flat(3, 4, r), @markov.compose(g, f), 1.0e-12)
  // 就地轉置（f : 3×2 → 6 元）
  let t = Array::make(6, 0.0)
  let rt = @markov.transpose_into(t, f)
  assert_true(physical_equal(rt, t), msg="轉置回傳同一緩衝")
  check_kernel(@markov.mk_flat(2, 3, rt), @markov.transpose(f), 1.0e-12)
}

///|
test "T-zc-3 mk_flat 與列視圖共享底層 Array" {
  let buf = Array::make(6, 0.5)
  let k = @markov.mk_flat(2, 3, buf)
  assert_true(physical_equal(k.buf, buf), msg="mk_flat 不複製緩衝")
  let v = @markov.zrow(k, 0)
  assert_true(physical_equal(v.buf, buf), msg="列視圖共享緩衝")
  @markov.zset(v, 2, 0.999)
  check_close(buf[2], 0.999, 1.0e-15)
}
