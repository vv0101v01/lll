// 接口全線零拷貝契約（T-zc-5）：五範疇 release↔glue 共享同一緩衝

///|
test "T-zc-5 五範疇接口零拷貝：release → glue 共享物理緩衝" {
  // cat1：Kernel 往返
  let k = @markov.random_kernel(3, 4, 901)
  let e1 = @markov.iface_release(k)
  assert_true(physical_equal(e1.values, k.buf), msg="cat1 release 共享")
  assert_true(
    physical_equal(@markov.iface_glue(e1).buf, k.buf),
    msg="cat1 glue 共享",
  )
  assert_true(@markov.zshare(e1), msg="cat1 zshare")
  // 帶 offset 視圖：切片核共享同一緩衝，off 正確傳遞
  let s = @markov.zslide(k, 1, 1, 2, 2)
  let es = @markov.iface_release(s)
  assert_eq(es.off, s.off)
  let ks = @markov.iface_glue(es)
  assert_eq(ks.off, s.off)
  assert_true(
    (@markov.at(ks, 0, 0) - @markov.at(k, 1, 1)).abs() < 1.0e-15,
    msg="子視圖值正確",
  )
  // 別名語意：經 ks 寫入（透過底層）可見於原核
  ks.buf[ks.off] = 0.777
  assert_true(
    (@markov.at(k, 1, 1) - 0.777).abs() < 1.0e-15,
    msg="寫入別名可見",
  )
}
