// 接口全線零拷貝契約（T-zc-5）：五範疇 release↔glue 共享同一緩衝

///|
test "T-zc-5 五範疇接口零拷貝：release → glue 共享物理緩衝" {
  // cat1：Kernel 往返
  let k = @markov.random_kernel(3, 4, 901)
  let e1 = @edsl_low.iface_release(k)
  assert_true(physical_equal(e1.values, k.buf), msg="cat1 release 共享")
  assert_true(
    physical_equal(@edsl_low.iface_glue(e1).buf, k.buf),
    msg="cat1 glue 共享",
  )
  assert_true(@edsl_low.zshare_witness(e1), msg="cat1 zshare")
  // 帶 offset 視圖：切片核共享同一緩衝，off 正確傳遞
  let s = @edsl_low.zslide(k, 1, 1, 2, 2)
  let es = @edsl_low.iface_release(s)
  assert_eq(es.off, s.off)
  let ks = @edsl_low.iface_glue(es)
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

///|
test "回歸：步長視圖（轉置）經接口出入向往返保值" {
  let k = @markov.Kernel::flat(rows=2, cols=3, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
  let t = @edsl_low.strided_to_kernel(
    @edsl_low.strided_transpose(@edsl_low.strided_of_kernel(k)),
  )
  let back = @edsl_low.iface_glue(@edsl_low.iface_release(t))
  assert_eq(back.rows, 3)
  assert_eq(back.cols, 2)
  assert_true(@markov.max_diff(back, t) <= 0.0)
  // 切片視圖：仍零拷貝，且全部元素正確（不只 (0,0)）
  let big = @markov.random_kernel(3, 4, 901)
  let s = @edsl_low.zslide(big, 1, 1, 2, 2)
  let es = @edsl_low.iface_release(s)
  assert_true(physical_equal(es.values, big.buf))
  assert_true(@markov.max_diff(@edsl_low.iface_glue(es), s) <= 0.0)
  assert_true(@edsl_low.zshare_witness(es))
  let (rows, cols, buf, off) = es.dense()
  assert_eq((rows, cols, off), (2, 2, 0))
  let c = @markov.Kernel::flat(rows~, cols~, buf)
  assert_true(@markov.max_diff(c, s) <= 0.0)
}
