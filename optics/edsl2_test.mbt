// eDSL 17 種語法 smoke（範疇2）

///|
test "T2-edsl 17 種語法全部可調用且回報正確語意" {
  // 輸入建材
  let mu = @markov.mk_dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
  let f = @markov.random_kernel(3, 4, 391)
  let o = @markov.random_kernel(3, 2, 392)
  let q = @markov.mk_dist(3, fn(x) { [0.6, 0.2, 0.2][x] })
  let l = @markov.projection_lens(2, 3)
  let l2 = @markov.mk_lens(
    2,
    2,
    @markov.idn(2),
    @markov.mk_kernel(2 * 2, 2, fn(r, c) { if c == r % 2 { 1.0 } else { 0.0 } }),
  )
  let u = @markov.mk_kernel(2, 2, fn(r, c) {
    if c == 1 - r {
      1.0
    } else {
      0.0
    }
  })
  let g = @markov.random_kernel(2, 3, 393)
  let put = @markov.mk_kernel(4 * 2, 4, fn(r, c) {
    if c == r / 2 / 2 * 2 + r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let sys = @optics.mk_dyn(
    4,
    2,
    4,
    @markov.mk_det(2, [0, 1, 0, 1]),
    put,
    @markov.mk_det(4, [0, 1, 2, 3]),
  )
  let arr = Array::make(8, 0.0)
  for i in 0..<8 {
    arr[i] = (i * 8).to_double()
  }
  // 14 高階
  check_close2(@optics.e_action(@markov.idn(3), @markov.idn(4), f), 0.0, 1.0e-9)
  let pid = @optics.param1_id(2, 2)
  assert_true(
    @optics.e_pdouble(@markov.idn(2), pid, pid) < 1.0e-9,
    msg="e_pdouble",
  )
  let p1 = @optics.e_repar2(u, 2)
  assert_true(p1.p == 2, msg="e_repar2")
  check_close2(@optics.e_optic(l, l2), 0.0, 1.0e-9)
  let seed = @optics.CoendData::{ n: 2, pts: [1, 1], edges: [], }
  let dco = @optics.CoendData::{
    n: 2,
    pts: [1, 1],
    edges: @optics.dina_pairs(seed, 0, 1, [0], [0]),
  }
  assert_true(@optics.e_coend(dco) == 1, msg="e_coend")
  assert_true(@optics.e_residual(mu, f) < 1.0e-9, msg="e_residual")
  check_close2(@optics.e_tambara(2, 3, g), 0.0, 1.0e-9)
  let fl = @optics.mk_fiber_lens([2, 2], [2, 2], [l2, l2])
  assert_true(@optics.e_six(fl) < 1.0e-9, msg="e_six")
  assert_true(
    @optics.e_groth(@optics.mk_fiber_lens([2], [2], [l2])) < 1.0e-9,
    msg="e_groth",
  )
  assert_true(@optics.e_blex(mu, o) < 1.0e-9, msg="e_blex")
  assert_true(@optics.e_bvar(mu, o, 0, q) < 1.0e-9, msg="e_bvar")
  // 合法參數化光學：get = 狀態射影、put 置換狀態位、保留參數位
  let pget = @markov.mk_kernel(4, 2, fn(r, c) {
    if c == r / 2 {
      1.0
    } else {
      0.0
    }
  })
  let pput = @markov.mk_kernel(4 * 2, 4, fn(r, c) {
    if c == r % 2 * 2 + r / 2 % 2 {
      1.0
    } else {
      0.0
    }
  })
  assert_true(
    @optics.e_popt(@optics.mk_popt(2, 2, 2, pget, pput)) < 1.0e-9,
    msg="e_popt",
  )
  assert_true(@optics.e_fb(mu, o, q) < 1.0e-9, msg="e_fb")
  check_close2(@optics.e_dyn(sys, sys, 3), 0.0, 1.0e-12)
  // 3 底層
  let (hit, miss) = @optics.e_cl(arr, 2, 2)
  assert_true(hit > 0.0 && hit + miss > 0.999, msg="e_cl")
  let out = @optics.e_dma(arr, 0, 6, Array::make(4, -1.0), 3)
  assert_true(out.length() == 6 && out[5] == arr[5], msg="e_dma")
  let buf = @optics.e_db(3)
  @optics.write_active(buf, 0, 1.5)
  @optics.swap_buf(buf)
  check_close2(buf.back[0], 1.5, 1.0e-12)
}
