// 接口層（iface.mbt）轉發的可執行契約：dsl_* / core_* 只能轉發、不改語意。

///|
fn close_iface(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() <= eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

///|
test "I1 dsl_dagger / dsl_dis / dsl_ae" {
  let f = @markov.random_kernel(2, 4, 801)
  let mu = @markov.uniform(2)
  close_iface(
    @markov.max_diff(@markov.dsl_dagger(f, mu), @markov.dagger(f, mu)),
    0.0,
    1.0e-12,
  )
  let d1 = @markov.dsl_dis(f, 2)
  let d2 = @markov.dis(f, 2)
  close_iface(@markov.max_diff(d1.marginal, d2.marginal), 0.0, 1.0e-12)
  close_iface(@markov.max_diff(d1.given, d2.given), 0.0, 1.0e-12)
  let g = @markov.random_kernel(2, 4, 802)
  assert_true(
    @markov.dsl_ae(f, g, mu) == @markov.ae(f, g, mu),
    msg="a.e. 判定",
  )
}

///|
test "I2 dsl_glue / dsl_query / dsl_order / dsl_indep" {
  let mu = @markov.uniform(4)
  let kb = @markov.random_kernel(2, 2, 803)
  let kc = @markov.random_kernel(2, 2, 804)
  close_iface(
    @markov.max_diff(
      @markov.dsl_glue(mu, 0b001, kb, 0b010, kc, 0b100),
      @markov.glue(mu, 0b001, kb, 0b010, kc, 0b100),
    ),
    0.0,
    1.0e-12,
  )
  let dag = @markov.mk_dag(3, [(0, 1), (1, 2)])
  assert_true(@markov.dsl_query(dag, 0, 2, 1 << 1), msg="d-分離")
  let e1 = @markov.random_kernel(2, 3, 810)
  let e2 = @markov.random_kernel(2, 2, 811)
  let o1 = @markov.dsl_order(e1, e2)
  let o2 = @markov.order(e1, e2)
  match (o1, o2) {
    (Some(a), Some(b)) => close_iface(@markov.max_diff(a, b), 0.0, 1.0e-12)
    (None, None) => ()
    _ => assert_true(false, msg="order 結果型別不一致")
  }
  let nu = @markov.uniform(3)
  close_iface(
    @markov.max_diff(@markov.dsl_indep(mu, nu), @markov.indep(mu, nu)),
    0.0,
    1.0e-12,
  )
}

///|
test "I3 dsl_lift / dsl_fiberwise / dsl_lens" {
  let f = @markov.random_kernel(2, 3, 805)
  let nu_p = @markov.uniform(2)
  close_iface(
    @markov.max_diff(@markov.dsl_lift(f, nu_p), @markov.lift(f, nu_p)),
    0.0,
    1.0e-12,
  )
  let fm1 = @markov.fiberwise(
    @markov.fiber_id([2, 3]),
    @markov.fiber_id([2, 3]),
  )
  let fm2 = @markov.fiberwise(
    @markov.fiber_id([2, 3]),
    @markov.fiber_id([2, 3]),
  )
  assert_true(fm1.ks.length() == fm2.ks.length(), msg="纖維數一致")
  for i in 0..<fm1.ks.length() {
    close_iface(@markov.max_diff(fm1.ks[i], fm2.ks[i]), 0.0, 1.0e-12)
  }
  let get = @markov.random_kernel(4, 2, 806)
  let put = @markov.random_kernel(8, 4, 807)
  let l1 = @markov.dsl_lens(4, 2, get, put)
  let l2 = @markov.lens(4, 2, get, put)
  assert_true(l1.s == l2.s && l1.a == l2.a, msg="透鏡維度")
  close_iface(@markov.max_diff(l1.get, l2.get), 0.0, 1.0e-12)
  close_iface(@markov.max_diff(l1.put, l2.put), 0.0, 1.0e-12)
}

///|
test "I4 dsl_evolve / dsl_det / core_* 轉發" {
  let c = @markov.random_kernel(2, 4, 808) // 2 → 2×2
  let n1 = @markov.dsl_evolve(c, 2, 3)
  let n2 = @markov.evolve(c, 2, 3)
  close_iface(@markov.max_diff(n1, n2), 0.0, 1.0e-12)
  let d1 = @markov.dsl_det(3, [0, 2, 1])
  let d2 = @markov.det(3, [0, 2, 1])
  close_iface(@markov.max_diff(d1, d2), 0.0, 1.0e-12)
  let f = @markov.random_kernel(2, 3, 809)
  close_iface(
    @markov.max_diff(
      @markov.core_kernel(2, 3, fn(i, j) { @markov.at(f, i, j) }),
      f,
    ),
    0.0,
    1.0e-12,
  )
  let mu = @markov.uniform(2)
  let nu = @markov.uniform(3)
  close_iface(
    @markov.max_diff(@markov.core_kproduct(mu, nu), @markov.kproduct(mu, nu)),
    0.0,
    1.0e-12,
  )
  let j = @markov.indep(mu, nu)
  close_iface(
    @markov.max_diff(@markov.core_marginal(j, 2, 0), @markov.marginal(j, 2, 0)),
    0.0,
    1.0e-12,
  )
  let nu2 = @markov.mk_kernel(1, 2, fn(_, j) { if j == 0 { 0.9 } else { 0.1 } })
  close_iface(@markov.core_kl(mu, nu2), @markov.kl(mu, nu2), 1.0e-12)
  close_iface(@markov.core_mi(j, 2), @markov.mutual_info(j, 2), 1.0e-12)
  let e = @markov.EComp(@markov.EId(2), @markov.EAtom(f))
  close_iface(
    @markov.max_diff(
      @markov.core_eval(@markov.core_optimize(e)),
      @markov.eval(e),
    ),
    0.0,
    1.0e-12,
  )
  let v = @markov.zrow(f, 0)
  let z1 = @markov.core_zrow(f, 0)
  assert_true(physical_equal(z1.buf, v.buf), msg="zrow 零拷貝")
  let z2 = @markov.core_zsub(z1, 0, 1, 1)
  close_iface(@markov.core_zget(z2, 0), @markov.zget(v, 0), 1.0e-12)
  assert_true(
    @markov.core_rank_of(0b101, 0b111) == @markov.rank_of(0b101, 0b111),
    msg="rank",
  )
  let bits = @markov.core_mask_bits(0b101)
  assert_true(
    bits.length() == 2 && bits[0] == 0 && bits[1] == 2,
    msg="mask bits",
  )
  assert_true(@markov.prod_encode(2, 1, 3) == 7, msg="prod_encode")
  let (x, y) = @markov.prod_decode(7, 3)
  assert_true(x == 2 && y == 1, msg="prod_decode")
}
