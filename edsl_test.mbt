// eDSL 14 種語法全數可用（冒煙 + 各自核心斷言）

///|
test "eDSL 高階邏輯語法 1-6：dagger/dis/ae/glue/query/order" {
  let f = @markov.random_kernel(2, 3, 181)
  let mu = @markov.mk_dist(2, fn(x) { [0.4, 0.6][x] })
  // 1 dagger
  let d = @markov.dagger(f, mu)
  assert_true(@markov.is_stochastic(d), msg="dagger")
  // 2 dis
  let dis = @markov.dis(@markov.random_kernel(2, 6, 182), 3)
  assert_true(@markov.is_stochastic(dis.given), msg="dis")
  // 3 ae
  assert_true(@markov.ae(f, f, mu), msg="ae")
  // 4 glue
  let jg = @markov.glue(
    @markov.mk_dist(2, fn(a) { [0.5, 0.5][a] }),
    1,
    @markov.idn(2),
    2,
    @markov.idn(2),
    4,
  )
  assert_true(@markov.is_stochastic(jg), msg="glue")
  // 5 query
  let dag = @markov.mk_dag(3, [(0, 1), (1, 2)])
  assert_true(@markov.query(dag, 0, 2, 1 << 1), msg="query d-sep")
  // 6 order
  let e_useless = @markov.mk_kernel(2, 2, fn(_, _) { 0.5 })
  let found = match @markov.order(e_useless, @markov.idn(2)) {
    Some(_) => true
    None => false
  }
  assert_true(found, msg="useless ⪯ identity")
}

///|
test "eDSL 高階邏輯語法 7-12：indep/lift/fiberwise/lens/evolve/det" {
  let mu = @markov.mk_dist(2, fn(x) { [0.3, 0.7][x] })
  // 7 indep
  assert_true(@markov.is_stochastic(@markov.indep(mu, mu)), msg="indep")
  // 8 lift
  let f = @markov.random_kernel(2, 3, 183)
  assert_true(@markov.is_stochastic(@markov.lift(f, mu)), msg="lift")
  // 9 fiberwise
  let fm = @markov.FiberMap::{ ks: [f], }
  let gm = @markov.FiberMap::{ ks: [@markov.random_kernel(3, 2, 184)], }
  let fg = @markov.fiberwise(fm, gm)
  assert_true(fg.ks.length() == 1, msg="fiberwise")
  // 10 lens
  let pl = @markov.projection_lens(3, 2)
  let l = @markov.lens(6, 3, pl.get, pl.put)
  check_close(@markov.law_lens_getput(l), 0.0, 1.0e-9)
  // 11 evolve
  let ev = @markov.evolve(@markov.random_kernel(2, 4, 185), 2, 3)
  assert_true(@markov.is_stochastic(ev), msg="evolve")
  // 12 det
  assert_true(@markov.is_deterministic(@markov.det(2, [0, 1, 1])), msg="det")
}

///|
test "eDSL 底層加速語法 13-14：rewrite/view" {
  let e = @markov.EComp(
    @markov.EId(3),
    @markov.EAtom(@markov.random_kernel(3, 2, 186)),
  )
  let eo = @markov.rewrite(e)
  check_kernel(@markov.eval(eo), @markov.eval(e), 1.0e-12)
  assert_true(@markov.expr_size(eo) == 1, msg="rewrite 消除單位")
  let v = @markov.view(@markov.random_kernel(2, 5, 187), 1)
  assert_true(v.len == 5, msg="view 行長度")
}
