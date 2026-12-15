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

///|
test "eDSL 高階 15-17：reblanket / migrate / twin（第二輪擴充）" {
  // 15 reblanket：增邊 2→3 後，節點 2 之毯含子 3
  let dag = @markov.mk_dag(4, [(0, 2), (0, 1), (1, 2)])
  let nb = @markov.reblanket(dag, true, 2, 3, 2)
  assert_true(((nb >> 3) & 1) == 1, msg="新毯含子 3")
  let ob = @markov.reblanket(dag, false, 2, 3, 2)
  assert_true(((ob >> 3) & 1) == 0, msg="原毯不含 3")
  // 16 migrate：共享緩衝窗口（零拷貝）
  let k = @markov.random_kernel(3, 4, 188)
  let w = @markov.migrate(k, 1, 1, 2, 2)
  assert_true(physical_equal(w.buf, k.buf), msg="migrate 共享緩衝")
  check_close(@markov.at(w, 0, 1), @markov.at(k, 1, 2), 0.0)
  // 17 twin：二元鏈上之孿生聯合為分佈
  let g = @markov.mk_dag(1, [])
  let c = @markov.mk_kernel(1, 2, fn(_, v) { if v == 1 { 0.7 } else { 0.3 } })
  let tw = @markov.twin(g, [c], 1 << 0, 1)
  assert_true(@markov.is_stochastic(tw), msg="孿生聯合")
  assert_eq(tw.cols, 4)
}

///|
test "eDSL 底層 18-19：reinterpret / zshare + 總數見證（併入 21）" {
  // 18 reinterpret：2×6 → 3×4 零分配
  let k = @markov.random_kernel(2, 6, 189)
  let r = @markov.reinterpret(k, 3, 4)
  assert_true(physical_equal(r.buf, k.buf), msg="reinterpret 同緩衝")
  // 19 zshare：release→glue 全程同緩衝
  let env = @markov.iface_release(k)
  assert_true(@markov.zshare(env), msg="共享捆綁見證")
  // 總數：19 → 21（第三輪 +2 高階；見下 zdd/cfactor 測試）
  assert_eq(@markov.edsl_export(), 21)
  assert_eq(@markov.cat1_edsl_high() + @markov.cat1_edsl_low(), 21)
}

///|
test "eDSL 高階 20-21：zdd / cfactor（第三輪擴充）+ 總數見證 21" {
  // 20 zdd：{ {0}, {1}, {0,1} } → 族大小 3
  let (root, n) = @markov.zdd(3, [0b001, 0b010, 0b011])
  assert_true(root >= 2, msg="非平凡 ZDD")
  assert_eq(n, 3)
  // 21 cfactor：無混淆模型鏈式分解殘差 0
  let dag = @markov.mk_dag(2, [(0, 1)])
  let c0 = @markov.mk_kernel(1, 2, fn(_, v) { if v == 0 { 0.4 } else { 0.6 } })
  let c1 = @markov.mk_kernel(2, 2, fn(r, v) {
    let p = if r == 0 { 0.3 } else { 0.7 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let m = @markov.mk_sm(2, dag, [c0, c1])
  check_close(@markov.cfactor(m), 0.0, 1.0e-12)
  // 總數：21 = 17 高階 + 4 底層
  assert_eq(@markov.edsl_export(), 21)
  assert_eq(@markov.cat1_edsl_high() + @markov.cat1_edsl_low(), 21)
}
