// 範疇2 eDSL 的契約：gallery 全部成立、主張不成立的反例、建構被拒的反例，
// 以及各語法 `run` 的數值語意。

///|
fn refused(build : () -> Unit raise @markov.IllFormed) -> String {
  let mut by = ""
  build() catch {
    IllFormed(by=who, ..) => by = who
  }
  by
}

///|
fn claim(it : &@markov.Syntax) -> Bool {
  it.judge().ok
}

///|
fn swap2() -> @markov.Kernel {
  @markov.Kernel::det([1, 0], cod=2)
}

///|
test "gallery：23 種語法、名稱相異、主張全部成立" {
  let rows = @markov.audit(@optics.gallery())
  assert_eq(rows.length(), 23)
  let names : Array[String] = []
  for r in rows {
    assert_true(r.verdict.ok, msg="\{r.sign.name} 缺口 \{r.verdict.gap}")
    assert_true(r.sign.cat == Optics)
    assert_false(names.contains(r.sign.name), msg="重名 \{r.sign.name}")
    names.push(r.sign.name)
  }
  assert_eq(rows.filter(r => r.sign.tier == Low).length(), 5)
  assert_eq(names.filter(n => n.has_prefix("ntf_")).length(), 6)
}

///|
test "記號" {
  let l = @markov.projection_lens(2, 3)
  let chain : &@markov.Syntax = @optics.Optic(l).then(
    @markov.projection_lens(2, 1),
  )
  assert_eq(
    chain.text(),
    "\{(l : &@markov.Syntax).text()} ⨟ \{(@markov.projection_lens(2, 1) : &@markov.Syntax).text()}",
  )
  let r : &@markov.Syntax = @markov.Stoch(@markov.random_kernel(3, 4, 1))
    |> @optics.Residual(prior=@markov.Law::of([0.2, 0.5, 0.3]))
  assert_eq(r.text(), "Σ_y ν(y)·post_y = μ, f : 3→4")
}

///|
test "主張不成立時 judge 必須回 false" {
  let f = @markov.Stoch(@markov.random_kernel(3, 4, 391))
  let eye = @markov.Stoch(@markov.idn(3))
  let turn = @markov.Stoch(@markov.Kernel::det([1, 2, 3, 0], cod=4))
  // 只在值域旋轉，f 不等變
  assert_false(claim(f |> @optics.Action(source=eye, target=turn)))
  // 參數翻轉改變了參數化態射，恆等 2-胞腔不成立
  let from = @optics.Param1(@markov.random_kernel(4, 2, 5), p=2)
  let to = @optics.Param1(@markov.random_kernel(4, 2, 6), p=2)
  assert_false(
    claim(@optics.PDouble(cell=@markov.Stoch(@markov.idn(2)), from~, to~)),
  )
  // put 忽略寫入值，違反 PutGet
  let stuck = @markov.Lens(
    get=@markov.idn(2),
    put=@markov.Kernel::det([0, 0, 1, 1], cod=2),
  )
  assert_false(claim(@optics.Optic(stuck)))
  assert_false(claim(@optics.FiberLens([stuck])))
  assert_false(claim(@optics.Groth(FiberLens([stuck]))))
  // 非正交基底：QᵀQ 不是投影
  let k = @markov.random_kernel(4, 4, 611)
  let skew = @markov.Kernel::flat(rows=1, cols=4, [2.0, 0.0, 0.0, 0.0])
  assert_false(claim(k |> @optics.NtfLens(read=skew)))
}

///|
test "建構期拒絕" {
  let f = @markov.Stoch(@markov.random_kernel(3, 4, 391))
  let eye3 = @markov.Stoch(@markov.idn(3))
  let mu2 = @markov.Law::of([0.5, 0.5])
  let mu3 = @markov.Law::of([0.2, 0.5, 0.3])
  let obs = @markov.Stoch(@markov.Kernel::det([0, 0, 0], cod=2))
  let l = @markov.projection_lens(2, 3)
  let k = @markov.random_kernel(4, 4, 611)
  let layer = @optics.NtfFill(k).run()
  let pid = @optics.param1_id(2, 2)
  let cases : Array[(String, () -> Unit raise @markov.IllFormed)] = [
    ("action", () => ignore(@optics.Action(f, source=eye3, target=eye3))),
    ("pdouble", () => ignore(@optics.PDouble(cell=eye3, from=pid, to=pid))),
    ("repar2", () => ignore(@optics.Repar2(f, state=2))),
    ("repar2", () => ignore(@optics.Repar2(eye3, state=0))),
    (
      "optic",
      () => ignore(@optics.Optic(l).then(@markov.projection_lens(3, 1))),
    ),
    ("residual", () => ignore(@optics.Residual(f, prior=mu2))),
    ("tambara", () => ignore(@optics.Tambara(f, along=0, base=1))),
    (
      "bvar",
      () => ignore(@optics.Elbo(prior=mu2, likelihood=obs, obs=0, guess=mu2)),
    ),
    (
      "bvar",
      () => ignore(@optics.Elbo(prior=mu3, likelihood=obs, obs=2, guess=mu3)),
    ),
    // 證據為零：後驗無定義
    (
      "bvar",
      () => ignore(@optics.Elbo(prior=mu3, likelihood=obs, obs=1, guess=mu3)),
    ),
    ("cl", () => ignore(@optics.CacheLine([], lines=2))),
    ("cl", () => ignore(@optics.CacheLine([1.0], lines=0))),
    ("dma", () => ignore(@optics.Dma(len=2, stage=0))),
    ("dma", () => ignore(@optics.Dma(len=3, stage=1).run([1.0], staging=[0.0]))),
    ("dma", () => ignore(@optics.Dma(len=1, stage=2).run([1.0], staging=[0.0]))),
    ("db", () => ignore(@optics.DoubleBuffer(0))),
    ("FreeEnergy", () => ignore(@optics.FreeEnergy(lambda=-0.1))),
    ("FreeEnergy", () => ignore(@optics.FreeEnergy(eps=0.0))),
    ("FreeEnergy", () => ignore(@optics.FreeEnergy(tau=-1.0))),
    ("FreeEnergy", () => ignore(@optics.FreeEnergy(delta=0.0 / 0.0))),
    ("ntf_lens", () => ignore(@optics.NtfLens(k, read=@markov.idn(3)))),
    ("ntf_project", () => ignore(@optics.NtfProject(k, rank=0))),
    ("ntf_pack", () => ignore(@optics.NtfPack(k, onto=k, tile=0))),
    ("ntf_tail", () => ignore(@optics.NtfTail(k, scale=0.0))),
    ("ntf_tcore", () => ignore(@optics.NtfTcore(layer, x=[1.0], y=[1.0]))),
  ]
  for i, c in cases {
    assert_eq(refused(c.1), c.0, msg="第 \{i} 例")
  }
}

///|
test "T2-edsl 高階語法的 run 語意" {
  let mu = @markov.Law::of([0.2, 0.5, 0.3])
  let q = @markov.Law::of([0.6, 0.2, 0.2])
  let f = @markov.Stoch(@markov.random_kernel(3, 4, 391))
  let o = @markov.Stoch(@markov.random_kernel(3, 2, 392))
  let g = @markov.Stoch(@markov.random_kernel(2, 3, 393))
  let id2 = @markov.Stoch(@markov.idn(2))
  let l = @markov.projection_lens(2, 3)
  let l2 = @markov.Lens(
    get=@markov.idn(2),
    put=@markov.Kernel::det([0, 1, 0, 1], cod=2),
  )
  check_close2(
    @optics.Action(
      f,
      source=Stoch(@markov.idn(3)),
      target=Stoch(@markov.idn(4)),
    ).run(),
    0.0,
    1.0e-9,
  )
  let pid = @optics.param1_id(2, 2)
  assert_true(@optics.PDouble(cell=id2, from=pid, to=pid).run() < 1.0e-9)
  assert_eq(@optics.Repar2(Stoch(swap2()), state=2).run().p, 2)
  check_close2(
    @optics.lens_law_max(@optics.Optic(l).then(l2).run()),
    0.0,
    1.0e-9,
  )
  let seed = @optics.CoendData(n=2, pts=[1, 1], edges=[])
  let edges = @optics.dina_pairs(seed, 0, 1, [0], [0])
  assert_eq(@optics.CoendData(n=2, pts=[1, 1], edges~).run(), 1)
  assert_true(@optics.Residual(f, prior=mu).run() < 1.0e-9)
  check_close2(@optics.Tambara(g, along=2, base=3).run(), 0.0, 1.0e-9)
  assert_true(@optics.FiberLens([l2, l2]).run() < 1.0e-9)
  assert_true(
    @optics.lens_law_max(@optics.Groth(FiberLens([l2])).run()) < 1.0e-9,
  )
  let exact = @optics.ExactBayes(prior=mu.kernel(), likelihood=o.kernel())
  assert_true(exact.run() < 1.0e-9)
  let elbo = @optics.Elbo(prior=mu, likelihood=o, obs=0, guess=q)
  check_close2(
    elbo.run(),
    @optics.kl_q_post(mu.kernel(), o.kernel(), 0, q.kernel()),
    1.0e-9,
  )
  // 合法參數化光學：get = 狀態射影、put 置換狀態位、保留參數位
  let popt = @optics.ParamLens(
    p=2,
    get=@markov.Kernel::det([0, 0, 1, 1], cod=2),
    put=@markov.Kernel::det([0, 2, 1, 3, 0, 2, 1, 3], cod=4),
  )
  assert_true(popt.run() < 1.0e-9)
  assert_true(@optics.FeedbackLoop(exact, guess=q.kernel()).run() < 1.0e-9)
  let sys = @optics.DynLens(
    get=@markov.Kernel::det([0, 1, 0, 1], cod=2),
    put=@markov.Kernel::det([0, 1, 0, 1, 2, 3, 2, 3], cod=4),
    step=@markov.idn(4),
  )
  check_close2(@optics.Dyn(sys, against=sys, depth=3).run(), 0.0, 1.0e-12)
}

///|
test "T2-edsl 底層語法的 run 語意" {
  let arr = Array::makei(8, i => (i * 8).to_double())
  let (hit, miss) = @optics.CacheLine(arr, lines=2, window=2).run()
  assert_true(hit > 0.0 && hit + miss > 0.999)
  let out = @optics.Dma(len=6, stage=3).run(arr, staging=Array::make(4, -1.0))
  assert_true(out.length() == 6 && out[5] == arr[5])
  let spec = @optics.DoubleBuffer(3)
  let buf = spec.run()
  @optics.write_active(buf, 0, 1.5)
  @optics.swap_buf(buf)
  check_close2(buf.back[0], 1.5, 1.0e-12)
  // 描述可重複執行，每次給獨立緩衝
  check_close2(spec.run().front[0], 0.0, 1.0e-12)
}

///|
test "T-ntf-edsl-1 神經張量語法的 run 語意" {
  let k = @markov.random_kernel(4, 4, 611)
  let fe = @optics.FreeEnergy(tau=1.0e-9)
  let layer = @optics.NtfFill(k, fe~).run()
  assert_true(@optics.ntf_layer_params(layer) > 0)
  // 滿秩投影無損；秩 2 投影冪等
  check_close2(
    @markov.max_diff(@optics.NtfProject(k, rank=4).run(), k),
    0.0,
    1.0e-9,
  )
  let p = @optics.NtfProject(k, rank=2).run()
  check_close2(
    @markov.max_diff(@optics.NtfProject(p, rank=2).run(), p),
    0.0,
    1.0e-9,
  )
  let (_, _, cons) = @optics.NtfTail(k, fe~).run()
  assert_true(cons.abs() < 1.0e-6)
  let (res, ratio) = @optics.NtfTcore(layer, x=[1.0, 0.0, 0.0, 0.0], y=[
    0.0, 1.0, 0.0, 0.0,
  ]).run()
  assert_true(res.abs() < 1.0e-9 && ratio > 0.0)
}
