// 範疇5 eDSL 的契約：gallery 全部成立、主張不成立的反例、建構被拒的反例，
// 以及各語法 `run` 的語意。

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
fn mat2(xs : Array[Double]) -> @markov.Kernel {
  @markov.Kernel::flat(rows=2, cols=2, xs)
}

///|
test "gallery：19 種語法、名稱相異、主張全部成立" {
  let rows = @markov.audit(@ops.gallery())
  assert_eq(rows.length(), 19)
  let names : Array[String] = []
  for r in rows {
    assert_true(r.verdict.ok, msg="\{r.sign.name} 缺口 \{r.verdict.gap}")
    assert_true(r.sign.cat == Ops)
    assert_false(names.contains(r.sign.name), msg="重名 \{r.sign.name}")
    names.push(r.sign.name)
  }
  assert_eq(rows.filter(r => r.sign.tier == Low).length(), 5)
}

///|
test "主張不成立時 judge 必須回 false" {
  // 同類的狀態去向不同，不可精確聚併；放寬容差後成立
  let k = @markov.Stoch(
    @markov.Kernel::flat(rows=3, cols=3, [
      0.8, 0.1, 0.1, 0.6, 0.1, 0.3, 0.0, 0.0, 1.0,
    ]),
  )
  let part = @ops.Partition([0, 0, 1])
  let lossy = k |> @ops.Coarsen(by=part)
  close5(lossy.run(), 0.2, 1.0e-12)
  assert_false(claim(lossy))
  assert_true(claim(k |> @ops.Coarsen(by=part, tol=0.21)))
  // 融合改變求值順序：f 寫、g 讀同一狀態時，一趟與兩趟不同
  let mut seen = 0.0
  let stateful = @ops.Fuse(
    x => {
      seen = x
      x
    },
    after=x => x + seen,
  )
  assert_false(claim(stateful))
  // ln 在負探針上是 NaN，不得當成相等
  assert_false(claim(@ops.Fuse(@math.ln, after=x => x, probe=[-1.0])))
  // 無界：沿 x₁ = x₂ 目標值趨向 −∞
  let ray = @ops.Lp(a=[1.0, -1.0], b=[0.0], c=[-1.0, 0.0])
  let unbounded = ray |> @ops.ColGen(basis=[0])
  assert_true(unbounded.run().unbounded)
  assert_false(claim(unbounded))
  // 迭代用盡：起始基不是最優
  let lp = @ops.Lp(a=[1.0, 1.0], b=[1.0], c=[2.0, 1.0])
  assert_false(claim(lp |> @ops.ColGen(basis=[0], max_iter=1)))
  assert_true(claim(lp |> @ops.ColGen(basis=[0])))
  // 溢位的流得到 NaN／∞，不得判為成立
  assert_false(claim(mat2([800.0, 0.0, 0.0, 0.0]) |> @ops.Flow(s=1.0, t=1.0)))
}

///|
test "建構期拒絕" {
  let f = @ops.TypedOp(inn=2, out=3, Array::make(6, 1.0))
  let id2 = @ops.op_id(2)
  let id3 = @ops.op_id(3)
  let siso = @ops.OpenSys(ns=0, ni=1, no=1, a=[], b=[], c=[], d=[1.0])
  let wide = @ops.opensys_identity(2)
  let flat = @markov.Kernel::flat(rows=1, cols=2, [1.0, 1.0])
  let eye = mat2([1.0, 0.0, 0.0, 1.0])
  let coin = @markov.Stoch(@markov.uniform(2))
  let stay = @markov.Stoch(@markov.idn(2))
  let lp = @ops.Lp(a=[1.0, 2.0, -1.0], b=[1.0], c=[1.0, 1.0, 1.0])
  let deg = @ops.Lp(
    a=[1.0, 2.0, 0.0, 1.0, 2.0, 1.0],
    b=[1.0, 1.0],
    c=[1.0, 1.0, 1.0],
  )
  let cases : Array[(String, () -> Unit raise @markov.IllFormed)] = [
    ("typed", () => ignore(@ops.Interchange(f~, g=id2, f2=id2, g2=id2))),
    ("typed", () => ignore(@ops.Interchange(f=id2, g=f, f2=id2, g2=id2))),
    ("circuit", () => ignore(@ops.Plan(CBox(id2) * CBox(f)))),
    ("circuit", () => ignore(@ops.Plan(CTrace(2, CBox(f))))),
    ("circuit", () => ignore(@ops.Plan(CTrace(0, CWire(1))))),
    ("circuit", () => ignore(@ops.Plan(CWire(0) & CWire(1)))),
    ("circuit", () => ignore(@ops.Plan(CSwap(0, 1)))),
    ("opalg", () => ignore(@ops.OpClosure([]))),
    ("opalg", () => ignore(@ops.OpClosure([f]))),
    ("opalg", () => ignore(@ops.OpClosure([id2, id3]))),
    ("trace", () => ignore(@ops.Yank(0))),
    // 兩個狀態擠到同一點
    (
      "dynorg",
      () => ignore(@ops.Transport([1.0, 2.0], f=[0, 0], via=2, g=[0, 1], into=2)),
    ),
    (
      "dynorg",
      () => ignore(@ops.Transport([1.0], f=[0], via=2, g=[0], into=2)),
    ),
    (
      "dynorg",
      () => ignore(@ops.Transport([1.0], f=[0], via=2, g=[0, 2], into=2)),
    ),
    ("dynorg", () => ignore(@ops.Transport([], f=[], via=0, g=[], into=0))),
    ("odsys", () => ignore(@ops.Series3(siso, wide, wide))),
    ("odsys", () => ignore(@ops.Series3(siso, siso, wide))),
    ("flow", () => ignore(@ops.Flow(flat, s=1.0, t=1.0))),
    ("dyncat", () => ignore(@ops.DynCat(s1=eye, s2=flat, t1=eye, t2=eye))),
    (
      "dyncat",
      () => ignore(@ops.DynCat(s1=eye, s2=@markov.idn(3), t1=eye, t2=eye)),
    ),
    ("bisim", () => ignore(@ops.Bisim([], obs=[]))),
    ("bisim", () => ignore(@ops.Bisim([2, 0], obs=[0, 0]))),
    ("bisim", () => ignore(@ops.Bisim([0, 0], obs=[0]))),
    ("sds", () => ignore(@ops.Sds(coin, s=1, t=1))),
    ("sds", () => ignore(@ops.Sds(stay, s=-1, t=1))),
    ("sds", () => ignore(@ops.Sds(stay, s=2147483647, t=1))),
    ("behav", () => ignore(@ops.Behav([]))),
    ("behav", () => ignore(@ops.Behav([[1.0], [1.0, 2.0]]))),
    ("sram", () => ignore(@ops.Sram([2], addrs=2, cap=1))),
    ("sram", () => ignore(@ops.Sram([0], addrs=1, cap=-1))),
    ("fuse", () => ignore(@ops.Fuse(x => x, after=x => x, probe=[]))),
    ("tile", () => ignore(@ops.Tile(0))),
    ("tile", () => ignore(@ops.Tile(1).run([1.0], [1.0, 2.0], n=1))),
    ("pim", () => ignore(@ops.Pim(0))),
    ("coarsen", () => ignore(@ops.Coarsen(stay, by=@ops.Partition([0])))),
    (
      "coarsen",
      () => ignore(@ops.Coarsen(stay, by=@ops.Partition([0, 0]), tol=-1.0)),
    ),
    ("colgen", () => ignore(@ops.ColGen(lp, basis=[]))),
    ("colgen", () => ignore(@ops.ColGen(lp, basis=[3]))),
    ("colgen", () => ignore(@ops.ColGen(lp, basis=[0], max_iter=0))),
    // −x₃ = 1 給出 x₃ = −1：基可逆但不可行
    ("colgen", () => ignore(@ops.ColGen(lp, basis=[2]))),
    // 兩欄成比例
    ("colgen", () => ignore(@ops.ColGen(deg, basis=[0, 1]))),
    ("ntf_sched", () => ignore(@ops.NtfSched(eye, onto=@markov.idn(3)))),
    ("ntf_sched", () => ignore(@ops.NtfSched(eye, onto=eye, tile=0))),
  ]
  for i, c in cases {
    assert_eq(refused(c.1), c.0, msg="第 \{i} 例")
  }
}

///|
test "T5-DSL1 高階語法的 run 語意" {
  let f = @ops.TypedOp(inn=2, out=2, [1.0, 2.0, 0.0, 1.0])
  let g = @ops.TypedOp(inn=2, out=2, [0.0, 1.0, 1.0, 0.0])
  // `g * f` 是先 f 後 g
  let plan = @ops.Plan(CBox(g) * CBox(f))
  let out = plan.run()
  assert_eq(out.apply([1.0, 1.0]), [1.0, 3.0])
  close5(@ops.op_max_diff(out, @ops.op_compose(g, f)), 0.0, 1.0e-12)
  let pair = @ops.Plan(CBox(f) & CBox(g)).run()
  close5(@ops.op_max_diff(pair, @ops.op_tensor(f, g)), 0.0, 1.0e-12)
  // 0 與 1 互為後繼、觀測相同，故同類；2、3 亦然
  assert_eq(@ops.Bisim([1, 0, 3, 2], obs=[0, 0, 1, 1]).run(), [0, 0, 2, 2])
  // 觀測相同但後繼的觀測不同，須分開
  assert_eq(@ops.Bisim([2, 1, 2], obs=[0, 0, 1]).run(), [0, 1, 2])
  let r = @ops.Lp(a=[1.0, 1.0, 0.0, 0.0, 1.0, 1.0], b=[1.0, 1.0], c=[
    2.0, 1.0, 3.0,
  ])
    |> @ops.ColGen(basis=[0, 1])
    |> @ops.ColGen::run
  assert_true(r.optimal)
  close5(r.obj, 1.0, 1.0e-9)
}

///|
test "T5-DSL1 底層語法的 run 語意" {
  assert_eq(@ops.Sram([0, 1, 0, 1, 1], addrs=2, cap=1).run(), 3)
  assert_eq(@ops.Sram([0, 1, 0], addrs=2, cap=9).run(), 3)
  assert_eq(@ops.Sram([0, 1, 0], addrs=2, cap=0).run(), 0)
  let fused = @ops.Fuse(x => x + 1.0, after=x => x * 2.0)
  assert_eq(fused.run([1.0, 2.0]), [4.0, 6.0])
  let ab = @ops.Tile(1).run([1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0], n=2)
  assert_eq(ab, [19.0, 22.0, 43.0, 50.0])
  assert_eq(@ops.Pim(2).run([1.0, 2.0, 3.0, 4.0, 5.0]), [9.0, 6.0])
  let k = @markov.random_kernel(4, 4, 19)
  let (_, q) = @markov.orth_factor(k)
  let (gap, lanes) = @ops.NtfSched(k, onto=q, tile=2).run()
  close5(gap, 0.0, 1.0e-12)
  close5(lanes, 1.0, 1.0e-12)
}
