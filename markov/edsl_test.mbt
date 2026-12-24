// 範疇1 eDSL 的契約：每種語法至少一個正例（gallery）、一個主張不成立的反例，
// 以及建構被拒的反例。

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
test "gallery：19 種語法、名稱相異、主張全部成立" {
  let rows = @markov.audit(@markov.gallery())
  assert_eq(rows.length(), 19)
  let names : Array[String] = []
  for r in rows {
    assert_true(r.verdict.ok, msg="\{r.sign.name} 缺口 \{r.verdict.gap}")
    assert_true(r.sign.cat == Markov)
    assert_false(names.contains(r.sign.name), msg="重名 \{r.sign.name}")
    names.push(r.sign.name)
  }
  assert_true(rows.all(r => r.sign.tier == High))
}

///|
test "記號：字面照抄，插值走 Notation" {
  let f = @markov.Stoch(@markov.random_kernel(2, 3, 181))
  let d : &@markov.Syntax = f
    |> @markov.Dagger(prior=@markov.Law::of([0.4, 0.6]))
  assert_eq(d.text(), "(2⇝3)† | Δ2")
  let q : &@markov.Syntax = @markov.Query(
    @markov.Dag(n=3, [(0, 1), (1, 2)]),
    v=0,
    w=2,
    given=@markov.Vars([1]),
  )
  assert_eq(q.text(), "0 ⫫ 2 ∣ {1}")
}

///|
test "主張不成立時 judge 必須回 false" {
  let mu = @markov.Law::of([0.5, 0.5])
  let f = @markov.Stoch(@markov.random_kernel(2, 3, 11))
  let g = @markov.Stoch(@markov.random_kernel(2, 3, 12))
  assert_false(claim(@markov.AlmostSure(f, g, under=mu)))
  // 相鄰節點不可能 d-分離
  let chain = @markov.Dag(n=3, [(0, 1), (1, 2)])
  assert_false(claim(@markov.Query(chain, v=0, w=1)))
  // 無噪實驗不可能由全噪實驗加噪得到
  let sharp = @markov.Stoch(@markov.idn(2))
  let blunt = @markov.Stoch(@markov.Kernel(rows=2, cols=2, (_, _) => 0.5))
  assert_false(claim(@markov.Order(sharp, below=blunt)))
  // 後驗透鏡遺忘隱狀態，違反 GetPut（T-lens-2）
  let bl = @markov.bayes_lens(
    @markov.random_kernel(6, 2, 141),
    @markov.uniform(6),
  )
  assert_false(claim(bl))
}

///|
test "建構期拒絕：違反不變量的描述寫不出來" {
  let f = @markov.Stoch(@markov.random_kernel(2, 4, 21))
  let mu3 = @markov.Law::of([0.2, 0.3, 0.5])
  let chain = @markov.Dag(n=3, [(0, 1), (1, 2)])
  let cases : Array[(String, () -> Unit raise @markov.IllFormed)] = [
    (
      "Stoch",
      () => ignore(@markov.Stoch(@markov.Kernel(rows=1, cols=2, (_, _) => 1.0))),
    ),
    ("Law", () => ignore(@markov.Law(@markov.idn(2)))),
    ("Law", () => ignore(@markov.Law::of([]))),
    ("Law", () => ignore(@markov.Law::of([0.0 / 0.0]))),
    ("Vars", () => ignore(@markov.Vars([30]))),
    ("dagger", () => ignore(@markov.Dagger(f, prior=mu3))),
    ("dis", () => ignore(@markov.Dis(f, tail=3))),
    ("ae", () => ignore(@markov.AlmostSure(f, f, under=mu3))),
    ("query", () => ignore(@markov.Query(chain, v=1, w=1))),
    (
      "query",
      () => ignore(@markov.Query(chain, v=0, w=1, given=@markov.Vars([0]))),
    ),
    ("query", () => ignore(@markov.Query(chain, v=0, w=5))),
    (
      "order",
      () => ignore(@markov.Order(f, below=@markov.Stoch(@markov.idn(3)))),
    ),
    ("evolve", () => ignore(@markov.Evolve(f, out=3))),
    ("evolve", () => ignore(@markov.Evolve(f, out=2, steps=0))),
    ("det", () => ignore(@markov.Det([0, 2], cod=2))),
    // 增邊成環
    ("reblanket", () => ignore(@markov.Reblanket(chain, at=0, edge=(2, 0)))),
    // 增邊重複
    ("reblanket", () => ignore(@markov.Reblanket(chain, at=0, edge=(0, 1)))),
    // 毯以遮罩表示
    (
      "reblanket",
      () => ignore(@markov.Reblanket(@markov.Dag(n=31, []), at=0, edge=(0, 1))),
    ),
    ("migrate", () => ignore(@markov.Migrate(size=(3, 1)).run(@markov.idn(2)))),
    (
      "twin",
      () => {
        ignore(
          @markov.Twin(
            @markov.Dag(n=1, []),
            cpds=[f],
            pin=@markov.Vars([0]),
            to=@markov.Vars([0]),
          ),
        )
      },
    ),
    ("zdd", () => ignore(@markov.SetFam(n=2, [@markov.Vars([2])]))),
    (
      "counter",
      () => ignore(@markov.Counter(@markov.Dag(n=1, []), cpds=[f], y=0)),
    ),
    ("rules", () => ignore(@markov.Rules([], prior=[1.0]))),
    ("rules", () => ignore(@markov.Rules([Clause([1], [])], prior=[0.5]))),
    // x₀、x₀→x₁、¬x₁ 不可同時成立
    (
      "rules",
      () => {
        ignore(
          @markov.Rules([Clause([], [0]), Clause([0], [1]), Clause([1], [])], prior=[
            0.5, 0.5,
          ]),
        )
      },
    ),
  ]
  for i, c in cases {
    assert_eq(refused(c.1), c.0, msg="第 \{i} 例")
  }
}

///|
test "建構期拒絕：glue 遮罩重疊、fiberwise 不接、twin 取值超出干預集" {
  let mu = @markov.Law::of([0.5, 0.5])
  let k = @markov.Stoch(@markov.idn(2))
  let a = @markov.Vars([0])
  assert_eq(
    refused(() => {
      ignore(
        @markov.Glue(apex=mu, left=k, right=k, a~, b=a, c=@markov.Vars([1])),
      )
    }),
    "glue",
  )
  let two = @markov.FiberMap([@markov.idn(2)])
  let three = @markov.FiberMap([@markov.idn(3)])
  assert_eq(
    refused(() => ignore(@markov.Fiberwise(two, after=three))),
    "fiberwise",
  )
  let coin = @markov.Stoch(@markov.Kernel::flat(rows=1, cols=2, [0.3, 0.7]))
  let dag = @markov.Dag(n=1, [])
  assert_eq(
    refused(() => {
      ignore(@markov.Twin(dag, cpds=[coin], pin=@markov.Vars([]), to=a))
    }),
    "twin",
  )
}

///|
test "描述值是快照：來源事後改寫不影響" {
  let k = @markov.Kernel::flat(rows=2, cols=2, [0.7, 0.3, 0.2, 0.8])
  let f = @markov.Stoch(k)
  k.buf[0] = 99.0
  // Stoch 建構時已快照來源核：之後改寫來源不影響 f
  check_close(@markov.at(f.kernel(), 0, 0), 0.7, 1.0e-12)
  check_close(@markov.at(f.kernel(), 0, 1), 0.3, 1.0e-12)
  let d = f |> @markov.Dis(tail=2)
  // Dis 於建構時自快照預計算：與未被改寫的同值核獨立重算一致
  let expect = @markov.disintegrate(
    @markov.Kernel::flat(rows=2, cols=2, [0.7, 0.3, 0.2, 0.8]),
    2,
  )
  let got = @markov.contiguous_buf(d.run().marginal)
  let want = @markov.contiguous_buf(expect.marginal)
  assert_eq(got.length(), want.length())
  for i, x in got {
    check_close(x, want[i], 1.0e-12)
  }
  let table = [0, 1]
  let det = @markov.Det(table, cod=2)
  table[0] = 1
  check_close(@markov.at(det.run(), 0, 0), 1.0, 1.0e-12)
}

///|
test "Vars 運算子與 SetFam 運算子" {
  let a = @markov.Vars([0, 2])
  let b = @markov.Vars([2, 3])
  assert_true((a | b) == @markov.Vars([0, 2, 3]))
  assert_true((a & b) == @markov.Vars([2]))
  assert_true(a - b == @markov.Vars([0]))
  assert_true(a[2] && !a[1])
  let ms = [[0], [1], [0, 1]].map(xs => @markov.Vars(xs))
  let left = @markov.SetFam(n=3, [ms[0], ms[2]])
  let right = @markov.SetFam(n=3, [ms[1], ms[2]])
  let count = (fam : @markov.SetFam) => {
    let (z, root) = fam.run()
    @markov.zdd_count(z, root)
  }
  assert_eq(count(left | right), 3)
  assert_eq(count(left & right), 1)
  assert_eq(count(left - right), 1)
  assert_true(claim((left | right) - (left & right)))
}

///|
test "零拷貝語法：run 與來源共享緩衝" {
  let k = @markov.random_kernel(3, 4, 188)
  let w = @markov.Migrate(at=(1, 1), size=(2, 2)).run(k)
  assert_true(physical_equal(w.buf, k.buf))
  check_close(@markov.at(w, 0, 1), @markov.at(k, 1, 2), 1.0e-15)
}

///|
test "reblanket：增邊使新子入毯，刪邊使其離開" {
  let dag = @markov.Dag(n=4, [(0, 2), (0, 1), (1, 2)])
  let grown = @markov.Reblanket(dag, at=2, edge=(2, 3))
  assert_true(grown.run()[3])
  let cut = @markov.Reblanket(dag, at=2, edge=(0, 2), edit=Cut)
  assert_false(cut.run()[0])
  assert_false(@markov.Reblanket(dag, at=2, edge=(2, 3), edit=Cut).run()[3])
  assert_true(claim(cut))
}

///|
test "Verdict：合取保留較差缺口，NaN 不成立" {
  let bad = @markov.Verdict::within(0.0 / 0.0)
  assert_false(bad.ok)
  let v = @markov.Verdict::within(1.0e-12) & @markov.Verdict::within(0.5)
  assert_false(v.ok)
  check_close(v.gap, 0.5, 1.0e-15)
}

///|
test "T-cf-4 Counter：混淆模型的觀測、介入與反事實三層各得其值" {
  // Z → X、Z → Y、X → Y（節點 0、1、2）；父列第 0 位為 Z、第 1 位為 X
  let dag = @markov.Dag(n=3, [(0, 1), (0, 2), (1, 2)])
  let cpds : Array[@markov.Stoch] = [
    Stoch(@markov.Kernel::flat(rows=1, cols=2, [0.5, 0.5])),
    Stoch(@markov.Kernel::flat(rows=2, cols=2, [0.8, 0.2, 0.2, 0.8])),
    Stoch(
      @markov.Kernel::flat(rows=4, cols=2, [
        0.9, 0.1, 0.6, 0.4, 0.4, 0.6, 0.1, 0.9,
      ]),
    ),
  ]
  // P(Y|do X=1) = ½·0.6 + ½·0.9；P(Y|X=1) = 0.2·0.6 + 0.8·0.9
  let act = @markov.Counter(dag, cpds~, y=2, pin=[(1, 1)]).run()
  check_close(act.lo, 0.75, 1.0e-12)
  let see = @markov.Counter(dag, cpds~, y=2, given=[(1, 1)]).run()
  check_close(see.lo, 0.84, 1.0e-12)
  // 已見 X=0、Y=1，若當初 X=1：u 共享且 p 只增不減，故 Y′=1 必然
  let twin = @markov.Counter(dag, cpds~, y=2, pin=[(1, 1)], given=[
    (1, 0),
    (2, 1),
  ]).run()
  check_close(twin.lo, 1.0, 1.0e-12)
  assert_true(claim(@markov.Counter(dag, cpds~, y=2, pin=[(1, 1)])))
}
