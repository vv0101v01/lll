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
test "gallery：21 種語法、名稱相異、主張全部成立" {
  let rows = @markov.audit(@markov.gallery())
  assert_eq(rows.length(), 21)
  let names : Array[String] = []
  for r in rows {
    assert_true(r.verdict.ok, msg="\{r.sign.name} 缺口 \{r.verdict.gap}")
    assert_true(r.sign.cat == Markov)
    assert_false(names.contains(r.sign.name), msg="重名 \{r.sign.name}")
    names.push(r.sign.name)
  }
  assert_eq(rows.filter(r => r.sign.tier == Low).length(), 4)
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
  let e = (@markov.EId(2) * @markov.EAtom(@markov.idn(2))) & @markov.EDup(3)
  let r : &@markov.Syntax = @markov.Rewrite(e)
  assert_eq(r.text(), "⟦((id2 ∘ 2→2) ⊗ Δ3)⟧")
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
    ("rewrite", () => ignore(@markov.Rewrite(@markov.EId(2) * @markov.EId(3)))),
    ("rewrite", () => ignore(@markov.Rewrite(@markov.EId(2) ^ @markov.EId(3)))),
    ("view", () => ignore(@markov.View(row=2).run(@markov.idn(2)))),
    // 增邊成環
    ("reblanket", () => ignore(@markov.Reblanket(chain, at=0, edge=(2, 0)))),
    // 增邊重複
    ("reblanket", () => ignore(@markov.Reblanket(chain, at=0, edge=(0, 1)))),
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
    (
      "reinterpret",
      () => ignore(@markov.Reinterpret(rows=3, cols=1).run(@markov.idn(2))),
    ),
    ("zdd", () => ignore(@markov.SetFam(n=2, [@markov.Vars([2])]))),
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
  let d = f |> @markov.Dis(tail=2)
  let before = @markov.contiguous_buf(d.run().marginal)
  k.buf[0] = 99.0
  f.kernel().buf[1] = 99.0
  assert_eq(@markov.contiguous_buf(d.run().marginal), before)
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
  let r = @markov.Reinterpret(rows=6, cols=2).run(k)
  assert_true(physical_equal(r.buf, k.buf))
  let v = @markov.View(row=1).run(k)
  assert_true(physical_equal(v.buf, k.buf))
  assert_eq(v.len, 4)
  assert_true(@markov.iface_release(w).run())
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
test "rewrite：保義且消去單位" {
  let e = @markov.EAtom(@markov.random_kernel(3, 2, 186)) * @markov.EId(3)
  let out = @markov.Rewrite(e).run()
  check_kernel(@markov.eval(out), @markov.eval(e), 1.0e-12)
  assert_eq(@markov.expr_size(out), 1)
}

///|
test "Verdict：合取保留較差缺口，NaN 不成立" {
  let bad = @markov.Verdict::within(0.0 / 0.0)
  assert_false(bad.ok)
  let v = @markov.Verdict::within(1.0e-12) & @markov.Verdict::within(0.5)
  assert_false(v.ok)
  check_close(v.gap, 0.5, 1.0e-15)
}
