// 範疇3 eDSL 的契約：gallery 全部成立、主張不成立的反例、建構被拒的反例。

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
test "gallery：15 種語法、名稱相異、主張全部成立" {
  let rows = @markov.audit(@fep.gallery())
  assert_eq(rows.length(), 15)
  let names : Array[String] = []
  for r in rows {
    assert_true(r.verdict.ok, msg="\{r.sign.name} 缺口 \{r.verdict.gap}")
    assert_true(r.sign.cat == Fep)
    assert_false(names.contains(r.sign.name), msg="重名 \{r.sign.name}")
    names.push(r.sign.name)
  }
  assert_true(rows.all(r => r.sign.tier == High))
}

///|
test "主張不成立時 judge 必須回 false" {
  let chain = @markov.Stoch(
    @markov.Kernel::flat(rows=2, cols=2, [0.7, 0.3, 0.4, 0.6]),
  )
  // 均勻分佈不是這條鏈的穩態
  assert_false(claim(chain |> @fep.Ness(at=@markov.Law::of([0.5, 0.5]))))
  // 譜不同的兩條鏈沒有置換共軛
  assert_false(claim(chain |> @fep.Sync(onto=@markov.Stoch(@markov.idn(2)))))
  // 常數密度不滿足平穩方程
  assert_false(claim(Array::make(5, 0.2) |> @fep.FokkerPlanck(step=0.5)))
  let pc = @fep.PCParams(m0=0.0, p0=1.0, a=1.0, q=1.0, r=1.0)
  // 兩步不足以收斂；過大步長發散（NaN 或無界）
  assert_false(claim(pc |> @fep.PredCoding(y=1.0, steps=2)))
  assert_false(claim(pc |> @fep.PredCoding(y=1.0, rate=5.0)))
  // 非正交基底：配對恆等式不成立
  let k = @markov.random_kernel(2, 2, 7)
  let skew = @markov.Kernel::flat(rows=1, cols=2, [2.0, 0.0])
  let zero = @markov.Kernel(rows=2, cols=2, (_, _) => 0.0)
  assert_false(claim(k |> @fep.NtfFree(store=zero, onto=skew)))
  // 時程不足：f 已學會，但儲存還沒吸收完
  assert_false(claim([2.0, 1.0] |> @fep.Slave(rank=1, steps=2)))
  // 不進儲存的模態不影響主張
  assert_true(claim([2.0, 1.0] |> @fep.Slave(rank=0, steps=2)))
}

///|
test "建構期拒絕" {
  let mu = @markov.Kernel::dist(3, _ => 1.0 / 3.0)
  let q3 = @markov.Law::of([0.5, 0.2, 0.3])
  let q2 = @markov.Law::of([0.5, 0.5])
  // 觀測 1 只在 x=2 可能
  let o = @markov.Kernel::det([0, 0, 1], cod=2)
  let v = @fep.VarFree(prior=mu, likelihood=o)
  let dark = @fep.VarFree(
    prior=@markov.Kernel::flat(rows=1, cols=3, [0.5, 0.5, 0.0]),
    likelihood=o,
  )
  let b = @fep.Fep(prior=mu, likes=[o], pref=@markov.uniform(2))
  let id2 = @markov.Stoch(@markov.idn(2))
  let id3 = @markov.Stoch(@markov.idn(3))
  let id7 = @markov.Stoch(@markov.idn(7))
  let pc = @fep.PCParams(m0=0.0, p0=1.0, a=1.0, q=1.0, r=1.0)
  let k2 = @markov.idn(2)
  let cases : Array[(String, () -> Unit raise @markov.IllFormed)] = [
    ("vfe", () => ignore(@fep.Vfe(v, guess=q2, obs=0))),
    ("vfe", () => ignore(@fep.Vfe(v, guess=q3, obs=2))),
    ("vfe", () => ignore(@fep.Vfe(v, guess=q3, obs=1))),
    ("surprise", () => ignore(@fep.Surprise(q2, at=2))),
    ("complex", () => ignore(@fep.Complexity(v, guess=q2))),
    ("complex", () => ignore(@fep.Complexity(dark, guess=q3))),
    ("gfe", () => ignore(@fep.Gfe(b, act=1))),
    ("value", () => ignore(@fep.Value(b, act=-1))),
    ("precision", () => ignore(@fep.Precision([1.0], err=[]))),
    ("precision", () => ignore(@fep.Precision([-1.0], err=[1.0]))),
    ("fisher", () => ignore(@fep.Fisher([1.0], variance=1.0))),
    ("fisher", () => ignore(@fep.Fisher([1.0, 1.0], variance=0.0))),
    ("ness", () => ignore(@fep.Ness(id2, at=q3))),
    ("fp", () => ignore(@fep.FokkerPlanck([1.0, 1.0], step=1.0))),
    ("fp", () => ignore(@fep.FokkerPlanck([1.0, 1.0, 1.0], step=0.0))),
    ("gencoord", () => ignore(@fep.GenCoord([], t=0.0))),
    ("sync", () => ignore(@fep.Sync(id2, onto=id3))),
    ("sync", () => ignore(@fep.Sync(id7, onto=id7))),
    ("pc", () => ignore(@fep.PredCoding(pc, y=0.0, rate=0.0))),
    ("ntf_free", () => ignore(@fep.NtfFree(k2, store=@markov.idn(3), onto=k2))),
    ("ntf_slave", () => ignore(@fep.Slave([1.0], rank=2))),
    ("ntf_slave", () => ignore(@fep.Slave([1.0], rank=1, fast=0.1))),
    ("ntf_slave", () => ignore(@fep.Slave([1.0], rank=1, slow=0.0))),
    ("ntf_slave", () => ignore(@fep.Slave([1.0], rank=1, prior=-1.0))),
  ]
  for i, c in cases {
    assert_eq(refused(c.1), c.0, msg="第 \{i} 例")
  }
}
