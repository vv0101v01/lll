// 範疇4 eDSL 的契約：gallery 全部成立、主張不成立的反例、建構被拒的反例，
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
/// 三變數奇（偶）宇稱：成對邊緣皆均勻。
fn parity(even : Bool) -> @markov.Law raise {
  @markov.Law(@sheaf.parity_joint(even))
}

///|
test "gallery：22 種語法、名稱相異、主張全部成立" {
  let rows = @markov.audit(@sheaf.gallery())
  assert_eq(rows.length(), 22)
  let names : Array[String] = []
  for r in rows {
    assert_true(r.verdict.ok, msg="\{r.sign.name} 缺口 \{r.verdict.gap}")
    assert_true(r.sign.cat == Sheaf)
    assert_false(names.contains(r.sign.name), msg="重名 \{r.sign.name}")
    names.push(r.sign.name)
  }
  assert_eq(rows.filter(r => r.sign.tier == Low).length(), 3)
}

///|
test "主張不成立時 judge 必須回 false" {
  let (ab, bc, ca) = (
    @markov.Vars([0, 1]),
    @markov.Vars([1, 2]),
    @markov.Vars([0, 2]),
  )
  // 交集 {1} 上不一致
  let clash = @sheaf.Descent(
    left=[1.0, 2.0, 0.0],
    u=ab,
    right=[0.0, 9.0, 1.0],
    v=bc,
  )
  assert_false(claim(clash))
  assert_false(clash.run().1)
  // γ 被破壞，δ¹δ⁰ ≠ 0
  let ones = [1.0, 1.0, 1.0]
  assert_false(claim(@sheaf.CellSheaf(alpha=ones, beta=ones, gamma=ones)))
  // 三角環沒有連結樹，也不是 α-非循環
  assert_false(claim(@sheaf.Vorobev([ab, bc, ca])))
  assert_false(claim(@sheaf.Hypergraph(n=3, [ab.mask, bc.mask, ca.mask])))
  // 反過來：宇稱分佈的熵比均勻分佈小
  let uniform = @markov.Law(@markov.uniform(8))
  assert_false(
    claim(parity(true) |> @sheaf.MaxEnt(rival=uniform, over=[ab, bc, ca])),
  )
  // 現值不是前向計算的結果，增量更新補不回來
  assert_false(
    claim(
      [[], [0], []]
      |> @sheaf.Dirty(
        weight=[[], [1.0], []],
        bias=[0.0, 0.0, 1.0],
        value=[0.0, 0.0, 5.0],
        set=(0, 1.0),
      ),
    ),
  )
  // 秩不足以復原觀測
  let k = @markov.Kernel::flat(rows=2, cols=2, [3.0, 0.0, 0.0, 1.0])
  assert_false(claim(k |> @sheaf.NtfSection(rank=1)))
  // 一次掃描不足以收斂到非平凡的環狀邊緣
  let m = @markov.Law::of([0.4, 0.1, 0.1, 0.4])
  let ring = sweeps => {
    [m, m, m] |> @sheaf.CiGlue(over=[ab, bc, ca], n=3, sweeps~)
  }
  assert_false(claim(ring(1)))
  assert_true(claim(ring(80)))
}

///|
test "建構期拒絕" {
  let v = [1.0, 2.0, 3.0]
  let (a, ab, bc, ca) = (
    @markov.Vars([0]),
    @markov.Vars([0, 1]),
    @markov.Vars([1, 2]),
    @markov.Vars([0, 2]),
  )
  let far = @markov.Vars([3])
  let ones = [1.0, 1.0, 1.0]
  let cell = @sheaf.CellSheaf(alpha=ones, beta=ones, gamma=ones)
  let coin = @markov.Law::of([0.5, 0.5])
  // 兩變數必異
  let differ = @markov.Law::of([0.0, 0.5, 0.5, 0.0])
  let cases : Array[(String, () -> Unit raise @markov.IllFormed)] = [
    ("restrict", () => ignore(@sheaf.Restrict(v, from=a, to=ab))),
    ("restrict", () => ignore(@sheaf.Restrict(v, from=far, to=far))),
    ("restrict", () => ignore(@sheaf.Restrict([], from=a, to=a))),
    ("descent", () => ignore(@sheaf.Descent(left=v, u=a, right=[1.0], v=a))),
    ("germ", () => ignore(@sheaf.Germ(v, from=a, to=bc))),
    ("sheafify", () => ignore(@sheaf.Sheafify(1.0, from=far, to=a, n=3))),
    ("pullback", () => ignore(@sheaf.Pullback(v, along=a, from=ab, to=a))),
    ("pullback", () => ignore(@sheaf.Pullback(v, along=ab, from=ab, to=a))),
    ("pushforward", () => ignore(@sheaf.Pushforward(v, along=a, from=a, to=ab))),
    ("laplacian", () => ignore(@sheaf.Laplacian(cell, [1.0]))),
    ("cech", () => ignore(@sheaf.Cech([ab], n=3))),
    ("vorobev", () => ignore(@sheaf.Vorobev([]))),
    ("vorobev", () => ignore(@sheaf.Vorobev(Array::make(7, a)))),
    ("ci", () => ignore(@sheaf.CiGlue([coin], over=[], n=1))),
    ("ci", () => ignore(@sheaf.CiGlue([coin], over=[ab], n=2))),
    ("ci", () => ignore(@sheaf.CiGlue([coin], over=[far], n=2))),
    // 三個變數不可能兩兩相異：成對相容，但沒有聯合分佈
    (
      "ci",
      () => {
        ignore(@sheaf.CiGlue([differ, differ, differ], over=[ab, bc, ca], n=3))
      },
    ),
    ("maxent", () => ignore(@sheaf.MaxEnt(coin, rival=differ, over=[]))),
    ("maxent", () => ignore(@sheaf.MaxEnt(coin, rival=coin, over=[ab]))),
    ("behaviour", () => ignore(@sheaf.Behaviour(5))),
    ("bsr", () => ignore(@sheaf.BlockSparse(v, n=2, block=1))),
    ("bsr", () => ignore(@sheaf.BlockSparse([1.0], n=1, block=2))),
    ("bsr", () => ignore(@sheaf.BlockSparse([1.0], n=1, block=1).run(v))),
    // 前驅編號不小於節點：不是拓撲序
    (
      "dirty",
      () => {
        ignore(
          @sheaf.Dirty(
            [[0]],
            weight=[[1.0]],
            bias=[0.0],
            value=[0.0],
            set=(0, 1.0),
          ),
        )
      },
    ),
    ("zview", () => ignore(@sheaf.ZSlice(at=-1, len=1))),
    (
      "zview",
      () => {
        ignore(@sheaf.ZSlice(at=2, len=2).run(@sheaf.ZView(v, off=0, len=3)))
      },
    ),
    ("ntf_section", () => ignore(@sheaf.NtfSection(@markov.idn(2), rank=-1))),
  ]
  for i, c in cases {
    assert_eq(refused(c.1), c.0, msg="第 \{i} 例")
  }
}

///|
test "T4-DSL1 高階語法的 run 語意" {
  let v = [1.0, 2.0, 3.0, 0.0]
  let (all, low) = (@markov.Vars([0, 1, 2, 3]), @markov.Vars([0, 1]))
  assert_eq(@sheaf.Restrict(v, from=all, to=low).run(), [1.0, 2.0, 0.0, 0.0])
  let glued = @sheaf.Descent(
    left=[1.0, 2.0, 3.0, 0.0],
    u=@markov.Vars([0, 1, 2]),
    right=[0.0, 2.0, 3.0, 4.0],
    v=@markov.Vars([1, 2, 3]),
  ).run()
  assert_eq(glued, ([1.0, 2.0, 3.0, 4.0], true))
  let points = [@markov.Vars([0]), @markov.Vars([1]), @markov.Vars([2])]
  assert_eq(@sheaf.Cech(points, n=3).run(), 3)
  let joint = @sheaf.CiGlue(
    [@markov.Law::of([0.25, 0.25, 0.25, 0.25])],
    over=[low],
    n=3,
    sweeps=20,
  ).run()
  close4(@markov.max_diff(joint, @markov.uniform(8)), 0.0, 1.0e-12)
  // C4 需補一條弦
  let c4 = @sheaf.Graph(n=4, [(0, 1), (1, 2), (2, 3), (3, 0)])
  let chordal = @sheaf.Chord(c4).run()
  assert_true(@sheaf.is_chordal(chordal))
  assert_eq(@sheaf.edge_count(chordal), 5)
  let tree : &@markov.Syntax = @sheaf.JTree(c4)
  close4(tree.judge().gap, 0.0, 1.0e-12)
  let h = @sheaf.Hypergraph(n=3, [0b011, 0b110])
  let p = @sheaf.Cosheaf(h, [
    Factor(mask=0b011, [1.0, 2.0, 3.0, 4.0]),
    Factor(mask=0b110, [0.5, 1.5, 2.5, 3.5]),
  ]).run()
  assert_true(@markov.is_stochastic(p))
}

///|
test "T4-DSL1 底層語法的 run 語意" {
  let full = [
    1.0, 2.0, 0.0, 0.0, 3.0, 4.0, 0.0, 0.0, 0.0, 0.0, 5.0, 6.0, 0.0, 0.0, 7.0, 8.0,
  ]
  let y = @sheaf.BlockSparse(full, n=4, block=2).run([1.0, 2.0, 3.0, 4.0])
  assert_eq(y, [5.0, 11.0, 39.0, 53.0])
  let out = @sheaf.Dirty(
    [[], [0], [1]],
    weight=[[], [2.0], [3.0]],
    bias=[1.0, 0.5, -1.0],
    value=[1.0, 2.5, 6.5],
    set=(1, 4.0),
  ).run()
  assert_eq(out, [1.0, 4.0, 11.0])
  let v = @sheaf.ZView([1.0, 2.0, 3.0, 4.0], off=0, len=3)
  let sub = @sheaf.ZSlice(at=1, len=2).run(v)
  assert_true(physical_equal(sub.base, v.base))
  assert_eq(@sheaf.zview_get(sub, 0), 2.0)
}
