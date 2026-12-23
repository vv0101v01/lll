// 底層 eDSL 的契約：gallery 全部成立、主張不成立的反例、建構被拒的反例，
// 以及各語法 `run` 的語意。

///|
fn check_close(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() <= eps, msg="\{a} ≠ \{b}（容差 \{eps}）")
}

///|
fn check_kernel(
  a : @markov.Kernel,
  b : @markov.Kernel,
  eps : Double,
) -> Unit raise {
  assert_eq((a.rows, a.cols), (b.rows, b.cols))
  check_close(@markov.max_diff(a, b), 0.0, eps)
}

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
/// 秩 2 的 4×4 因式樣本。
fn core4() -> @edsl_low.TCore {
  let q = @markov.orth_factor(@markov.random_kernel(4, 4, 611)).1
  let two = @markov.subkernel(q, 0, 0, 2, 4)
  @edsl_low.TCore([2.0, 0.5], u=@markov.transpose(two), q=two)
}

///|
test "gallery：20 種底層語法、名稱相異、主張全部成立" {
  let rows = @markov.audit(@edsl_low.gallery())
  assert_eq(rows.length(), 20)
  let names : Array[String] = []
  for r in rows {
    assert_true(r.verdict.ok, msg="\{r.sign.name} 缺口 \{r.verdict.gap}")
    assert_true(r.sign.tier == Low, msg=r.sign.name)
    assert_false(names.contains(r.sign.name), msg="重名 \{r.sign.name}")
    names.push(r.sign.name)
  }
  // 五範疇各佔幾種（順序同 `Cat::all`）
  assert_eq(
    @markov.Cat::all().map(c => rows.filter(r => r.sign.cat == c).length()),
    [4, 5, 3, 3, 5],
  )
}

///|
test "記號：字面照抄，插值走 Notation" {
  let e = (@edsl_low.EId(2) * @edsl_low.EAtom(@markov.idn(2))) &
    @edsl_low.EDup(3)
  let r : &@markov.Syntax = @edsl_low.Rewrite(e)
  assert_eq(r.text(), "⟦((id2 ∘ 2→2) ⊗ Δ3)⟧")
}

///|
test "主張不成立時 judge 必須回 false" {
  // 現值不是前向計算的結果，增量更新補不回來
  assert_false(
    claim(
      [[], [0], []]
      |> @edsl_low.Dirty(
        weight=[[], [1.0], []],
        bias=[0.0, 0.0, 1.0],
        value=[0.0, 0.0, 5.0],
        set=(0, 1.0),
      ),
    ),
  )
  // 融合改變求值順序：f 寫、g 讀同一狀態時，一趟與兩趟不同
  let mut seen = 0.0
  let stateful = @edsl_low.Fuse(
    x => {
      seen = x
      x
    },
    after=x => x + seen,
  )
  assert_false(claim(stateful))
  // ln 在負探針上是 NaN，不得當成相等
  assert_false(claim(@edsl_low.Fuse(@math.ln, after=x => x, probe=[-1.0])))
}

///|
test "建構期拒絕" {
  let v = [1.0, 2.0, 3.0]
  let k = @markov.random_kernel(4, 4, 611)
  let eye = @markov.idn(2)
  let cases : Array[(String, () -> Unit raise @markov.IllFormed)] = [
    (
      "rewrite",
      () => ignore(@edsl_low.Rewrite(@edsl_low.EId(2) * @edsl_low.EId(3))),
    ),
    (
      "rewrite",
      () => ignore(@edsl_low.Rewrite(@edsl_low.EId(2) ^ @edsl_low.EId(3))),
    ),
    ("view", () => ignore(@edsl_low.View(row=2).run(@markov.idn(2)))),
    (
      "reinterpret",
      () => ignore(@edsl_low.Reinterpret(rows=3, cols=1).run(@markov.idn(2))),
    ),
    ("cl", () => ignore(@edsl_low.CacheLine([], lines=2))),
    ("cl", () => ignore(@edsl_low.CacheLine([1.0], lines=0))),
    ("dma", () => ignore(@edsl_low.Dma(len=2, stage=0))),
    (
      "dma",
      () => ignore(@edsl_low.Dma(len=3, stage=1).run([1.0], staging=[0.0])),
    ),
    (
      "dma",
      () => ignore(@edsl_low.Dma(len=1, stage=2).run([1.0], staging=[0.0])),
    ),
    ("db", () => ignore(@edsl_low.DoubleBuffer(0))),
    ("ntf_pack", () => ignore(@edsl_low.NtfPack(k, onto=k, tile=0))),
    ("ntf_tcore", () => ignore(@edsl_low.NtfTcore(core4(), x=[1.0], y=[1.0]))),
    ("scratch", () => @edsl_low.Scratch(1.0).run([1.0], into=[])),
    ("logtab", () => ignore(@edsl_low.LogTab(lo=1.0, hi=2.0, n=4).run(0.0))),
    ("sypack", () => ignore(@edsl_low.SyPack([1.0, 2.0]))),
    ("sypack", () => ignore(@edsl_low.SyPack([1.0]).run([1.0, 2.0]))),
    ("bsr", () => ignore(@edsl_low.BlockSparse(v, n=2, block=1))),
    ("bsr", () => ignore(@edsl_low.BlockSparse([1.0], n=1, block=2))),
    ("bsr", () => ignore(@edsl_low.BlockSparse([1.0], n=1, block=1).run(v))),
    // 前驅編號不小於節點：不是拓撲序
    (
      "dirty",
      () => {
        ignore(
          @edsl_low.Dirty(
            [[0]],
            weight=[[1.0]],
            bias=[0.0],
            value=[0.0],
            set=(0, 1.0),
          ),
        )
      },
    ),
    ("zview", () => ignore(@edsl_low.ZSlice(at=-1, len=1))),
    (
      "zview",
      () => {
        ignore(
          @edsl_low.ZSlice(at=2, len=2).run(@edsl_low.ZView(v, off=0, len=3)),
        )
      },
    ),
    ("sram", () => ignore(@edsl_low.Sram([2], addrs=2, cap=1))),
    ("sram", () => ignore(@edsl_low.Sram([0], addrs=1, cap=-1))),
    ("fuse", () => ignore(@edsl_low.Fuse(x => x, after=x => x, probe=[]))),
    ("tile", () => ignore(@edsl_low.Tile(0))),
    ("tile", () => ignore(@edsl_low.Tile(1).run([1.0], [1.0, 2.0], n=1))),
    ("pim", () => ignore(@edsl_low.Pim(0))),
    ("ntf_sched", () => ignore(@edsl_low.NtfSched(eye, onto=@markov.idn(3)))),
    ("ntf_sched", () => ignore(@edsl_low.NtfSched(eye, onto=eye, tile=0))),
  ]
  for i, c in cases {
    assert_eq(refused(c.1), c.0, msg="第 \{i} 例")
  }
}

///|
test "零拷貝語法：run 與來源共享緩衝" {
  let k = @markov.random_kernel(3, 4, 188)
  let r = @edsl_low.Reinterpret(rows=6, cols=2).run(k)
  assert_true(physical_equal(r.buf, k.buf))
  let v = @edsl_low.View(row=1).run(k)
  assert_true(physical_equal(v.buf, k.buf))
  assert_eq(v.len, 4)
  let w = @markov.Migrate(at=(1, 1), size=(2, 2)).run(k)
  assert_true(@edsl_low.iface_release(w).run())
}

///|
test "ntf_tcore：不物化等值，流量比為正" {
  let (res, ratio) = @edsl_low.NtfTcore(core4(), x=[1.0, 0.0, 0.0, 0.0], y=[
    0.0, 1.0, 0.0, 0.0,
  ]).run()
  assert_true(res.abs() < 1.0e-9 && ratio > 0.0)
}

///|
test "rewrite：保義且消去單位" {
  let e = @edsl_low.EAtom(@markov.random_kernel(3, 2, 186)) * @edsl_low.EId(3)
  let out = @edsl_low.Rewrite(e).run()
  check_kernel(@edsl_low.eval(out), @edsl_low.eval(e), 1.0e-12)
  assert_eq(@edsl_low.expr_size(out), 1)
}

///|
test "T2-edsl 底層語法的 run 語意" {
  let arr = Array::makei(8, i => (i * 8).to_double())
  let (hit, miss) = @edsl_low.CacheLine(arr, lines=2, window=2).run()
  assert_true(hit > 0.0 && hit + miss > 0.999)
  let out = @edsl_low.Dma(len=6, stage=3).run(arr, staging=Array::make(4, -1.0))
  assert_true(out.length() == 6 && out[5] == arr[5])
  let spec = @edsl_low.DoubleBuffer(3)
  let buf = spec.run()
  @edsl_low.write_active(buf, 0, 1.5)
  @edsl_low.swap_buf(buf)
  check_close(buf.back[0], 1.5, 1.0e-12)
  // 描述可重複執行，每次給獨立緩衝
  check_close(spec.run().front[0], 0.0, 1.0e-12)
}

///|
test "T3-DSL 底層語法的 run：就地寫入、查表、半存儲" {
  let y = [1.0, 1.0]
  @edsl_low.Scratch(0.5).run([1.0, 2.0], into=y)
  assert_eq(y, [1.5, 2.0])
  check_close(
    @edsl_low.LogTab(lo=1.0, hi=2.0, n=64).run(1.5),
    @math.ln(1.5),
    1.0e-4,
  )
  assert_eq(@edsl_low.SyPack([1.0, 0.5, 2.0]).run([1.0, 1.0]), [1.5, 2.5])
}

///|
test "T4-DSL1 底層語法的 run 語意" {
  let full = [
    1.0, 2.0, 0.0, 0.0, 3.0, 4.0, 0.0, 0.0, 0.0, 0.0, 5.0, 6.0, 0.0, 0.0, 7.0, 8.0,
  ]
  let y = @edsl_low.BlockSparse(full, n=4, block=2).run([1.0, 2.0, 3.0, 4.0])
  assert_eq(y, [5.0, 11.0, 39.0, 53.0])
  let out = @edsl_low.Dirty(
    [[], [0], [1]],
    weight=[[], [2.0], [3.0]],
    bias=[1.0, 0.5, -1.0],
    value=[1.0, 2.5, 6.5],
    set=(1, 4.0),
  ).run()
  assert_eq(out, [1.0, 4.0, 11.0])
  let v = @edsl_low.ZView([1.0, 2.0, 3.0, 4.0], off=0, len=3)
  let sub = @edsl_low.ZSlice(at=1, len=2).run(v)
  assert_true(physical_equal(sub.buf, v.buf))
  assert_eq(@edsl_low.zget(sub, 0), 2.0)
}

///|
test "T5-DSL1 底層語法的 run 語意" {
  assert_eq(@edsl_low.Sram([0, 1, 0, 1, 1], addrs=2, cap=1).run(), 3)
  assert_eq(@edsl_low.Sram([0, 1, 0], addrs=2, cap=9).run(), 3)
  assert_eq(@edsl_low.Sram([0, 1, 0], addrs=2, cap=0).run(), 0)
  let fused = @edsl_low.Fuse(x => x + 1.0, after=x => x * 2.0)
  assert_eq(fused.run([1.0, 2.0]), [4.0, 6.0])
  let ab = @edsl_low.Tile(1).run(
    [1.0, 2.0, 3.0, 4.0],
    [5.0, 6.0, 7.0, 8.0],
    n=2,
  )
  assert_eq(ab, [19.0, 22.0, 43.0, 50.0])
  assert_eq(@edsl_low.Pim(2).run([1.0, 2.0, 3.0, 4.0, 5.0]), [9.0, 6.0])
  let k = @markov.random_kernel(4, 4, 19)
  let (_, q) = @markov.orth_factor(k)
  let (gap, lanes) = @edsl_low.NtfSched(k, onto=q, tile=2).run()
  check_close(gap, 0.0, 1.0e-12)
  check_close(lanes, 1.0, 1.0e-12)
}
