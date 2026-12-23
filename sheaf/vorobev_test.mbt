// 沃羅比約夫定理：語境邊緣能否黏合；貝爾型憑證與最小衝突核

///|
/// 斷言有聯合：團邊緣沿樹黏合後，每個語境的邊緣都復原。
fn assert_glues(ctx : Array[@markov.Potential], msg~ : String) -> Unit raise {
  guard @sheaf.glue_marginals(ctx) is Joint(bags) else {
    fail("應有聯合：\{msg}")
  }
  let n = bags.fold(init=0, (m, b) => {
    b.vars.fold(init=m, (m, v) => if v >= m { v + 1 } else { m })
  })
  // 團族有連結樹 ⟹ IPFP 一輪即為該聯合；它必須再現原語境
  let p = @sheaf.ipfp(bags, n~, sweeps=1)
  assert_true(@sheaf.ipfp_marginal_residual(p, bags) < 1.0e-8, msg~)
  assert_true(@sheaf.ipfp_marginal_residual(p, ctx) < 1.0e-8, msg~)
}

///|
/// 斷言無聯合：憑證 y 獨立代回，違反量為正。
fn assert_contextual(
  ctx : Array[@markov.Potential],
  msg~ : String,
) -> Unit raise {
  guard @sheaf.glue_marginals(ctx) is Contextual(y) else {
    fail("應無聯合：\{msg}")
  }
  assert_true(@sheaf.bell_violation(ctx, y) > 1.0e-10, msg~)
}

///|
/// 環 0—1—…—(n−1)—0，邊 k 的相關係數為 e[k]。
fn ring(e : Array[Double]) -> Array[@markov.Potential] {
  let n = e.length()
  e.mapi((k, x) => {
    if k == n - 1 {
      @sheaf.correlated(0, k, x)
    } else {
      @sheaf.correlated(k, k + 1, x)
    }
  })
}

///|
/// 環的切割不等式（與求解器無關的解析判準）：聯合存在 ⟺ 對每個奇數子集 F，
/// Σ_{k∉F} e_k − Σ_{k∈F} e_k ≤ n − 2。左側最大值：全取 |e_k|，負號個數為偶時
/// 還要翻轉絕對值最小的一條。回傳 (n − 2) − 左側最大值。
fn ring_slack(e : Array[Double]) -> Double {
  let sum = e.fold(init=0.0, (s, x) => s + x.abs())
  let least = e.fold(init=1.0, (m, x) => if x.abs() < m { x.abs() } else { m })
  let odd = e.filter(x => x < 0.0).length() % 2 == 1
  (e.length() - 2).to_double() - sum + (if odd { 0.0 } else { 2.0 * least })
}

///|
test "T4-vorobev-1a 連結樹情境：兩兩相容即可黏合，稠密對照一致" {
  let (ab, bc) = (
    @markov.Potential([0, 1], [0.3, 0.1, 0.2, 0.4]),
    @markov.Potential([1, 2], [0.1, 0.45, 0.3, 0.15]),
  )
  assert_glues([ab, bc], msg="鏈")
  let dense = @sheaf.glue_along_tree(
    [ab, bc].map(p => @markov.Kernel::flat(rows=1, cols=4, p.lo)),
    [0b011, 0b110],
    [0, 1],
  )
  let p = @sheaf.ipfp([ab, bc], n=3, sweeps=1)
  close4(@markov.max_diff(p.joint(), dense), 0.0, 1.0e-12)
}

///|
test "T4-vorobev-1b 三角環：兩兩相容而無聯合" {
  let odd = ring([-1.0, -1.0, -1.0])
  for i in 0..<3 {
    assert_glues([odd[i], odd[(i + 1) % 3]], msg="任兩個語境相容")
  }
  assert_contextual(odd, msg="三個變數不可能兩兩相異")
  // 舊的函式性證書對此類帶噪矛盾無能為力；此處判定是完整的
  assert_contextual(ring([-0.4, -0.4, -0.4]), msg="和 < −1")
  assert_glues(ring([-0.3, -0.3, -0.3]), msg="和 > −1")
}

///|
test "T4-vorobev-2 判定與環的切割不等式一致（隨機 400 例，n = 3..8）" {
  let draw = @markov.random_kernel(400, 9, 20261)
  let mut yes = 0
  let mut no = 0
  for t in 0..<400 {
    let n = 3 + t % 6
    let e = Array::makei(n, k => {
      // 幅度偏大，使兩種答案都常見；符號取自另一格的低位
      let u = @markov.at(draw, t, k) * 9.0
      let size = 1.0 - (u - u.floor()) * 0.6
      if (u * 1024.0).floor().to_int() % 2 == 0 {
        size
      } else {
        -size
      }
    })
    let slack = ring_slack(e)
    if slack.abs() < 1.0e-6 {
      continue
    }
    if slack > 0.0 {
      yes += 1
      assert_glues(ring(e), msg="第 \{t} 例")
    } else {
      no += 1
      assert_contextual(ring(e), msg="第 \{t} 例")
    }
  }
  assert_true(
    yes > 50 && no > 50,
    msg="兩種答案都要測到：\{yes}/\{no}",
  )
}

///|
test "T4-vorobev-3 CHSH：門檻恰在 E = 1/2，量子值 √2/2 違反" {
  // A₀=0 A₁=1 B₀=2 B₁=3；E₀₀=E₀₁=E₁₀=e、E₁₁=−e，局域模型要求 4e ≤ 2
  let chsh = e => {
    [
      @sheaf.correlated(0, 2, e),
      @sheaf.correlated(0, 3, e),
      @sheaf.correlated(1, 2, e),
      @sheaf.correlated(1, 3, -e),
    ]
  }
  assert_glues(chsh(0.5 - 1.0e-6), msg="門檻內")
  assert_contextual(chsh(0.5 + 1.0e-6), msg="門檻外")
  let quantum = chsh(0.5.sqrt())
  assert_contextual(quantum, msg="量子")
  // 憑證即貝爾不等式：四個語境缺一不可
  assert_eq(@sheaf.conflict_contexts(quantum), Some([0, 1, 2, 3]))
}

///|
test "T4-vorobev-3 兩兩不相容：憑證是分離集上的差" {
  // 語境 0 說 P(x1=1)=1/2，語境 2 說 1/4；語境 1 無關
  let ctx = [
    @sheaf.correlated(0, 1, 0.2),
    @sheaf.correlated(3, 4, 0.7),
    @markov.Potential([1, 2], [0.5, 0.125, 0.25, 0.125]),
  ]
  guard @sheaf.glue_marginals(ctx) is Contextual(y) else {
    fail("應無聯合")
  }
  close4(@sheaf.bell_violation(ctx, y), 0.25, 1.0e-12)
  assert_eq(@sheaf.conflict_contexts(ctx), Some([0, 2]))
}

///|
test "T4-vorobev-4 函式性矛盾（原 T-pf-5）：B=A、C=A 而 B≠C" {
  let (ab, ac) = (@sheaf.correlated(0, 1, 1.0), @sheaf.correlated(0, 2, 1.0))
  assert_glues([ab, ac, @sheaf.correlated(1, 2, 1.0)], msg="B=C 不誤報")
  assert_contextual([ab, ac, @sheaf.correlated(1, 2, -1.0)], msg="B≠C")
  // BC 側含額外變數（A 或 D）：聯合存在時不得誤判
  let j = @markov.Kernel(rows=1, cols=16, (_, x) => {
    if (x & 7) == 0 || (x & 7) == 7 {
      0.25
    } else {
      0.0
    }
  })
  let bad = @markov.Kernel(rows=1, cols=16, (_, x) => {
    if ((x >> 1) & 1) != ((x >> 2) & 1) {
      0.125
    } else {
      0.0
    }
  })
  let table = (joint, mask) => {
    let k = @markov.restrict(joint, 15, mask)
    @markov.Potential::of_mask(
      mask,
      Array::makei(k.cols, c => @markov.at(k, 0, c)),
    )
  }
  for mask in [6, 14, 7, 15] {
    assert_glues([ab, ac, table(j, mask)], msg="遮罩 \{mask}")
  }
  for mask in [6, 14] {
    assert_contextual([ab, ac, table(bad, mask)], msg="遮罩 \{mask}")
  }
}

///|
test "T4-vorobev-4 規模：100 節點網路中找出埋藏的矛盾環" {
  // 長鏈 0—1—…—99 加跨距 2 的弦（處處帶迴圈），相關 0.9 / 0.81 皆相容；
  // 另在節點 40..46 埋一條符號為奇的環：40—43—46—40
  let ctx : Array[@markov.Potential] = []
  for v in 0..<99 {
    ctx.push(@sheaf.correlated(v, v + 1, 0.9))
  }
  for v in 0..<49 {
    ctx.push(@sheaf.correlated(2 * v, 2 * v + 2, 0.81))
  }
  assert_glues(ctx, msg="無矛盾")
  let first = ctx.length()
  ctx.push(@sheaf.correlated(40, 43, -0.6))
  ctx.push(@sheaf.correlated(43, 46, -0.6))
  ctx.push(@sheaf.correlated(40, 46, -0.6))
  assert_contextual(ctx, msg="有矛盾")
  guard @sheaf.conflict_contexts(ctx) is Some(core) else { fail("應有核") }
  // 核自身矛盾，去掉任一項即相容
  let pick = (ids : Array[Int32]) => ids.map(k => ctx[k])
  assert_contextual(pick(core), msg="核")
  for k in core {
    assert_glues(pick(core.filter(i => i != k)), msg="去掉 \{k}")
  }
  assert_true(core.any(k => k >= first) && core.length() <= 8)
}

///|
test "panic glue_marginals 拒絕非機率表" {
  ignore(@sheaf.glue_marginals([@markov.Potential([0], [0.5, 0.6])]))
}

///|
test "T4-vorobev-4 最省修復：三個奇環共用一條邊時只撤那條，提高代價則改撤三條" {
  // 邊 0 = (0,1) 反相關；其餘皆強正相關，經 2、3、4 各成一個奇環
  let ctx = [@sheaf.correlated(0, 1, -0.9)]
  for v in 2..<5 {
    ctx.push(@sheaf.correlated(0, v, 0.9))
    ctx.push(@sheaf.correlated(1, v, 0.9))
  }
  assert_contextual(ctx, msg="矛盾")
  assert_eq(@sheaf.repair_contexts(ctx), [0])
  let cost = [5.0, 1.0, 2.0, 2.0, 1.0, 1.0, 2.0]
  let cut = @sheaf.repair_contexts(ctx, cost~)
  cut.sort()
  assert_eq(cut, [1, 4, 5])
  assert_glues(
    Array::makei(7, k => k).filter(k => !cut.contains(k)).map(k => ctx[k]),
    msg="撤回後",
  )
  assert_eq(@sheaf.repair_contexts(ctx[1:].to_owned()), [])
}
