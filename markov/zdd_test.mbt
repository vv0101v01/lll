// 零抑制二元決策圖（ZDD）定理 T-zdd-1..10

///|
test "T-zdd-1 正準形式：不同建構路徑同節點 id；零抑制消去 hi=⊥" {
  let z = @markov.Zdd(4)
  // {∅} ∪ {{0}} 之建構：先 union 兩單例 vs 直接 zdd_node(0, 1, 1)
  let a = @markov.zdd_node(z, 0, 1, 1) // lo={∅}, hi={∅} → {∅, {0}}
  let b = @markov.zdd_union(z, 1, @markov.zdd_of_mask(z, 0b0001))
  assert_eq(a, b) // 唯一表命中 → 同一 id（正準）
  // 零抑制：{0} 之 ZDD 不含 hi 分支空節點；空族建構亦簡化
  let s = @markov.zdd_of_mask(z, 0b0001)
  assert_true(s >= 2, msg="非平凡節點")
  // 空族：zdd_of_mask(0) = {∅}（mask=0 → 空集本身）
  assert_eq(@markov.zdd_of_mask(z, 0), 1)
  // 重複 union 冪等
  let u = @markov.zdd_union(z, s, s)
  assert_eq(u, s)
}

///|
test "T-zdd-2 計數：zdd_count = |F| 與顯式枚舉一致" {
  let z = @markov.Zdd(4)
  let masks = [0b0001, 0b0010, 0b0011, 0b0111, 0b1000]
  let r = @markov.zdd_of_masks(z, masks)
  assert_eq(@markov.zdd_count(z, r), 5)
  let got = @markov.zdd_to_masks(z, r)
  assert_eq(got.length(), 5)
  // 枚舉集合 = 原始集合（排序後比較）
  let a = Array::makei(got.length(), fn(i) { got[i] })
  let b = Array::makei(masks.length(), fn(i) { masks[i] })
  a.sort()
  b.sort()
  for i in 0..<5 {
    assert_eq(a[i], b[i])
  }
  // 空族計數 0、單位族計數 1
  assert_eq(@markov.zdd_count(z, 0), 0)
  assert_eq(@markov.zdd_count(z, 1), 1)
}

///|
test "T-zdd-3 加權計數：ZDD 遞迴 = 顯式求和" {
  let z = @markov.Zdd(4)
  let masks = [0b0001, 0b0101, 0b1001, 0b1111]
  let r = @markov.zdd_of_masks(z, masks)
  let w = [0.3, 0.7, 1.5, 2.0]
  let mut direct = 0.0
  for m in masks {
    let mut p = 1.0
    for i in 0..<4 {
      if ((m >> i) & 1) == 1 {
        p = p * w[i]
      }
    }
    direct = direct + p
  }
  check_close(@markov.zdd_weighted(z, r, w), direct, 1.0e-12)
  // 全族 2^4=16 集合之加權和 = Π(1 + w_i)
  let all = @markov.zdd_of_masks(z, Array::makei(16, fn(t) { t }))
  assert_eq(@markov.zdd_count(z, all), 16)
  let prod = (1.0 + w[0]) * (1.0 + w[1]) * (1.0 + w[2]) * (1.0 + w[3])
  check_close(@markov.zdd_weighted(z, all, w), prod, 1.0e-12)
}

///|
test "T-zdd-4 布林代數：union/inter/diff 成員判定一致" {
  let z = @markov.Zdd(4)
  let fa = @markov.zdd_of_masks(z, [0b0001, 0b0011, 0b0111])
  let fb = @markov.zdd_of_masks(z, [0b0011, 0b0010])
  let u = @markov.zdd_union(z, fa, fb)
  let i = @markov.zdd_inter(z, fa, fb)
  let d = @markov.zdd_diff(z, fa, fb)
  assert_eq(@markov.zdd_count(z, u), 4) // {1,3,7,2}
  assert_eq(@markov.zdd_count(z, i), 1) // {3}
  assert_eq(@markov.zdd_count(z, d), 2) // {1,7}
  // 成員判定
  assert_true(@markov.zdd_member(z, u, 0b0111), msg="7 ∈ union")
  assert_true(@markov.zdd_member(z, i, 0b0011), msg="3 ∈ inter")
  assert_true(!@markov.zdd_member(z, i, 0b0111), msg="7 ∉ inter")
  assert_true(@markov.zdd_member(z, d, 0b0001), msg="1 ∈ diff")
  assert_true(!@markov.zdd_member(z, d, 0b0011), msg="3 ∉ diff")
  // 包含 ∅ 的差集：去掉 {∅}
  let fe = @markov.zdd_union(z, 1, fa)
  let de = @markov.zdd_diff(z, fe, 1)
  assert_eq(@markov.zdd_count(z, de), 3)
  assert_true(!@markov.zdd_member(z, de, 0), msg="∅ 已移除")
  // 節點數壓縮：並集小於等於節點預算（不爆炸）
  assert_true(@markov.zdd_nodes(z) < 40, msg="ZDD 節點數受控")
}

///|
test "T-zdd-6 正交特化：Shannon 分解互斥、計數可加、加權可加" {
  let z = @markov.Zdd(4)
  let masks = [0b0001, 0b0011, 0b0101, 0b0111, 0b1001]
  let r = @markov.zdd_of_masks(z, masks)
  let w = [0.5, 1.5, 0.25, 2.0]
  assert_true(@markov.zdd_orth_witness(z, r, 0, w), msg="v=0 正交見證")
  assert_true(@markov.zdd_orth_witness(z, r, 1, w), msg="v=1 正交見證")
  // 明確檢查 Shannon：F₁ 之遮罩全部含 v 位元（hi 分支）
  let (f0, f1) = @markov.zdd_orth_decomp(z, r, 1)
  assert_eq(@markov.zdd_count(z, f0) + @markov.zdd_count(z, f1), 5)
  // F₀ 全不含 v；F₁ 為剔除 v 後之族（亦不含 v）——提升 v 才還原原 hi 分支
  for s in @markov.zdd_to_masks(z, f0) {
    assert_true(((s >> 1) & 1) == 0, msg="lo 分支不含 v")
  }
  for s in @markov.zdd_to_masks(z, f1) {
    assert_true(((s >> 1) & 1) == 0, msg="hi 分支已剔除 v")
  }
  // 提升檢驗：{t | 1 : t ∈ F₁} ∪ F₀ = F 之成員集合
  let mut cnt = 0
  for m in [0b0001, 0b0011, 0b0101, 0b0111, 0b1001] {
    let in_f0 = ((m >> 1) & 1) == 0 && @markov.zdd_member(z, f0, m)
    let in_f1 = ((m >> 1) & 1) == 1 &&
      @markov.zdd_member(z, f1, m & (0x7fffffff ^ 2))
    if in_f0 || in_f1 {
      cnt = cnt + 1
    }
  }
  assert_eq(cnt, 5)
}

///|
test "T-zdd-7 對偶特化：對合、補數計數、容斥與配對補數恆等" {
  let z = @markov.Zdd(4)
  let fa = @markov.zdd_of_masks(z, [0b0001, 0b0011, 0b0111])
  let fb = @markov.zdd_of_masks(z, [0b0011, 0b0010, 0b1111])
  assert_true(@markov.zdd_dual_witness(z, fa, fb), msg="對偶見證")
  // 明確補數：|F| = 3 → |~F| = 13
  let da = @markov.zdd_dual(z, fa)
  assert_eq(@markov.zdd_count(z, da), 13)
  assert_true(@markov.zdd_member(z, da, 0b1111), msg="全集在補族")
  assert_true(!@markov.zdd_member(z, da, 0b0011), msg="F 成員不在補族")
  // 對合回原節點 id
  assert_eq(@markov.zdd_dual(z, da), fa)
}

///|
test "T-zdd-8 商特化：纖維界、投影性質、截面恆等" {
  let z = @markov.Zdd(4)
  // F = {{0}, {0,1}, {0,1,2}}：含 v=1 者 {0,1}、{0,1,2}；不含者 {0}
  let r = @markov.zdd_of_masks(z, [0b0001, 0b0011, 0b0111])
  assert_true(@markov.zdd_quotient_witness(z, r, 1), msg="v=1 商見證")
  let q = @markov.zdd_quotient(z, r, 1)
  // F/v = {{0},{0,2},{0}} = {{0},{0,2}} → 2 個
  assert_eq(@markov.zdd_count(z, q), 2)
  // 截面：v=3 不在任何成員 → F/3 = F（同節點 id）
  assert_true(@markov.zdd_quotient_witness(z, r, 3), msg="v=3 截面")
  assert_eq(@markov.zdd_quotient(z, r, 3), r)
}

///|
/// 族（位元向量：第 m 位 = 遮罩 m ∈ F）→ 升冪遮罩陣列。
fn family_masks(bits : Int32) -> Array[Int32] {
  let out : Array[Int32] = []
  for m in 0..<8 {
    if ((bits >> m) & 1) == 1 {
      out.push(m)
    }
  }
  out
}

///|
test "T-zdd-4 窮舉回歸：n=3 全部族對之 ∪ ∩ \\ 與顯式集合運算一致" {
  let z = @markov.Zdd(3)
  let ids = Array::makei(256, fn(f) { @markov.zdd_of_masks(z, family_masks(f)) })
  for f in 0..<256 {
    for g in 0..<256 {
      assert_eq(@markov.zdd_union(z, ids[f], ids[g]), ids[f | g])
      assert_eq(@markov.zdd_inter(z, ids[f], ids[g]), ids[f & g])
      assert_eq(@markov.zdd_diff(z, ids[f], ids[g]), ids[f & (255 ^ g)])
    }
  }
}

///|
test "T-zdd-4 回歸：宇宙外位元必不屬於任何成員" {
  let z = @markov.Zdd(3)
  let r = @markov.zdd_of_masks(z, [0b100, 0b111])
  assert_true(@markov.zdd_member(z, r, 0b100))
  assert_false(@markov.zdd_member(z, r, 0b1100))
  assert_false(@markov.zdd_member(z, r, 0b1111))
  assert_false(@markov.zdd_member(z, r, -1))
}

///|
test "T-zdd-2 回歸：zdd_to_masks 升冪" {
  let z = @markov.Zdd(3)
  let r = @markov.zdd_of_masks(z, [0b100, 0b001, 0b111, 0b010, 0])
  assert_eq(@markov.zdd_to_masks(z, r), [0, 1, 2, 4, 7])
}

///|
/// xorshift 產生的可重現亂數，值域 [0, 1)。
fn rng(seed : UInt32) -> () -> Double {
  let mut s = seed
  () => {
    s = s ^ (s << 13)
    s = s ^ (s >> 17)
    s = s ^ (s << 5)
    s.to_double() / 4294967296.0
  }
}

///|
test "T-zdd-4/7/8 隨機族：四種運算、補族、投影皆等於逐集合定義" {
  let next = rng(20261224)
  for _ in 0..<60 {
    let z = @markov.Zdd(6)
    let (a, b) = (
      Array::makei(64, _ => next() < 0.3),
      Array::makei(64, _ => next() < 0.5),
    )
    let build = (f : Array[Bool]) => {
      @markov.zdd_of_masks(z, [ for m in 0..<64 if f[m] => m ])
    }
    let (fa, fb) = (build(a), build(b))
    // 正準形式：同一族必得同一節點
    let same = (got, want) => assert_eq(got, build(want))
    same(@markov.zdd_union(z, fa, fb), Array::makei(64, m => a[m] || b[m]))
    same(@markov.zdd_inter(z, fa, fb), Array::makei(64, m => a[m] && b[m]))
    same(@markov.zdd_diff(z, fa, fb), Array::makei(64, m => a[m] && !b[m]))
    same(@markov.zdd_dual(z, fa), Array::makei(64, m => !a[m]))
    let v = (next() * 6.0).to_int()
    let bit = 1 << v
    same(
      @markov.zdd_quotient(z, fa, v),
      Array::makei(64, m => (m & bit) == 0 && (a[m] || a[m | bit])),
    )
    let (f0, f1) = @markov.zdd_orth_decomp(z, fa, v)
    same(f0, Array::makei(64, m => (m & bit) == 0 && a[m]))
    same(f1, Array::makei(64, m => (m & bit) == 0 && a[m | bit]))
  }
}

///|
test "T-zdd-3/9 帶 w̄ 的加權計數與全部後驗 = 逐集合求和" {
  let next = rng(77)
  for _ in 0..<40 {
    let z = @markov.Zdd(6)
    let members = [ for m in 0..<64 if next() < 0.4 => m ]
    let root = @markov.zdd_of_masks(z, members)
    let (w, out) = (Array::makei(6, _ => next()), Array::makei(6, _ => next()))
    let mut total = 0.0
    let mass = Array::make(6, 0.0)
    for m in members {
      let mut p = 1.0
      for v in 0..<6 {
        p = p * (if ((m >> v) & 1) == 1 { w[v] } else { out[v] })
      }
      total += p
      for v in 0..<6 {
        if ((m >> v) & 1) == 1 {
          mass[v] += p
        }
      }
    }
    check_close(@markov.zdd_weighted(z, root, w, out~), total, 1.0e-12)
    let (got, each) = @markov.zdd_marginals(z, root, w, out~)
    check_close(got, total, 1.0e-12)
    for v in 0..<6 {
      check_close(each[v], mass[v], 1.0e-12)
    }
  }
}

///|
test "T-zdd-7 規模：60 變數的補族不枚舉，計數精確到 2^60" {
  let z = @markov.Zdd(60)
  let f = @markov.zdd_cube(z, yes=[3, 17], no=[40])
  assert_eq(@markov.zdd_count(z, f), 1L << 57)
  let g = @markov.zdd_dual(z, f)
  assert_eq(@markov.zdd_count(z, g), (1L << 60) - (1L << 57))
  assert_eq(@markov.zdd_dual(z, g), f)
  // 節點數線性，而非 2^60
  assert_true(@markov.zdd_nodes(z) < 400)
  // 共享子圖只分解一次：冪集的投影立即得到
  assert_eq(
    @markov.zdd_quotient(z, @markov.zdd_cube(z), 59),
    @markov.zdd_cube(z, no=[59]),
  )
}

///|
test "zdd 邊界：空族、單位族、矛盾方體" {
  let z = @markov.Zdd(3)
  assert_eq(@markov.zdd_cube(z, yes=[1], no=[1]), 0)
  assert_eq(@markov.zdd_cube(z, no=[0, 1, 2]), 1)
  let half = [0.5, 0.5, 0.5]
  assert_eq(@markov.zdd_marginals(z, 0, half, out=half), (0.0, [0.0, 0.0, 0.0]))
  assert_eq(
    @markov.zdd_marginals(z, 1, half, out=half),
    (0.125, [0.0, 0.0, 0.0]),
  )
}

///|
test "T-zdd-10 碰集對偶：b(F) 與定義逐一比對，b(b(F)) = F 的極小成員" {
  let n = 5
  let u = @markov.random_kernel(40, 8, 91)
  let minimal = (f : Array[Int32]) => {
    f.filter(s => !f.any(t => t != s && (t & s) == t))
  }
  for round in 0..<40 {
    let z = @markov.Zdd(n)
    let fam = Array::makei(1 + round % 7, c => {
      (@markov.at(u, round, c) * 1.0e6).to_int() % 31 + 1
    })
    let root = @markov.zdd_of_masks(z, fam)
    let hits = [ for t in 0..<32 if fam.all(s => (s & t) != 0) => t ]
    let dual = @markov.zdd_blocker(z, root)
    assert_eq(@markov.zdd_to_masks(z, dual), minimal(hits))
    let back = @markov.zdd_blocker(z, dual)
    assert_eq(back, @markov.zdd_of_masks(z, minimal(fam)))
    // 最省成員 = 列舉後取最小
    let cost = Array::makei(n, k => @markov.at(u, round, k) + 0.1)
    let price = (t : Int32) => {
      @markov.mask_bits(t).fold(init=0.0, (a, k) => a + cost[k])
    }
    let best = hits.fold(init=1.0 / 0.0, (a, t) => {
      if price(t) < a {
        price(t)
      } else {
        a
      }
    })
    let got = @markov.zdd_cheapest(z, dual, cost).unwrap()
    check_close(got.fold(init=0.0, (a, k) => a + cost[k]), best, 1.0e-12)
  }
  // 邊界：空族的碰集是 ∅；含 ∅ 的族沒有碰集
  let z = @markov.Zdd(3)
  assert_eq(@markov.zdd_blocker(z, 0), 1)
  assert_eq(@markov.zdd_blocker(z, @markov.zdd_of_masks(z, [0b000, 0b011])), 0)
  assert_eq(@markov.zdd_cheapest(z, 0, [1.0, 1.0, 1.0]), None)
}

///|
test "T-zdd-10 規模：1000 個互斥三元組有 3^1000 個極小碰集，圖只有 3000 節點" {
  let z = @markov.Zdd(3000)
  let fam = Array::makei(1000, i => {
      @markov.zdd_set(z, [3 * i, 3 * i + 1, 3 * i + 2])
    })
    .rev()
    .fold(init=0, (f, s) => @markov.zdd_union(z, s, f))
  let dual = @markov.zdd_blocker(z, fam)
  // 每組恰取一個：成本為各組最小值之和
  let cost = Array::makei(3000, k => 1.0 + (k * 7 % 3).to_double())
  let cut = @markov.zdd_cheapest(z, dual, cost).unwrap()
  assert_eq(cut.length(), 1000)
  assert_true(cut.all(k => k * 7 % 3 == 0))
}
