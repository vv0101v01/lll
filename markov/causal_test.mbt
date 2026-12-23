// 因果干預截斷與反事實孿生圖（T-cf-1..4）

///|
/// 混淆模型：Z→X、Z→Y、X→Y（confounder 例）之二元 CPD 三元組。
fn conf_model() -> (@markov.Dag, Array[@markov.Kernel]) {
  let dag = @markov.Dag(n=3, [(0, 2), (0, 1), (1, 2)]) // 0=Z, 1=X, 2=Y
  let pz = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.4
    } else {
      0.6
    }
  })
  // X | Z：Z=0 → P(X=1)=0.2；Z=1 → P(X=1)=0.8
  let px = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.8 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  // Y | (X, Z)，父升序 [0,1] 故 row = z + 2x：P(Y=1) = 0.1 + 0.5x + 0.3z（截斷在 [0,1]）
  let py = @markov.Kernel(rows=4, cols=2, fn(r, v) {
    let z = r % 2
    let x = r / 2
    let p = 0.1 + 0.5 * x.to_double() + 0.3 * z.to_double()
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  (dag, [pz, px, py])
}

///|
test "T-cf-1 截斷 = 圖手術：衰減 CPD 與刪入邊同聯合" {
  let (dag, cpds) = conf_model()
  check_close(@markov.do_truncation_residual(dag, cpds, 1, 1), 0.0, 1.0e-12)
  check_close(@markov.do_truncation_residual(dag, cpds, 1, 0), 0.0, 1.0e-12)
  check_close(@markov.do_truncation_residual(dag, cpds, 0, 1), 0.0, 1.0e-12)
  // 手術圖確實刪除了入邊
  let g2 = @markov.graph_surgery(dag, 1)
  assert_eq(g2.par[1].length(), 0)
  assert_eq(g2.par[2].length(), 2) // Y 之父 (X, Z) 皆保留
}

///|
test "T-cf-2 後門調整：Σ_z P(y|x,z)P(z) = P(y|do(x))（無混淆時 Σ 退化）" {
  let (dag, cpds) = conf_model()
  // do(X=1)：截斷模型上讀 P(Y=1)（全邊緣 Y）
  let jd = @markov.do_truncate(dag, cpds, 1, 1)
  let my = @markov.restrict(jd, jd.cols - 1, 1 << 2)
  let p_do = @markov.at(my, 0, 1) // rank 打包：單變數表索引 = 值
  // 後門調整（Z 為合法後門集）
  let adj = @markov.backdoor_adjust(dag, cpds, 1, 1, 2, [0])
  check_exact(adj, p_do, 1.0e-12)
  check_exact(@markov.cf_query(dag, cpds, 2, pin=[(1, 1)]), p_do, 1.0e-12)
  // 反之不調整（z 為空）會有混淆偏差，等於觀測條件機率
  let naive = @markov.backdoor_adjust(dag, cpds, 1, 1, 2, [])
  assert_true((naive.lo - p_do).abs() > 1.0e-3, msg="混淆偏差存在")
  check_exact(@markov.cf_query(dag, cpds, 2, given=[(1, 1)]), naive.lo, 1.0e-12)
  // 無混淆模型：X → Y 單邊
  let dag2 = @markov.Dag(n=2, [(0, 1)])
  let px = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.5
    } else {
      0.5
    }
  })
  let py = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.7 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let adj2 = @markov.backdoor_adjust(dag2, [px, py], 0, 1, 1, [])
  check_exact(adj2, 0.7, 1.0e-12)
}

///|
test "T-cf-3 孿生圖一致：事實邊緣 = 原聯合、反事實邊緣 = 截斷聯合" {
  let (dag, cpds) = conf_model()
  check_close(@markov.twin_consistency_residual(dag, cpds, 0, 0), 0.0, 1.0e-12)
  check_close(
    @markov.twin_consistency_residual(dag, cpds, 1 << 1, 1 << 1),
    0.0,
    1.0e-12,
  )
  // 孿生聯合本身為分佈
  let tw = @markov.twin_joint(dag, cpds, 1 << 1, 1 << 1)
  assert_true(@markov.is_stochastic(tw), msg="孿生聯合列隨機")
}

///|
fn check_exact(
  got : @markov.Interval,
  want : Double,
  eps : Double,
) -> Unit raise {
  assert_true(got.lo == got.hi, msg="須為精確值")
  check_close(got.lo, want, eps)
}

///|
/// 二元 CPD：各父列取 1 的機率。
fn cpd(ps : Array[Double]) -> @markov.Kernel {
  @markov.Kernel(rows=ps.length(), cols=2, (r, v) => {
    if v == 1 {
      ps[r]
    } else {
      1.0 - ps[r]
    }
  })
}

///|
/// 擬隨機 DAG：每節點至多 `fan` 個較小編號的父節點，取自最近 `reach` 個。
fn random_net(
  n : Int32,
  fan : Int32,
  reach : Int32,
  seed : Int32,
) -> (@markov.Dag, Array[@markov.Kernel]) {
  let u = @markov.random_kernel(n, fan + (1 << fan), seed)
  let pick = (v, k, m) => (@markov.at(u, v, k) * 1.0e6).to_int() % m
  let edges = []
  for v in 1..<n {
    let near = if v < reach { v } else { reach }
    for k in 0..<fan {
      let e = (v - 1 - pick(v, k, near), v)
      if !edges.contains(e) {
        edges.push(e)
      }
    }
  }
  let dag = @markov.Dag(n~, edges)
  let cpds = Array::makei(n, v => {
    let rows = 1 << dag.par[v].length()
    cpd(
      Array::makei(rows, r => {
        0.02 + 0.96 * (pick(v, fan + r, 1000).to_double() / 1000.0)
      }),
    )
  })
  (dag, cpds)
}

///|
/// 稠密對照：孿生聯合表上的條件機率。
fn dense_query(
  dag : @markov.Dag,
  cpds : Array[@markov.Kernel],
  y : Int32,
  pin : Array[(Int32, Int32)],
  given : Array[(Int32, Int32)],
) -> Double {
  let mask = pin.fold(init=0, (m, p) => m | (1 << p.0))
  let vals = pin.fold(init=0, (m, p) => m | (p.1 << p.0))
  let tw = @markov.twin_joint(dag, cpds, mask, vals)
  let mut num = 0.0
  let mut den = 0.0
  for col in 0..<tw.cols {
    if given.all(g => ((col >> g.0) & 1) == g.1) {
      den = den + @markov.at(tw, 0, col)
      if ((col >> (dag.n + y)) & 1) == 1 {
        num = num + @markov.at(tw, 0, col)
      }
    }
  }
  num / den
}

///|
test "T-cf-4..6 因子化查詢 = 稠密孿生聯合；窄寬度的界夾住真值" {
  let mut loose = 0
  for seed in 0..<60 {
    let (dag, cpds) = random_net(6, 3, 6, seed)
    let (a, b, y) = (seed % 6, seed / 6 % 6, (seed * 5 + 3) % 6)
    let x = seed & 1
    let queries = [
      ([], [(a, x)]),
      ([(a, x)], []),
      ([(a, x)], [(a, 1 - x)]),
      (if a == b { [(a, x)] } else { [(a, x), (b, 1)] }, [(y, 1 - x)]),
    ]
    for q in queries {
      let (pin, given) = q
      let want = dense_query(dag, cpds, y, pin, given)
      check_exact(@markov.cf_query(dag, cpds, y, pin~, given~), want, 1.0e-11)
      for width in 1..<5 {
        let r = @markov.cf_query(dag, cpds, y, pin~, given~, width~)
        assert_true(r.covers(want), msg="seed=\{seed} width=\{width}")
        assert_true(r.lo >= 0.0 && r.hi <= 1.0)
        if r.gap() > 1.0e-6 {
          loose += 1
        }
      }
    }
  }
  assert_true(loose > 20, msg="窄寬度確有拆桶（\{loose}）")
}

///|
test "T-cf-5 一致性律：介入值與事實相同時，反事實 = 事實條件機率" {
  for seed in 0..<20 {
    let (dag, cpds) = random_net(30, 2, 4, 700 + seed)
    let fact = [(3, seed & 1), (20, 1)]
    let seen = @markov.cf_query(dag, cpds, 29, given=fact)
    let kept = @markov.cf_query(dag, cpds, 29, pin=[(3, seed & 1)], given=fact)
    check_exact(kept, seen.lo, 1.0e-11)
  }
}

///|
test "T-cf-4 規模：100 節點鏈的介入與反事實等於轉移矩陣解析解" {
  // X_{t+1}：0→1 機率 a、1→1 機率 1−b
  let (a, b) = (0.03, 0.05)
  let n = 100
  let dag = @markov.Dag(n~, Array::makei(n - 1, i => (i, i + 1)))
  let cpds = Array::makei(n, i => {
    if i == 0 {
      cpd([0.3])
    } else {
      cpd([a, 1.0 - b])
    }
  })
  // P(X_k=1 | do X_0=1) = π + (1−π)·λ^k，π = a/(a+b)、λ = 1−a−b
  let pi = a / (a + b)
  let want = pi + (1.0 - pi) * @math.pow(1.0 - a - b, 99.0)
  check_exact(@markov.cf_query(dag, cpds, 99, pin=[(0, 1)]), want, 1.0e-12)
  // 反事實：事實 X_0=0、X_50=0、X_99=0，若當初 X_0=1 則 X'_99=1 的機率。
  // 對照：(x, x') 的 4 態耦合鏈逐步相乘
  let len = (p : Double, q : Double, x, y) => {
    let cut = (r : Double, v) => if v == 1 { (0.0, r) } else { (r, 1.0) }
    let ((l1, h1), (l2, h2)) = (cut(p, x), cut(q, y))
    let lo = if l1 > l2 { l1 } else { l2 }
    let hi = if h1 < h2 { h1 } else { h2 }
    if hi > lo {
      hi - lo
    } else {
      0.0
    }
  }
  let up = x => if x == 1 { 1.0 - b } else { a }
  let mut s = [0.0, 1.0, 0.0, 0.0] // 索引 2x + x'；(x, x') = (0, 1)
  for t in 1..<n {
    s = Array::makei(4, k => {
      let (x, y) = (k / 2, k % 2)
      if (t == 50 || t == 99) && x == 1 {
        return 0.0
      }
      let mut acc = 0.0
      for j in 0..<4 {
        acc = acc + s[j] * len(up(j / 2), up(j % 2), x, y)
      }
      acc
    })
  }
  check_exact(
    @markov.cf_query(dag, cpds, 99, pin=[(0, 1)], given=[
      (0, 0),
      (50, 0),
      (99, 0),
    ]),
    s[1] / (s[0] + s[1]),
    1.0e-12,
  )
}

///|
test "T-cf-4 規模：60 節點帶混淆網路，後門調整 = 介入，窄寬度仍夾住" {
  for seed in 0..<4 {
    let (dag, cpds) = random_net(60, 2, 5, 40 + seed)
    let x = 30
    let want = @markov.cf_query(dag, cpds, 45, pin=[(x, 1)])
    assert_true(want.lo == want.hi)
    // X 的父節點集必為合法後門集
    let adj = @markov.backdoor_adjust(dag, cpds, x, 1, 45, dag.par[x])
    check_exact(adj, want.lo, 1.0e-10)
    for width in [2, 3, 4] {
      let r = @markov.cf_query(dag, cpds, 45, pin=[(x, 1)], width~)
      assert_true(r.covers(want.lo))
    }
  }
}

///|
test "cf_query 邊界：查詢節點本身被介入或觀測" {
  let (dag, cpds) = conf_model()
  check_exact(@markov.cf_query(dag, cpds, 1, pin=[(1, 1)]), 1.0, 0.0)
  check_exact(@markov.cf_query(dag, cpds, 1, given=[(1, 0)]), 0.0, 0.0)
  // 非後代不受介入影響
  check_exact(@markov.cf_query(dag, cpds, 0, pin=[(1, 1)]), 0.6, 1.0e-12)
}

///|
test "panic cf_query：證據機率為 0" {
  let dag = @markov.Dag(n=2, [(0, 1)])
  let cpds = [cpd([0.0]), cpd([0.2, 0.7])]
  ignore(@markov.cf_query(dag, cpds, 1, given=[(0, 1)]))
}

///|
test "T-zdd-5 BN 即加權計數：總重 1，邊際與規則後驗 = 展開聯合 = 變數消去" {
  for seed in 0..<12 {
    let (dag, cpds) = random_net(6, 2, 3, 700 + seed)
    // 節點 2 改為確定性：權重 0 與 1 皆須正確
    let cpds = cpds.mapi((v, k) => {
      if v == 2 {
        cpd(Array::makei(k.rows, r => (r & 1).to_double()))
      } else {
        k
      }
    })
    let joint = @markov.bn_joint(dag, cpds)
    let prior = @markov.wmc_posterior(dag, cpds).unwrap()
    check_close(prior.0, 1.0, 1.0e-12)
    let rules : Array[@markov.Clause] = [
      Clause([0, 3], [5]),
      Clause([], [1, 4]),
    ]
    let post = @markov.wmc_posterior(dag, cpds, rules~).unwrap()
    let ok = x => {
      let on = v => ((x >> v) & 1) == 1
      (!(on(0) && on(3)) || on(5)) && (on(1) || on(4))
    }
    let mut mass = 0.0
    for x in 0..<64 {
      if ok(x) {
        mass += @markov.at(joint, 0, x)
      }
    }
    check_close(post.0, mass, 1.0e-12)
    for y in 0..<6 {
      let mut all = 0.0
      let mut hit = 0.0
      for x in 0..<64 {
        if ((x >> y) & 1) == 1 {
          all += @markov.at(joint, 0, x)
          if ok(x) {
            hit += @markov.at(joint, 0, x)
          }
        }
      }
      check_close(prior.1[y], all, 1.0e-12)
      check_close(post.1[y], hit / mass, 1.0e-12)
      check_exact(@markov.cf_query(dag, cpds, y, rules~), post.1[y], 1.0e-12)
    }
  }
}

///|
test "T-zdd-5 規模：60 節點網路一次掃描得全部後驗；編號不必是拓撲序" {
  let n = 60
  // 鏈反向編號：59 → 58 → … → 0
  let dag = @markov.Dag(n~, Array::makei(n - 1, k => (k + 1, k)))
  let cpds = Array::makei(n, v => {
    if v == n - 1 {
      cpd([0.3])
    } else {
      cpd([0.1, 0.85])
    }
  })
  let rules : Array[@markov.Clause] = [
    Clause([50], [40]),
    Clause([10, 20], []),
    Clause([], [30]),
  ]
  let (_, post) = @markov.wmc_posterior(dag, cpds, rules~).unwrap()
  for y in 0..<n {
    check_exact(@markov.cf_query(dag, cpds, y, rules~), post[y], 1.0e-12)
  }
  check_close(post[30], 1.0, 1.0e-12)
  // 互斥的規則：機率為 0
  let none = @markov.wmc_posterior(dag, cpds, rules=[
    Clause([], [3]),
    Clause([3], []),
  ])
  assert_true(none is None)
}

///|
test "T-cf-2 正值性不成立：X=1 從未出現的層只給出區間，且夾住每個相容模型的真值" {
  // Z → X → Y ← Z；Z=0 時 X 恆為 0，故 P(Y|X=1,Z=0) = q 完全不可觀測
  let dag = @markov.Dag(n=3, [(0, 1), (0, 2), (1, 2)])
  let cpds = q => {
    [
      @markov.Kernel::flat(rows=1, cols=2, [0.5, 0.5]),
      @markov.Kernel::flat(rows=2, cols=2, [1.0, 0.0, 0.5, 0.5]),
      @markov.Kernel::flat(rows=4, cols=2, [
        0.5,
        0.5,
        0.5,
        0.5,
        1.0 - q,
        q,
        0.5,
        0.5,
      ]),
    ]
  }
  let seen = @markov.bn_joint(dag, cpds(0.0))
  for q in [0.0, 0.3, 1.0] {
    // 觀測分佈與 q 無關，介入分佈則隨 q 走遍整個區間
    check_close(
      @markov.max_diff(@markov.bn_joint(dag, cpds(q)), seen),
      0.0,
      1.0e-15,
    )
    let got = @markov.backdoor_adjust(dag, cpds(q), 1, 1, 2, [0])
    check_close(got.lo, 0.25, 1.0e-15)
    check_close(got.hi, 0.75, 1.0e-15)
    let truth = @markov.cf_query(dag, cpds(q), 2, pin=[(1, 1)]).lo
    check_close(truth, 0.25 + 0.5 * q, 1.0e-15)
    assert_true(got.covers(truth))
  }
}
