// 命題規則：決策圖與勢表兩個後端、規則即證據、最小衝突規則

///|
/// 對全部 2^n 組真值逐一檢查規則（定義的直譯，作為對照）。
fn satisfies(rules : Array[@markov.Clause], x : Int32) -> Bool {
  let on = v => ((x >> v) & 1) == 1
  rules.all(r => !r.body.all(on) || r.head.any(on))
}

///|
test "T-lg-1 編譯 = 逐一檢查；空 head 為約束、空 body 為事實" {
  let rules : Array[@markov.Clause] = [
    Clause([0, 1], [2]),
    Clause([2, 3], []),
    Clause([], [0, 4]),
    // 恆真：body 與 head 重疊
    Clause([1], [1, 3]),
  ]
  let z = @markov.Zdd(5)
  let models = @markov.zdd_to_masks(z, @markov.compile(z, rules))
  assert_eq(models, [ for x in 0..<32 if satisfies(rules, x) => x ])
  for x in 0..<32 {
    let ok = rules.all(r => {
      let f = r.factor()
      let cell = f.vars.foldi(init=0, (i, t, v) => t | (((x >> v) & 1) << i))
      f.lo[cell] == 1.0
    })
    assert_eq(ok, satisfies(rules, x))
  }
}

///|
test "T-lg-1 一階規則接地：四人的傳遞關係，兩後端後驗一致" {
  // 原子 R(i,j)：i≠j，編號 4i+j 壓縮成 0..11
  let id = (i : Int32, j : Int32) => i * 3 + (if j > i { j - 1 } else { j })
  let rules : Array[@markov.Clause] = []
  for i in 0..<4 {
    for j in 0..<4 {
      if i == j {
        continue
      }
      // 反對稱
      if i < j {
        rules.push(Clause([id(i, j), id(j, i)], []))
      }
      for k in 0..<4 {
        if k != i && k != j {
          rules.push(Clause([id(i, j), id(j, k)], [id(i, k)]))
        }
      }
    }
  }
  assert_eq(rules.length(), 6 + 24)
  let z = @markov.Zdd(12)
  // 模型 = 四個標號元素上的嚴格偏序，共 219 個（OEIS A001035）
  assert_eq(@markov.zdd_count(z, @markov.compile(z, rules)), 219L)
  // 觀察到 R(0,1) 的可能性高、其餘低：後驗與變數消去一致
  let prior = Array::makei(12, v => if v == id(0, 1) { 0.9 } else { 0.2 })
  let post = @markov.Rules(rules, prior~).run()
  let factors = prior.mapi((v, p) => @markov.Potential([v], [1.0 - p, p]))
  factors.append(rules.map(r => r.factor()))
  for v in 0..<12 {
    let want = @markov.sum_product(factors, keep=[v]).posterior().unwrap()
    check_close(post[v], want.lo, 1.0e-12)
  }
  // 反對稱使逆向更不可能
  assert_true(post[id(1, 0)] < 0.2)
}

///|
test "T-lg-1 規模：200 原子的蘊涵鏈，後驗有閉式" {
  // xᵢ → xᵢ₊₁，先驗皆 1/2：模型即 201 個後綴，權重相同
  let n = 200
  let rules = Array::makei(n - 1, i => @markov.Clause([i], [i + 1]))
  let post = @markov.Rules(rules, prior=Array::make(n, 0.5)).run()
  for i in 0..<n {
    check_close(post[i], (i + 1).to_double() / (n + 1).to_double(), 1.0e-12)
  }
}

///|
test "T-lg-2 規則即證據：BN 上以規則條件化 = 展開聯合後篩選" {
  let dag = @markov.Dag(n=5, [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4)])
  let cpds = Array::makei(5, v => {
    @markov.random_kernel(1 << dag.par[v].length(), 2, 900 + v)
  })
  let rules : Array[@markov.Clause] = [Clause([1, 2], [4]), Clause([], [0, 3])]
  let joint = @markov.bn_joint(dag, cpds)
  for y in 0..<5 {
    let mut total = 0.0
    let mut hit = 0.0
    for x in 0..<32 {
      if satisfies(rules, x) {
        total += @markov.at(joint, 0, x)
        if ((x >> y) & 1) == 1 {
          hit += @markov.at(joint, 0, x)
        }
      }
    }
    let got = @markov.cf_query(dag, cpds, y, rules~)
    check_close(got.lo, hit / total, 1.0e-12)
    check_close(got.gap(), 0.0, 1.0e-15)
  }
  // 單元規則 ≡ 觀測；與介入合用時規則只約束事實世界
  let pin = [(1, 0)]
  assert_eq(
    @markov.cf_query(dag, cpds, 4, pin~, rules=[Clause([], [1])]),
    @markov.cf_query(dag, cpds, 4, pin~, given=[(1, 1)]),
  )
}

///|
test "T-lg-3 最小衝突規則：100 條規則中的矛盾迴路" {
  // 無害的鏈 0→1→…→96，再加：x40；x44→⊥（即 40→…→44 必矛盾）
  let rules = Array::makei(96, i => @markov.Clause([i], [i + 1]))
  assert_true(@markov.rule_conflict(97, rules) is None)
  rules.push(Clause([], [40]))
  rules.push(Clause([44], []))
  guard @markov.rule_conflict(97, rules) is Some(core) else {
    fail("應矛盾")
  }
  core.sort()
  assert_eq(core, [40, 41, 42, 43, 96, 97])
}

///|
test "T-lg-4 最省修復：兩個矛盾共用一條規則時只撤那一條，代價可改變選擇" {
  // 0：x₀；1：x₀→x₁；2：¬x₁；3：x₀→x₂；4：¬x₂
  let rules : Array[@markov.Clause] = [
    Clause([], [0]),
    Clause([0], [1]),
    Clause([1], []),
    Clause([0], [2]),
    Clause([2], []),
  ]
  assert_eq(@markov.rule_repair(3, rules), [0])
  // 事實 x₀ 很貴時改撤兩條便宜的
  let cut = @markov.rule_repair(3, rules, cost=[9.0, 1.0, 2.0, 2.0, 1.0])
  cut.sort()
  assert_eq(cut, [1, 4])
  assert_eq(@markov.rule_repair(3, rules[1:].to_owned()), [])
  // 建構期的拒絕訊息同時指出矛盾與撤回
  let said = try @markov.Rules(rules, prior=[0.5, 0.5, 0.5]) catch {
    IllFormed(rule~, ..) => rule
  } noraise {
    _ => ""
  }
  assert_true(said.contains("最少須撤回 {0}"), msg=said)
}
