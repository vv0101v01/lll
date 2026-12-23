// 馬可夫毯動態重劃分（T-ca-4..6）

///|
/// 四節點全支援模型：Z→X、Z→Y、X→Y（Z 為混淆）+ 孤立點 W。
fn mb_model() -> (@markov.Dag, Array[@markov.Kernel]) {
  let dag = @markov.Dag(n=4, [(0, 2), (0, 1), (1, 2)])
  let pz = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.4
    } else {
      0.6
    }
  })
  let px = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.25 } else { 0.75 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let py = @markov.Kernel(rows=4, cols=2, fn(r, v) {
    let z = r % 2
    let x = r / 2
    let p = 0.15 + 0.5 * x.to_double() + 0.3 * z.to_double()
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  // W 孤立：常數 0.5
  let pw = @markov.Kernel(rows=1, cols=2, fn(_, _) { 0.5 })
  (dag, [pz, px, py, pw])
}

///|
test "T-ca-4 動態重劃分：增邊 u→w 改變 w 之毯並閉合" {
  let (dag, cpds) = mb_model()
  // 原毯：MB(2) = {0, 1}（父 0、父 1 之共父？）：2 之父 = (0,1)，無子
  let mb2 = @markov.blanket(dag, 2)
  assert_eq(mb2, (1 << 0) | (1 << 1))
  // 增邊 2→3（W 成 Y 之子）：Y 之子 W 入毯；W 之毯含父 2 及其父 (0,1)
  let d2 = @markov.redivide_dag(dag, Add, 2, 3)
  let new_mb2 = @markov.blanket(d2, 2)
  assert_true(((new_mb2 >> 3) & 1) == 1, msg="子 W 入毯")
  // 2 之舊毯 {0,1} ⊆ 新毯
  assert_true(
    (new_mb2 & ((1 << 0) | (1 << 1))) == ((1 << 0) | (1 << 1)),
    msg="舊毯保留",
  )
  // W 無子 → MB(W) = 父 {2}；而 Y 之毯得子 W（上面的 new_mb2 已驗）
  let mb3 = @markov.blanket(d2, 3)
  assert_true(mb3 == 1 << 2, msg="W 毯 = 父 {2}")
  // 重劃分後局部馬可夫性閉合：給定 MB(2) 下 2 ⊥ 餘
  // 用對應新結構 CPD（W | Y）重建聯合
  let pw = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.3 } else { 0.8 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let j = @markov.bn_joint(d2, [cpds[0], cpds[1], cpds[2], pw])
  // 非退化閉合：MB(0) = {1,2}（子 X、子 Y 與共父 1），餘 {3}：I(0;3|{1,2}) = 0
  let cmi0 = @markov.blanket_cmi(j, d2, 0, @markov.blanket_wo(d2, 0))
  check_close(cmi0, 0.0, 1.0e-9)
  // MB(3) = {2}，餘 {0,1}：I(3;0|2) = I(3;1|2) = 0
  let cmi3 = @markov.blanket_cmi(j, d2, 3, @markov.blanket_wo(d2, 3))
  check_close(cmi3, 0.0, 1.0e-9)
}

///|
test "T-ca-5 毯最小性：抽掉任一毯節點 → CMI > 0" {
  let (dag, cpds) = mb_model()
  let j = @markov.bn_joint(dag, cpds)
  // 節點 2 的毯 = {0,1}；全毯下 CMI(2;3|{0,1}) = 0（3 孤立）
  let mb = @markov.blanket_wo(dag, 2)
  check_close(@markov.blanket_cmi(j, dag, 2, mb), 0.0, 1.0e-9)
  // 抽掉 0：給定 {1} 下 2 與 0 相依（CMI > 0）
  let partial = mb ^ (1 << 0)
  let cmi = @markov.cond_mi(j, 1 << 2, 1 << 0, partial)
  assert_true(cmi > 1.0e-3, msg="抽掉父 0 後相依顯露：\{cmi}")
  // 抽掉 1：給定 {0} 下 2 與 1 相依
  let partial2 = mb ^ (1 << 1)
  let cmi2 = @markov.cond_mi(j, 1 << 2, 1 << 1, partial2)
  assert_true(cmi2 > 1.0e-3, msg="抽掉父 1 後相依顯露：\{cmi2}")
}

///|
test "T-ca-6 重劃分可逆：增邊後刪除同邊，毯集合復原" {
  let (dag, _) = mb_model()
  let before = Array::makei(dag.n, fn(i) { @markov.blanket(dag, i) })
  let d2 = @markov.redivide_dag(dag, Add, 2, 3)
  let d3 = @markov.redivide_dag(d2, Cut, 2, 3)
  let after = Array::makei(d3.n, fn(i) { @markov.blanket(d3, i) })
  for i in 0..<dag.n {
    assert_eq(before[i], after[i])
  }
  // 毯陣列版一致
  let arr = @markov.redivide_blankets(dag, Add, 2, 3)
  assert_true(((arr[2] >> 3) & 1) == 1, msg="重劃分陣列反映新毯")
}

///|
test "T-ca-2 回歸：局部馬可夫性以聯合 CMI 判定（XOR 不得漏判）" {
  // v = X ⊕ Y（X、Y 均勻獨立）：逐一條件互信息皆 0，聯合則為 ln 2
  let j = @markov.Kernel(rows=1, cols=8, fn(_, col) {
    let v = col & 1
    let x = (col >> 1) & 1
    let y = (col >> 2) & 1
    if v == (x ^ y) {
      0.25
    } else {
      0.0
    }
  })
  let dag = @markov.Dag(n=3, [(1, 0), (2, 0)])
  check_close(@markov.blanket_cmi(j, dag, 0, 0), @math.ln(2.0), 1.0e-12)
  check_close(@markov.blanket_cmi(j, dag, 0, 0b110), 0.0, 1.0e-12)
  let bad = @markov.Kernel::flat(rows=1, cols=8, Array::make(8, 0.0 / 0.0))
  assert_true(@markov.blanket_cmi(bad, dag, 0, 0b010).is_nan())
}
