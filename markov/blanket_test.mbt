// 因果馬可夫毯與 d-分離定理（T-ca-1..3）

///|
test "T-ca-3 鏈/叉/撞點：d-分離經典模式" {
  // 鏈 0→1→2
  let chain = @markov.Dag(n=3, [(0, 1), (1, 2)])
  assert_true(
    @markov.d_separate(chain, 0, 2, 1 << 1),
    msg="鏈給定中間分離",
  )
  assert_true(!@markov.d_separate(chain, 0, 2, 0), msg="鏈未給定相依")
  // 叉 0←1→2
  let fork = @markov.Dag(n=3, [(1, 0), (1, 2)])
  assert_true(
    @markov.d_separate(fork, 0, 2, 1 << 1),
    msg="叉給定共同因分離",
  )
  assert_true(!@markov.d_separate(fork, 0, 2, 0), msg="叉未給定相依")
  // 撞點 0→1←2
  let collider = @markov.Dag(n=3, [(0, 1), (2, 1)])
  assert_true(
    @markov.d_separate(collider, 0, 2, 0),
    msg="撞點未給定分離",
  )
  assert_true(
    !@markov.d_separate(collider, 0, 2, 1 << 1),
    msg="conditioning 撞點開啟",
  )
  assert_true(
    @markov.d_separate(collider, 0, 2, 1 << 0),
    msg="conditioning 父（非後代）不開啟撞點",
  )
}

///|
test "T-ca-3 撞點後代 conditioning 也開啟（1→3）" {
  let g = @markov.Dag(n=4, [(0, 1), (2, 1), (1, 3)])
  assert_true(@markov.d_separate(g, 0, 2, 0), msg="分離")
  assert_true(!@markov.d_separate(g, 0, 2, 1 << 3), msg="後代開啟撞點")
  assert_true(
    @markov.d_separate(g, 0, 2, 1 << 0),
    msg="conditioning 父不開啟",
  )
}

///|
test "T-ca-1 d-分離 ⟺ BN 條件獨立（soundness + completeness 實例）" {
  // 鏈 0→1→2，全支援 CPD
  let dag = @markov.Dag(n=3, [(0, 1), (1, 2)])
  let cpd0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.3
    } else {
      0.7
    }
  })
  let cpd1 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    if r == 0 {
      if v == 0 {
        0.8
      } else {
        0.2
      }
    } else if v == 0 {
      0.1
    } else {
      0.9
    }
  })
  let cpd2 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    if r == 0 {
      if v == 0 {
        0.6
      } else {
        0.4
      }
    } else if v == 0 {
      0.35
    } else {
      0.65
    }
  })
  let j = @markov.bn_joint(dag, [cpd0, cpd1, cpd2])
  assert_true(@markov.is_stochastic(j), msg="BN 聯合列隨機")
  // soundness：d-分離 ⟹ CMI ≈ 0
  check_close(@markov.cond_mi(j, 1, 4, 2), 0.0, 1.0e-9) // 0 ⊥ 2 | 1
  // completeness 實例：未分離 ⟹ CMI > 0
  assert_true(@markov.cond_mi(j, 1, 4, 0) > 1.0e-3, msg="鏈邊緣相依")
  // 撞點圖：邊緣獨立、給定撞點相依
  let col = @markov.Dag(n=3, [(0, 1), (2, 1)])
  let b0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.4
    } else {
      0.6
    }
  })
  let b2 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.55
    } else {
      0.45
    }
  })
  let b1 = @markov.Kernel(rows=4, cols=2, fn(r, v) {
    // 父升序 [0,2]：row = a0 + 2·a2（rank）
    let a0 = r % 2
    let a2 = r / 2
    let p = if a0 == a2 { 0.75 } else { 0.25 }
    if v == 0 {
      p
    } else {
      1.0 - p
    }
  })
  let jc = @markov.bn_joint(col, [b0, b1, b2])
  check_close(@markov.cond_mi(jc, 1, 4, 0), 0.0, 1.0e-9) // 邊緣獨立
  assert_true(@markov.cond_mi(jc, 1, 4, 2) > 1.0e-3, msg="給定撞點相依")
}

///|
test "T-ca-2 馬可夫毯局部定理：v ⊥ non-desc∖MB | MB" {
  // 圖 0→1, 1→2, 0→3；MB(2) = {1}
  let dag = @markov.Dag(n=4, [(0, 1), (1, 2), (0, 3)])
  let mb = @markov.blanket(dag, 2)
  assert_true(mb == 1 << 1, msg="MB(2) = parents = {1}")
  // non-desc 由 descendants 定義（含自身）；MB ∩ desc = ∅
  let nd = @markov.descendants(dag, 1 << 2)
  assert_true(nd == 1 << 2, msg="descendants(2) = {2}")
  assert_true(
    @markov.descendants(dag, 1 << 0) == 0b1111,
    msg="descendants(0) = 全體",
  )
  assert_true((mb & nd) == 0, msg="毯與後代不相交")
  assert_true(@markov.d_separate(dag, 2, 0, mb), msg="2 ⊥ 0 | MB")
  assert_true(@markov.d_separate(dag, 2, 3, mb), msg="2 ⊥ 3 | MB")
  assert_true(!@markov.d_separate(dag, 2, 0, 0), msg="邊緣相依")
  // 行為驗證（全支援 CPD）
  let cpd0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.45
    } else {
      0.55
    }
  })
  let cpd1 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    if r == 0 {
      if v == 0 {
        0.7
      } else {
        0.3
      }
    } else if v == 0 {
      0.25
    } else {
      0.75
    }
  })
  let cpd2 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    if r == 0 {
      if v == 0 {
        0.62
      } else {
        0.38
      }
    } else if v == 0 {
      0.31
    } else {
      0.69
    }
  })
  let cpd3 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    if r == 0 {
      if v == 0 {
        0.85
      } else {
        0.15
      }
    } else if v == 0 {
      0.2
    } else {
      0.8
    }
  })
  let j = @markov.bn_joint(dag, [cpd0, cpd1, cpd2, cpd3])
  check_close(@markov.cond_mi(j, 4, 1, 2), 0.0, 1.0e-9) // I(2;0|1)
  check_close(@markov.cond_mi(j, 4, 8, 2), 0.0, 1.0e-9) // I(2;3|1)
  assert_true(@markov.cond_mi(j, 4, 1, 0) > 1.0e-3, msg="邊緣 2,0 相依")
}

///|
test "T-ca-3b 端點 conditioning ⇒ d-分離（端點為非撞點）" {
  let chain = @markov.Dag(n=3, [(0, 1), (1, 2)])
  assert_true(
    @markov.d_separate(chain, 0, 2, 1 << 0),
    msg="給定起點端點即分離",
  )
  assert_true(
    @markov.d_separate(chain, 0, 2, 1 << 2),
    msg="給定終點端點即分離",
  )
  assert_true(
    @markov.d_separate(chain, 2, 0, 1 << 0),
    msg="反向查詢亦分離",
  )
  // 未給定時仍相依（對照組）
  assert_true(
    !@markov.d_separate(chain, 0, 2, 0),
    msg="未 conditioning 時相依",
  )
  // 中間節點 conditioning 同樣分離（既有 T-ca-3 的鏈情形）
  assert_true(
    @markov.d_separate(chain, 0, 2, 1 << 1),
    msg="給定中間節點即分離",
  )
}

///|
test "回歸：CPD 列依父節點升序解讀，與加邊次序無關" {
  let a = @markov.Kernel::flat(rows=1, cols=2, [0.7, 0.3])
  let b = @markov.Kernel::flat(rows=1, cols=2, [0.4, 0.6])
  // 列 = a_0 + 2·a_1
  let c = @markov.Kernel::flat(rows=4, cols=2, [
    0.9, 0.1, 0.2, 0.8, 0.5, 0.5, 0.3, 0.7,
  ])
  let asc = @markov.Dag(n=3, [(0, 2), (1, 2)])
  let desc = @markov.Dag(n=3, [(1, 2), (0, 2)])
  let j1 = @markov.bn_joint(asc, [a, b, c])
  let j2 = @markov.bn_joint(desc, [a, b, c])
  check_close(@markov.max_diff(j1, j2), 0.0, 1.0e-15)
  let t1 = @markov.twin_joint(asc, [a, b, c], 0b001, 0b001)
  let t2 = @markov.twin_joint(desc, [a, b, c], 0b001, 0b001)
  check_close(@markov.max_diff(t1, t2), 0.0, 1.0e-15)
}

///|
test "回歸：d_separate 不限圖的大小，節點編號不繞回 32" {
  // 鏈 3 → 36 → 37：條件於 5 時仍相依（5 + 32 = 37）
  let g = @markov.Dag(n=40, [(3, 36), (36, 37), (7, 38), (8, 38), (38, 2)])
  assert_true(!@markov.d_separate(g, 3, 37, 1 << 5))
  assert_true(!@markov.d_separate(g, 3, 37, 1 << 4))
  assert_true(@markov.d_separate(g, 3, 38, 0))
  // 撞點 7 → 38 ← 8：條件於其後代 2 才相依
  assert_true(@markov.d_separate(g, 7, 8, 0))
  assert_true(!@markov.d_separate(g, 7, 8, 1 << 2))
}

///|
test "mask_of 為 mask_bits 之逆，可亂序、可重複" {
  assert_eq(@markov.mask_of([30, 0, 2, 0]), (1 << 30) + 5)
  assert_eq(@markov.mask_of([]), 0)
  for m in [0, 1, 0x2a, 0x7fffffff] {
    assert_eq(@markov.mask_of(@markov.mask_bits(m)), m)
  }
}

///|
test "panic 回歸：毯含編號 33 時拒絕，不繞回成編號 1" {
  ignore(@markov.blanket(@markov.Dag(n=40, [(33, 35)]), 35))
}

///|
test "panic 回歸：33 個節點的聯合表拒絕，不繞回成 2 格" {
  let cpds = Array::makei(33, _ => @markov.Kernel(rows=1, cols=2, (_, _) => 0.5))
  ignore(@markov.bn_joint(@markov.Dag(n=33, []), cpds))
}
