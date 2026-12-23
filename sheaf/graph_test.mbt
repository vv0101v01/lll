// 範疇4 新增：弦圖、樹分解、超圖、超圖餘層黏合（T4-ch, T4-jt, T4-hg, T4-coh）

///|
test "T4-ch-1 三角化：C4 → 弦圖；MCS 判準；非弦見證" {
  // C4（非弦）：0-1-2-3-0
  let c4 = @sheaf.Graph(n=4, [(0, 1), (1, 2), (2, 3), (3, 0)])
  assert_true(!@sheaf.is_chordal(c4), msg="C4 非弦")
  let (chord, mono) = @sheaf.triangulation_witness(c4)
  assert_true(chord, msg="三角化後弦")
  assert_true(mono, msg="邊單調增")
  // 弦圖：三角形 + 掛邊
  let tri = @sheaf.Graph(n=4, [(0, 1), (1, 2), (0, 2), (2, 3)])
  assert_true(@sheaf.is_chordal(tri), msg="三角+掛邊弦")
  let ord = @sheaf.mcs_order(tri)
  assert_true(@sheaf.is_peo(tri, ord), msg="MCS 序為 PEO")
  // 極大團 = {0,1,2}, {2,3}
  let cl = @sheaf.max_cliques(tri)
  assert_eq(cl.length(), 2)
  // 邊數：C4 有 4 邊；三角化加一條填充邊（5 邊）
  assert_eq(@sheaf.edge_count(c4), 4)
  assert_eq(@sheaf.edge_count(@sheaf.triangulate(c4)), 5)
}

///|
test "T4-ch-2 MCS 判準反向：非弦圖之 MCS 序不為 PEO" {
  // C5
  let c5 = @sheaf.Graph(n=5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)])
  assert_true(!@sheaf.is_chordal(c5), msg="C5 非弦")
  let ord = @sheaf.mcs_order(c5)
  assert_true(!@sheaf.is_peo(c5, ord), msg="非弦 MCS 序非 PEO")
}

///|
test "T4-jt-1 團樹 running intersection：袋族與父鏈" {
  let g = @sheaf.Graph(n=4, [(0, 1), (1, 2), (0, 2), (2, 3)])
  let (bags, par) = @sheaf.junction_tree(g)
  close4(@sheaf.running_intersection_residual(bags, par, 4), 0.0, 1.0e-12)
  // 弦圖 C4 三角化後亦滿足
  let c4 = @sheaf.Graph(n=4, [(0, 1), (1, 2), (2, 3), (3, 0)])
  let (b2, p2) = @sheaf.junction_tree(c4)
  close4(@sheaf.running_intersection_residual(b2, p2, 4), 0.0, 1.0e-12)
}

///|
test "T4-jt-2/3 消去合流與邊緣：序無關、消去即邊緣" {
  // f(a,b,c) 遮罩 0b111：任意表
  let tab = Array::makei(8, fn(t) { 0.25 + (t * 7 % 5).to_double() * 0.5 })
  let f = @sheaf.Factor(mask=0b111, tab)
  close4(@sheaf.eliminate_order_residual(f, 0, 1), 0.0, 1.0e-12)
  close4(@sheaf.eliminate_order_residual(f, 2, 0), 0.0, 1.0e-12)
  close4(@sheaf.eliminate_marginal_residual(f, 1), 0.0, 1.0e-12)
  // 消去後遮罩正確
  let e = @sheaf.eliminate(f, 2)
  assert_eq(e.mask, 0b011)
  assert_eq(e.tab.length(), 4)
}

///|
test "T4-jt-4 三角化等價：弦性 + 邊單調（隨機小圖族）" {
  let g = @sheaf.Graph(n=5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)])
  let (chord, mono) = @sheaf.triangulation_witness(g)
  assert_true(chord && mono, msg="三角化封閉")
}

///|
test "T4-hg-1..3 超圖：primal 弦、對偶對合、超邊覆蓋" {
  // 超圖：{0,1,2}, {1,2,3}：primal 弦（弦圖：三角 + 掛）
  let h = @sheaf.Hypergraph(n=4, [0b0111, 0b1110])
  assert_true(@sheaf.is_acyclic(h), msg="α-非循環")
  assert_true(@sheaf.dual_involution_witness(h), msg="對偶對合")
  close4(@sheaf.clique_coverage_residual(h), 0.0, 1.0e-12)
  // 非 α-非循環：三角環邊 {0,1},{1,2},{2,0}... 需 C4 例：{0,1},{2,3},{1,2}——易
  let h2 = @sheaf.Hypergraph(n=4, [0b0011, 0b1100, 0b0110, 0b1001])
  // primal: 0-1, 2-3, 1-2, 3-0 → C4 非弦
  assert_true(!@sheaf.is_acyclic(h2), msg="C4 primal 非循環")
}

///|
test "T4-hg-4 超圖最大熵黏合：IPFP 邊際復原" {
  let h = @sheaf.Hypergraph(n=3, [0b011, 0b110])
  // 緊密 rank 打包邊緣（ipfp 約定）：μ01 為 1×4（遮罩 {0,1}，rank = a + 2b）、
  // μ12 為 1×4（遮罩 {1,2}，rank = b + 2c）。
  // 相容邊緣取自聯合 P(a,b,c) = P(a)P(b|a)P(c=b)：
  // μ01(a,b)：P(00)=0.3, P(01)=0.1, P(10)=0.2, P(11)=0.4（rank 索引同序）
  let mu01 = @markov.Kernel(rows=1, cols=4, fn(_, col) {
    [0.3, 0.1, 0.2, 0.4][col]
  })
  // μ12(b,c)：b=0→c=0 機率 1（邊緣 0.4）；b=1→c=1（邊緣 0.6）
  let mu12 = @markov.Kernel(rows=1, cols=4, fn(_, col) {
    let b = col % 2
    let c = col / 2
    if b == c {
      if b == 0 {
        0.4
      } else {
        0.6
      }
    } else {
      0.0
    }
  })
  let j = @sheaf.hypergraph_glue(h, [mu01, mu12], 80)
  close4(@sheaf.hypergraph_glue_residual(j, h, [mu01, mu12]), 0.0, 1.0e-6)
  assert_true(@markov.is_stochastic(j), msg="聯合列隨機")
}

///|
test "T4-coh-1..3 餘層黏合：Z 等值、邊緣保真、結合律" {
  // 超邊 {0,1} 與 {1,2} 上之勢函式
  let pa = @sheaf.Factor(mask=0b011, [1.0, 2.0, 3.0, 4.0])
  let pb = @sheaf.Factor(mask=0b110, [0.5, 1.5, 2.5, 3.5])
  let h = @sheaf.Hypergraph(n=3, [0b011, 0b110])
  let c = @sheaf.Cosheaf(h, [pa, pb])
  close4(@sheaf.cosheaf_glue_residual(c), 0.0, 1.0e-9)
  close4(@sheaf.cosheaf_edge_residual(c, 0), 0.0, 1.0e-9)
  close4(@sheaf.cosheaf_edge_residual(c, 1), 0.0, 1.0e-9)
  let j = @sheaf.glue_cosheaf(c)
  assert_true(@markov.is_stochastic(j), msg="黏合聯合列隨機")
  // 結合律：三因子同遮罩
  let f1 = @sheaf.Factor(mask=0b11, [1.0, 2.0, 3.0, 4.0])
  let f2 = @sheaf.Factor(mask=0b11, [0.5, 0.5, 2.0, 1.0])
  let f3 = @sheaf.Factor(mask=0b11, [2.0, 1.0, 0.25, 0.75])
  close4(@sheaf.pot_product_assoc_residual(f1, f2, f3), 0.0, 1.0e-12)
}

///|
test "T4-jt-1 回歸：所有 5 頂點圖之團樹滿足 running intersection" {
  for code in 0..<1024 {
    let edges : Array[(Int32, Int32)] = []
    let mut k = 0
    for i in 0..<5 {
      for j in (i + 1)..<5 {
        if ((code >> k) & 1) == 1 {
          edges.push((i, j))
        }
        k += 1
      }
    }
    let g = @sheaf.Graph(n=5, edges)
    let (bags, par) = @sheaf.junction_tree(g)
    assert_eq(par[0], -1)
    for i in 1..<bags.length() {
      assert_true(par[i] >= 0 && par[i] < i, msg="父序 \{code}")
    }
    for e in edges {
      let (u, v) = e
      let m = (1 << u) | (1 << v)
      assert_true(
        bags.iter().any(fn(b) { (b & m) == m }),
        msg="邊覆蓋 \{code}",
      )
    }
    assert_eq(@sheaf.running_intersection_residual(bags, par, 5), 0.0)
  }
}

///|
test "T4-hg-1 回歸：α-非循環 ⟺ 連結樹（需共形，非僅 primal 弦）" {
  // 三角環超圖 {AB, BC, CA}：primal = K3 弦，但非共形
  let tri = @sheaf.Hypergraph(n=3, [0b011, 0b110, 0b101])
  assert_true(!@sheaf.is_acyclic(tri))
  assert_true(@sheaf.is_acyclic(@sheaf.Hypergraph(n=3, [0b011, 0b110, 0b111])))
  // 4 頂點上所有 1..4 超邊之超圖，與 has_join_tree 一致
  let edges : Array[Int32] = []
  fn walk(start : Int32, edges : Array[Int32]) -> Unit raise {
    if edges.length() > 0 {
      let h = @sheaf.Hypergraph(n=4, edges)
      assert_eq(
        @sheaf.is_acyclic(h),
        @sheaf.has_join_tree(edges),
        msg="edges \{edges.length()} \{edges[0]} \{edges[edges.length() - 1]}",
      )
    }
    if edges.length() < 4 {
      for m in start..<16 {
        edges.push(m)
        walk(m + 1, edges)
        ignore(edges.pop())
      }
    }
  }

  walk(1, edges)
}

///|
test "T4-coh-1 回歸：未覆蓋頂點之消去法分割函數" {
  let h = @sheaf.Hypergraph(n=4, [0b0011])
  let c = @sheaf.Cosheaf(h, [@sheaf.Factor(mask=0b0011, [1.0, 2.0, 3.0, 4.0])])
  assert_eq(@sheaf.cosheaf_glue_residual(c), 0.0)
  assert_eq(@sheaf.partition_elimination(c, [0, 1, 2, 3]), 40.0)
  assert_eq(@sheaf.partition_elimination(c, [0, 1]), 40.0)
}

///|
test "T4-jt-3 不連續遮罩：每個位元位置的消去皆等於直接邊緣化" {
  // 變數 {0,2,3,5}；表值兩兩相異，切片取錯即非零
  let f = @sheaf.Factor(
    mask=0b101101,
    Array::makei(16, fn(t) { (t * t + 1).to_double() }),
  )
  for v in [0, 2, 3, 5] {
    assert_eq(@sheaf.eliminate_marginal_residual(f, v), 0.0)
  }
  // 手算一例：消去 v=2（打包索引第 1 位）
  let e = @sheaf.eliminate(f, 2)
  assert_eq(e.tab[0], f.tab[0] + f.tab[2])
  assert_eq(e.tab[3], f.tab[5] + f.tab[7])
}

///|
test "T4-jt-5/6/7 三空間特化：投影固定點、反序配對、商重建" {
  assert_true(@sheaf.jt_orth_check(), msg="jt_orth 正交")
  assert_true(@sheaf.jt_dual_check(), msg="jt_dual 對偶")
  assert_true(@sheaf.jt_quot_check(), msg="jt_quot 商")
}

///|
test "T4-hg-5/6/7 三空間特化：IPFP 共同不動點、關聯配對、GYO 商判" {
  assert_true(@sheaf.hg_orth_check(), msg="hg_orth 正交")
  assert_true(@sheaf.hg_dual_check(), msg="hg_dual 對偶")
  assert_true(@sheaf.hg_quot_check(), msg="hg_quot 商")
}
