///|
/// ---------------- 範疇4：超圖（hypergraph）轉化 ----------------
/// 超圖 H = (V, E)：邊 = 變數遮罩（子集族）；邊集為遮罩陣列。
///   2-section [H]：兩頂點相鄰 ⟺ 同屬某超邊（圖）。
///   primal / dual：H 之對偶 = 邊與頂點互換。
/// 定理：
///   T4-hg-1 【α-非循環（弦且共形）】H 具 join tree ⟺ H 之 2-section 弦
///           且共形（每一極大團含於某超邊）。僅弦不足：三角環
///           {AB, BC, CA} 之 2-section 為 K3（弦）但無 join tree。
///   T4-hg-2 【對偶對合】dual(dual(H)) ≅ H（邊族集合相同）。
///   T4-hg-3 【超邊覆蓋】2-section 含所有超邊之完全子圖（邊健全性）。
///   T4-hg-4 【超圖黏合最大熵】ζ-性質（chimera）：最大熵聯合分解為
///           每超邊因子之積——以 IPFP 驗證邊際復原。

///|
/// 超圖：n 頂點、edges = 超邊遮罩（非空、去重）。
pub struct Hypergraph {
  n : Int32
  edges : Array[Int32]
}

///|
/// 建超圖（遮罩須非空、位元 ∈ [0,n)）。
pub fn Hypergraph::Hypergraph(n~ : Int32, edges : Array[Int32]) -> Hypergraph {
  if n < 1 {
    abort("Hypergraph: empty vertex set")
  }
  let out = Array::make(0, 0)
  for e in edges {
    if e <= 0 || e >> n != 0 {
      abort("Hypergraph: edge mask out of range")
    }
    let mut dup = false
    for f in out {
      if f == e {
        dup = true
      }
    }
    if !dup {
      out.push(e)
    }
  }
  Hypergraph::{ n, edges: out, }
}

///|
/// 2-section（primal 圖）：u~v ⟺ ∃ 超邊含二者。
pub fn primal_graph(h : Hypergraph) -> Graph {
  let n = h.n
  let adj = Array::make(n * n, false)
  for e in h.edges {
    for u in 0..<n {
      if ((e >> u) & 1) == 1 {
        for v in 0..<n {
          if ((e >> v) & 1) == 1 && u != v {
            adj[u * n + v] = true
          }
        }
      }
    }
  }
  Graph::{ n, adj, }
}

///|
/// 對偶超圖：頂點 = 原超邊（索引），超邊 = 每原頂點所屬之原超邊集（遮罩）。
pub fn dual_hypergraph(h : Hypergraph) -> Hypergraph {
  let m = h.edges.length()
  if m < 1 {
    abort("dual_hypergraph: need at least one edge")
  }
  if m > 31 {
    abort("dual_hypergraph: too many edges for bitmask")
  }
  let out = Array::make(0, 0)
  for v in 0..<h.n {
    let mut mask = 0
    for i in 0..<m {
      if ((h.edges[i] >> v) & 1) == 1 {
        mask = mask | (1 << i)
      }
    }
    if mask != 0 {
      out.push(mask)
    }
  }
  Hypergraph::{ n: m, edges: out, }
}

///|
/// T4-hg-2 對偶對合：dual(dual(H)) 之邊族集合 = H 之邊族集合（去重於建構）。
/// 回傳 true = 相等。
pub fn dual_involution_witness(h : Hypergraph) -> Bool {
  let dd = dual_hypergraph(dual_hypergraph(h))
  if dd.n != h.n || dd.edges.length() != h.edges.length() {
    return false
  }
  for e in h.edges {
    let mut found = false
    for f in dd.edges {
      if f == e {
        found = true
      }
    }
    if !found {
      return false
    }
  }
  true
}

///|
/// T4-hg-3 超邊覆蓋見證：每超邊在 primal 中為完全子圖。
pub fn clique_coverage_residual(h : Hypergraph) -> Double {
  let g = primal_graph(h)
  let n = h.n
  let mut bad = 0.0
  for e in h.edges {
    for u in 0..<n {
      for v in 0..<n {
        if u != v && ((e >> u) & 1) == 1 && ((e >> v) & 1) == 1 {
          if !g.adj[u * n + v] {
            bad = bad + 1.0
          }
        }
      }
    }
  }
  bad
}

///|
/// T4-hg-1 α-非循環判定：primal 弦且共形（等價 join tree 存在）。
pub fn is_acyclic(h : Hypergraph) -> Bool {
  let g = primal_graph(h)
  if !is_chordal(g) {
    return false
  }
  for c in max_cliques(g) {
    // 單點團無需覆蓋（含不屬任何超邊之孤立頂點）
    if popc(c) >= 2 && !h.edges.iter().any(fn(e) { (c & e) == c }) {
      return false
    }
  }
  true
}

///|
/// T4-hg-4 最大熵黏合：以 IPFP 由超邊邊緣族黏合出聯合（ζ-性質）：
/// margs[k] 為 edges[k] 上之邊緣（遮罩 rank 編碼）。回傳聯合（1×2^n）。
pub fn hypergraph_glue(
  h : Hypergraph,
  margs : Array[@markov.Kernel],
  n_pass : Int32,
) -> @markov.Kernel {
  if margs.length() != h.edges.length() {
    abort("hypergraph_glue: one marginal per hyperedge")
  }
  ipfp(margs, h.edges, h.n, n_pass)
}

///|
/// T4-hg-4 殘差：聯合在每超邊上之邊緣 = 給定邊緣（最大差）。
pub fn hypergraph_glue_residual(
  joint : @markov.Kernel,
  h : Hypergraph,
  margs : Array[@markov.Kernel],
) -> Double {
  ipfp_marginal_residual(joint, margs, h.edges)
}

///|
/// ===== 三空間特化（普適定理置換：T4-hg-1..4 → 正交／對偶／商） =====
///   [正交空間] T4-hg-5 `hg_orth_check`：邊緣約束之仿射投影
///     Π_e(j) = j + (m_e − marg_e j)/|纖維| 為正交投影（對稱冪等），
///     IPFP 最大熵聯合為兩約束投影的共同不動點。
///   [對偶空間] T4-hg-6 `hg_dual_check`：關聯配對 ⟨C u, f⟩ = ⟨u, Cᵀ f⟩
///     （超邊–頂點關聯矩陣為對偶態射）＋ 對偶對合 Cᵀᵀ = C（dual∘dual ≅ id）。
///   [商空間]   T4-hg-7 `hg_quot_check`：α-非循環的 GYO 商化約——
///     反複商去（孤立頂點／被包含超邊／耳頂點）後清空 ⟺ is_acyclic
///     （弦且共形），於 n=3 全體128 超圖族窮舉核驗。

///|
/// GYO 化約（獨立判準）：反複 (a) 刪不在任何超邊之頂點、(b) 刪被包含超邊、
/// (c) 刪只屬一條超邊之頂點（耳）；全部清空 ⟺ α-非循環。
fn gyo_empties(h : Hypergraph) -> Bool {
  let n = h.n
  let mut edges : Array[Int32] = []
  for e in h.edges {
    edges.push(e)
  }
  let mut changed = true
  while changed {
    changed = false
    // (a) 只保留在存活頂點上的部分；(b) 刪被包含超邊
    let mut used = 0
    for e in edges {
      used = used | e
    }
    let kept : Array[Int32] = []
    for i0 in 0..<edges.length() {
      let e = edges[i0]
      let ee = e & used
      if ee == 0 {
        changed = true
      } else {
        let mut dominated = false
        for fi in 0..<edges.length() {
          if fi != i0 && (ee & edges[fi]) == ee {
            dominated = true
          }
        }
        if dominated {
          changed = true
        } else {
          kept.push(ee)
        }
      }
    }
    edges = kept
    // (c) 耳頂點：只屬於一條超邊 → 從該邊移除
    for v in 0..<n {
      let mut cnt = 0
      let mut which = -1
      for e in edges {
        if ((e >> v) & 1) == 1 {
          cnt = cnt + 1
          which = e
        }
      }
      if cnt == 1 && which >= 0 {
        let mut i = 0
        while i < edges.length() {
          if edges[i] == which {
            edges[i] = edges[i] ^ (1 << v)
            changed = true
          }
          i = i + 1
        }
      } else if cnt == 0 {
        // 孤立頂點：無事可做（used已排除）
      }
    }
  }
  edges.length() == 0
}

///|
/// 邊緣約束之仿射投影 Π_e（全體 2^n 聯合表上；m_e 為給定邊緣、遮罩 rank 編碼）。
fn marg_project(
  j : Array[Double],
  e_mask : Int32,
  n : Int32,
  m_e : Array[Double],
) -> Array[Double] {
  let total = 1 << n
  let esz = @markov.mask_size(e_mask)
  let marg = Array::make(esz, 0.0)
  for t in 0..<total {
    let ke = @markov.rank_of(t & e_mask, e_mask)
    marg[ke] = marg[ke] + j[t]
  }
  let fiber = total / esz
  Array::makei(total, fn(t) {
    let ke = @markov.rank_of(t & e_mask, e_mask)
    j[t] + (m_e[ke] - marg[ke]) / fiber.to_double()
  })
}

///|
/// T4-hg-5 正交特化：投影對稱冪等 + IPFP 聯合為共同不動點。
pub fn hg_orth_check() -> Bool {
  let h = Hypergraph(n=3, [0b011, 0b110])
  let mu01 = @markov.Kernel(rows=1, cols=4, fn(_, col) {
    [0.3, 0.1, 0.2, 0.4][col]
  })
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
  // (1)(2) 隨機表上的對稱冪等
  let a = Array::makei(8, fn(t) { (t * 5 % 7).to_double() * 0.3 - 0.9 })
  let mut ok = true
  for ei in 0..<2 {
    let em = if ei == 0 { 0b011 } else { 0b110 }
    let m_e = if ei == 0 {
      Array::makei(4, fn(k) { @markov.at(mu01, 0, k) })
    } else {
      Array::makei(4, fn(k) { @markov.at(mu12, 0, k) })
    }
    let pa = marg_project(a, em, 3, m_e)
    let ppa = marg_project(pa, em, 3, m_e)
    for t in 0..<8 {
      if (pa[t] - ppa[t]).abs() > 1.0e-12 || pa[t].is_nan() {
        ok = false
      }
    }
    // 可行性：Πa 之邊緣 = target
    let esz = @markov.mask_size(em)
    let marg = Array::make(esz, 0.0)
    for t in 0..<8 {
      let k = @markov.rank_of(t & em, em)
      marg[k] = marg[k] + pa[t]
    }
    for k in 0..<esz {
      if (marg[k] - m_e[k]).abs() > 1.0e-12 {
        ok = false
      }
    }
    // 變分正交：殘差在纖維差方向為零（⊥ 切空間）
    let outside = 0b111 ^ em
    for t in 0..<8 {
      let r0 = a[t] - pa[t]
      let r1 = a[t ^ outside] - pa[t ^ outside]
      if (r0 - r1).abs() > 1.0e-10 {
        ok = false
      }
    }
  }
  // (3) IPFP 聯合為兩約束之共同不動點
  let j = hypergraph_glue(h, [mu01, mu12], 80)
  let jt = Array::makei(8, fn(t) { @markov.at(j, 0, t) })
  for ei in 0..<2 {
    let em = if ei == 0 { 0b011 } else { 0b110 }
    let m_e = if ei == 0 {
      Array::makei(4, fn(k) { @markov.at(mu01, 0, k) })
    } else {
      Array::makei(4, fn(k) { @markov.at(mu12, 0, k) })
    }
    let pj = marg_project(jt, em, 3, m_e)
    for t in 0..<8 {
      if (pj[t] - jt[t]).abs() > 1.0e-5 {
        ok = false
      }
    }
  }
  ok
}

///|
/// T4-hg-6 對偶特化：關聯配對恆等式 + 對偶對合。
pub fn hg_dual_check() -> Bool {
  let mut ok = true
  for code in 0..<2 {
    let edges = if code == 0 {
      [0b011, 0b110]
    } else {
      [0b001, 0b010, 0b100, 0b011]
    }
    let n = 3
    let h = Hypergraph(n~, edges)
    let m = h.edges.length()
    let u = Array::makei(n, fn(i) { (i * 7 % 5).to_double() * 0.5 - 1.0 })
    let f = Array::makei(m, fn(i) { (i * 3 % 4).to_double() * 0.7 - 0.9 })
    // C u（超邊側）與 Cᵀ f（頂點側）
    let mut lhs = 0.0
    let mut rhs = 0.0
    for e in 0..<m {
      let mut s = 0.0
      for v in 0..<n {
        if ((h.edges[e] >> v) & 1) == 1 {
          s = s + u[v]
        }
      }
      lhs = lhs + s * f[e]
    }
    for v in 0..<n {
      let mut s = 0.0
      for e in 0..<m {
        if ((h.edges[e] >> v) & 1) == 1 {
          s = s + f[e]
        }
      }
      rhs = rhs + u[v] * s
    }
    if (lhs - rhs).abs() > 1.0e-12 {
      ok = false
    }
    if !dual_involution_witness(h) {
      ok = false
    }
  }
  ok
}

///|
/// T4-hg-7 商特化：GYO 商化約 ⟺ α-非循環（n=3 全體128 族窮舉）。
pub fn hg_quot_check() -> Bool {
  let subsets = [1, 2, 4, 3, 5, 6, 7] // {0},{1},{2},{0,1},{0,2},{1,2},{0,1,2}
  let mut ok = true
  for code in 0..<128 {
    let edges : Array[Int32] = []
    for i in 0..<7 {
      if ((code >> i) & 1) == 1 {
        edges.push(subsets[i])
      }
    }
    let h = Hypergraph(n=3, edges)
    let a = is_acyclic(h)
    let b = gyo_empties(h)
    if a != b {
      ok = false
    }
  }
  ok
}
