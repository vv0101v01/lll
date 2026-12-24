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
  res : Bool
}

///|
/// 建超圖（遮罩須非空、位元 ∈ [0,n)；n ≤ 31）。
pub fn Hypergraph::Hypergraph(n~ : Int32, edges : Array[Int32]) -> Hypergraph {
  if n < 1 || n > 31 {
    abort("Hypergraph: vertex count must be 1..31")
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
  let h : Hypergraph = { n, edges: out, res: false, }
  { ..h, res: is_acyclic(h), }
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
    let mask = @markov.mask_of(
      Array::makei(m, i => i).filter(i => ((h.edges[i] >> v) & 1) == 1),
    )
    if mask != 0 {
      out.push(mask)
    }
  }
  let h : Hypergraph = { n: m, edges: out, res: false, }
  { ..h, res: is_acyclic(h), }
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
    if c.popcnt() >= 2 && !h.edges.iter().any(fn(e) { (c & e) == c }) {
      return false
    }
  }
  true
}

///|
/// T4-hg-4 最大熵黏合：以 IPFP 由超邊邊緣族黏合出聯合（ζ-性質）。
/// margs[k] 為 edges[k] 上之邊緣。
pub fn hypergraph_glue(
  h : Hypergraph,
  margs : Array[@markov.Potential],
  sweeps~ : Int32,
) -> Gibbs {
  guard margs.length() == h.edges.length() else {
    abort("hypergraph_glue: one marginal per hyperedge")
  }
  for k, m in margs {
    guard m.vars == @markov.mask_bits(h.edges[k]) else {
      abort("hypergraph_glue: marginal scope must equal hyperedge")
    }
  }
  ipfp(margs, n=h.n, sweeps~)
}
