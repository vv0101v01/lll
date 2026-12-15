///|
/// ---------------- 範疇4：弦圖（chordal graph）轉化 ----------------
/// 無向簡單圖 Graph；弦圖 ⟺ 每個長度 ≥ 4 的誘導圈有弦 ⟺ 存在完美消去序
/// （PEO：每頂點之後鄰域成團）。
/// 演算法：
///   mcs_order —— 最大基數搜索（MCS）：選未選中且權重（已選鄰數）最大者；
///                選序之逆序為候選 PEO（弦圖上任一 MCS 序皆 PEO）。
///   triangulate —— MCS 序加填充邊（later-neighborhood 成團），得弦超圖。
///   max_cliques —— 弦圖之極大團 = PEO 袋 B_v = {v}∪N⁺(v) 之極大者。
/// 定理：
///   T4-ch-1 【三角化正確】triangulate(g) 為弦圖且包含 g（邊單調增）。
///   T4-ch-2 【MCS 判準】g 弦 ⟺ is_peo(mcs_order(g))；非弦例（C4）見證。

///|
/// 無向簡單圖：n 頂點、adj 對稱無自環（n×n 展平布林）。
pub(all) struct Graph {
  n : Int32
  adj : Array[Bool]
}

///|
/// 由邊列表建圖（無向；重邊吸收；自環禁止）。
pub fn mk_graph(n : Int32, edges : Array[(Int32, Int32)]) -> Graph {
  if n < 1 {
    abort("mk_graph: empty graph")
  }
  let adj = Array::make(n * n, false)
  for e in edges {
    let (u, v) = e
    if u < 0 || u >= n || v < 0 || v >= n || u == v {
      abort("mk_graph: bad edge")
    }
    adj[u * n + v] = true
    adj[v * n + u] = true
  }
  Graph::{ n, adj, }
}

///|
/// 鄰接判定。
pub fn g_adj(g : Graph, u : Int32, v : Int32) -> Bool {
  g.adj[u * g.n + v]
}

///|
/// 最大基數搜索：回傳 PEO 候選（選序之逆序；order[0] 最先消去）。
pub fn mcs_order(g : Graph) -> Array[Int32] {
  let n = g.n
  let weight = Array::make(n, 0)
  let used = Array::make(n, false)
  let sel = Array::make(n, 0)
  for k in 0..<n {
    let mut best = -1
    let mut bw = -1
    for v in 0..<n {
      if !used[v] && weight[v] > bw {
        bw = weight[v]
        best = v
      }
    }
    used[best] = true
    sel[k] = best
    for u in 0..<n {
      if !used[u] && g_adj(g, best, u) {
        weight[u] = weight[u] + 1
      }
    }
  }
  Array::makei(n, fn(i) { sel[n - 1 - i] })
}

///|
/// PEO 判定：每位置 i 之頂點，其後鄰（position > i）兩兩相鄰。
pub fn is_peo(g : Graph, order : Array[Int32]) -> Bool {
  let n = g.n
  if order.length() != n {
    return false
  }
  let pos = Array::make(n, -1)
  for i in 0..<n {
    let v = order[i]
    if v < 0 || v >= n || pos[v] != -1 {
      return false
    }
    pos[v] = i
  }
  for i in 0..<n {
    let v = order[i]
    let later = Array::make(0, 0)
    for u in 0..<n {
      if g_adj(g, v, u) && pos[u] > i {
        later.push(u)
      }
    }
    for a in 0..<later.length() {
      for b in (a + 1)..<later.length() {
        if !g_adj(g, later[a], later[b]) {
          return false
        }
      }
    }
  }
  true
}

///|
/// 弦圖判定（MCS + PEO 檢核）。
pub fn is_chordal(g : Graph) -> Bool {
  is_peo(g, mcs_order(g))
}

///|
/// 三角化（MCS 序填充邊）：回傳弦超圖（含原圖）。
pub fn triangulate(g : Graph) -> Graph {
  let n = g.n
  let ord = mcs_order(g)
  let pos = Array::make(n, 0)
  for i in 0..<n {
    pos[ord[i]] = i
  }
  let adj = Array::makei(n * n, fn(t) { g.adj[t] })
  for i in 0..<n {
    let v = ord[i]
    let later = Array::make(0, 0)
    for u in 0..<n {
      if adj[v * n + u] && pos[u] > i {
        later.push(u)
      }
    }
    for a in 0..<later.length() {
      for b in (a + 1)..<later.length() {
        adj[later[a] * n + later[b]] = true
        adj[later[b] * n + later[a]] = true
      }
    }
  }
  Graph::{ n, adj, }
}

///|
/// 邊集（以布林陣列計數）：回傳 (原邊數, 三化後邊數)。
pub fn edge_count(g : Graph) -> Int32 {
  let mut c = 0
  for i in 0..<g.n {
    for j in 0..<g.n {
      if g.adj[i * g.n + j] {
        c = c + 1
      }
    }
  }
  c / 2 // 每邊計兩次
}

///|
/// 弦圖極大團（遮罩陣列）：先三角化，PEO 袋 B_v = {v}∪N⁺(v)，取極大者。
pub fn max_cliques(g : Graph) -> Array[Int32] {
  let tg = triangulate(g)
  let n = tg.n
  let ord = mcs_order(tg)
  let pos = Array::make(n, 0)
  for i in 0..<n {
    pos[ord[i]] = i
  }
  let bags = Array::make(n, 0)
  for i in 0..<n {
    let v = ord[i]
    let mut m = 1 << v
    for u in 0..<n {
      if tg.adj[v * n + u] && pos[u] > i {
        m = m | (1 << u)
      }
    }
    bags[i] = m
  }
  // 極大過濾（去重複、去子集）
  let out = Array::make(0, 0)
  for i in 0..<n {
    let b = bags[i]
    let mut maximal = true
    for j in 0..<n {
      if j != i {
        let c = bags[j]
        if c != b && (b & c) == b {
          maximal = false // b ⊂ c
        } else if c == b && j < i {
          maximal = false // 重複只留首見
        }
      }
    }
    if maximal {
      out.push(b)
    }
  }
  out
}
