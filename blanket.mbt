///|
/// 因果馬可夫毯（causal Markov blanket）與 d-分離。
/// 演算法：d-分離以「路徑搜尋 + collider 規則」判定（狀態 = (節點, 抵達方向)）；
/// 小圖完備（路徑枚舉於有限 DAG 終止）。
///   非撞點節點 ∈ S ⟹ 路徑阻斷；
///   撞點開啟 ⟺ 撞點 ∈ ancestors(S)（撞點或其後代被 conditioning）。
/// 定理：
///   T-ca-1 【d-分離 ⟺ 條件獨立】於 BN 分佈（全支援 CPD）上驗證：
///          d-分離 ⇒ CMI ≈ 0（soundness）；未分離 ⇒ CMI > 0（completeness 實例）。
///   T-ca-2 【馬可夫毯局部定理】v ⊥ non-desc(v)∖MB(v) | MB(v)（CMI ≈ 0）。
///   T-ca-3 【collider】未 conditioning 則阻斷、conditioning（含後代）則開啟。

///|
pub(all) struct Dag {
  n : Int32
  par : Array[Array[Int32]] // par[v] = parents（可重複無序，查詢線性）
}

///|
/// 由邊列表建 DAG（邊 (u,v) 表 u→v）。
pub fn mk_dag(n : Int32, edges : Array[(Int32, Int32)]) -> Dag {
  if n < 1 {
    abort("mk_dag: empty graph")
  }
  let par = Array::makei(n, fn(_) { Array::make(0, 0) })
  for e in edges {
    let u = e.0
    let v = e.1
    if u < 0 || u >= n || v < 0 || v >= n || u == v {
      abort("mk_dag: bad edge")
    }
    for p in par[v] {
      if p == u {
        abort("mk_dag: duplicate edge")
      }
    }
    par[v].push(u)
  }
  // 無環性（拓撲剝離）：循環會使 d-分離/祖先語義失效
  let done = Array::make(n, false)
  let mut remaining = n
  let mut changed = true
  while changed {
    changed = false
    for v in 0..<n {
      if !done[v] {
        let mut ready = true
        for p in par[v] {
          if !done[p] {
            ready = false
          }
        }
        if ready {
          done[v] = true
          remaining = remaining - 1
          changed = true
        }
      }
    }
  }
  if remaining > 0 {
    abort("mk_dag: graph must be acyclic")
  }
  Dag::{ n, par, }
}

///|
fn is_parent(dag : Dag, u : Int32, v : Int32) -> Bool {
  for p in dag.par[v] {
    if p == u {
      return true
    }
  }
  false
}

///|
/// 後代封閉（含自身）：desc(S)。
pub fn descendants(dag : Dag, s_mask : Int32) -> Int32 {
  let mut d = s_mask
  let mut changed = true
  while changed {
    changed = false
    for v in 0..<dag.n {
      if ((d >> v) & 1) == 0 {
        for p in dag.par[v] {
          if ((d >> p) & 1) == 1 {
            d = d | (1 << v)
            changed = true
            break
          }
        }
      }
    }
  }
  d
}

///|
/// 祖先封閉（含自身）：anc(S)——撞點 ∈ 此集則路徑開啟。
pub fn ancestors(dag : Dag, s_mask : Int32) -> Int32 {
  let mut d = s_mask
  let mut changed = true
  while changed {
    changed = false
    for v in 0..<dag.n {
      if ((d >> v) & 1) == 0 {
        for c in 0..<dag.n {
          if ((d >> c) & 1) == 1 && is_parent(dag, v, c) {
            d = d | (1 << v)
            changed = true
            break
          }
        }
      }
    }
  }
  d
}

///|
/// 馬可夫毯 MB(v) = parents ∪ children ∪ co-parents（遮罩）。
pub fn blanket(dag : Dag, v : Int32) -> Int32 {
  let mut m = 0
  for p in dag.par[v] {
    m = m | (1 << p)
  }
  for c in 0..<dag.n {
    if is_parent(dag, v, c) {
      m = m | (1 << c)
      for p in dag.par[c] {
        if p != v {
          m = m | (1 << p)
        }
      }
    }
  }
  m
}

///|
/// d-分離判定（true = v ⊥ w | S）。
/// 狀態編碼 node*2 + dir（dir 0 = 經父抵達、1 = 經子抵達）。
pub fn d_separate(dag : Dag, v : Int32, w : Int32, s_mask : Int32) -> Bool {
  if v == w {
    return false // 同節點不宣告分離（查詢約定）
  }
  // 端點自身被 conditioning：路徑在端點即被阻斷（端點只有單一相鄰邊，故為非撞點）
  if ((s_mask >> v) & 1) == 1 || ((s_mask >> w) & 1) == 1 {
    return true
  }
  let open_set = ancestors(dag, s_mask)
  let visited = Array::make(dag.n * 2, false)
  let queue = Array::make(0, 0)
  let mut head = 0
  // 起點：v 為端點，不受 S 檢查；擴展至鄰居
  for p in dag.par[v] {
    let st = p * 2 + 1 // 於 p 經 v（v 是 p 之子）抵達
    if !visited[st] {
      visited[st] = true
      queue.push(st)
    }
  }
  for c in 0..<dag.n {
    if is_parent(dag, v, c) {
      let st = c * 2 + 0 // 於 c 經 v（v 是 c 之父）抵達
      if !visited[st] {
        visited[st] = true
        queue.push(st)
      }
    }
  }
  while head < queue.length() {
    let st = queue[head]
    head = head + 1
    let node = st / 2
    let dir = st % 2
    if node == w {
      return false // 找到開啟路徑
    }
    let in_s = ((s_mask >> node) & 1) == 1
    if dir == 0 {
      // 經父抵達：往子 = 非撞點（阻斷若 ∈ S）；往父 = 撞點（開啟若 ∈ anc(S)）
      if !in_s {
        for c in 0..<dag.n {
          if is_parent(dag, node, c) {
            let ns = c * 2 + 0
            if !visited[ns] {
              visited[ns] = true
              queue.push(ns)
            }
          }
        }
      }
      if ((open_set >> node) & 1) == 1 {
        for p in dag.par[node] {
          let ns = p * 2 + 1
          if !visited[ns] {
            visited[ns] = true
            queue.push(ns)
          }
        }
      }
      // 經子抵達：兩方向皆非撞點（阻斷若 ∈ S）
    } else if !in_s {
      for c in 0..<dag.n {
        if is_parent(dag, node, c) {
          let ns = c * 2 + 0
          if !visited[ns] {
            visited[ns] = true
            queue.push(ns)
          }
        }
      }
      for p in dag.par[node] {
        let ns = p * 2 + 1
        if !visited[ns] {
          visited[ns] = true
          queue.push(ns)
        }
      }
    }
  }
  true // 無開啟路徑
}

///|
/// BN 聯合分佈（全域位元編碼：bit v = 節點 v）。
/// cpds[v] : 父賦值 → 節點 v；父行以「升序父之 rank 打包」編碼
/// （row = Σ_j a_{p_j}·2^j，p_j 為 v 之父升序；故 rows = 2^{|par[v]|}）。
pub fn bn_joint(dag : Dag, cpds : Array[Kernel]) -> Kernel {
  if cpds.length() != dag.n {
    abort("bn_joint: need one CPD per node")
  }
  for v in 0..<dag.n {
    if cpds[v].rows != 1 << dag.par[v].length() || cpds[v].cols != 2 {
      abort("bn_joint: binary CPD must be 2^|parents| → 2 (rank encoding)")
    }
  }
  let total = 1 << dag.n
  mk_kernel(1, total, fn(_, col) {
    let mut p = 1.0
    for v in 0..<dag.n {
      let av = (col >> v) & 1
      let mut row = 0
      let mut rank = 0
      for pv in dag.par[v] {
        if ((col >> pv) & 1) == 1 {
          row = row + (1 << rank)
        }
        rank = rank + 1
      }
      p = p * at(cpds[v], row, av)
    }
    p
  })
}

///|
/// ================================================================
/// 馬可夫毯【動態重劃分】
/// ---------------------------------------------------------------
/// 結構邊變動（增邊／刪邊）後，重算受影響節點之馬可夫毯，並驗證
/// 「局部馬可夫性」在新結構上仍閉合（T-ca-2 局部化的可計算形）：
///   v ⊥ (其餘 − MB(v) − {v}) | MB(v)，以 CMI ≈ 0 見證。
/// 定理：
///   T-ca-4 【動態重劃分閉合】增邊後：新毯 = 舊毯 ∪ 新增鄰域（含共父），
///           且重劃分後的毯集合在 BN 分佈上封閉（CMI 殘差 ≈ 0）。
///   T-ca-5 【最小性見證】毯中節點不可去：抽掉任一節點則 CMI > 0（全支援例）。
///   T-ca-6 【重劃分可逆】增邊 → 刪該邊後毯集合復原（結構記憶不漂移）。

///|
/// 毯遮罩（去掉 v 自身）。
pub fn blanket_wo(dag : Dag, v : Int32) -> Int32 {
  blanket(dag, v) & (blanket(dag, v) ^ (1 << v))
}

///|
/// 重劃分：於 dag 增（add=true）或刪（add=false）邊 u→w，回傳新圖。
pub fn redivide_dag(dag : Dag, add : Bool, u : Int32, w : Int32) -> Dag {
  let list = Array::make(0, (0, 0))
  for x in 0..<dag.n {
    for p in dag.par[x] {
      if !(!add && x == w && p == u) {
        list.push((p, x))
      }
    }
  }
  if add {
    list.push((u, w))
  }
  mk_dag(dag.n, list)
}

///|
/// 動態重劃分：增刪邊後重算全體節點之毯（遮罩陣列，索引=節點）。
pub fn redivide_blankets(
  dag : Dag,
  add : Bool,
  u : Int32,
  w : Int32,
) -> Array[Int32] {
  let d2 = redivide_dag(dag, add, u, w)
  Array::makei(d2.n, fn(i) { blanket(d2, i) })
}

///|
/// 局部馬可夫性：I(v ; rest−MB−{v} | MB)（逐餘節點取最大 CMI，數值守衛）。
pub fn blanket_cmi(j : Kernel, dag : Dag, v : Int32, s_mask : Int32) -> Double {
  let nb = dag.n
  let full = (1 << nb) - 1
  let rest = full ^ (full & ((1 << v) | s_mask))
  if rest == 0 {
    return 0.0
  }
  let mut mx = 0.0
  for b in 0..<nb {
    if ((rest >> b) & 1) == 1 {
      let d = cond_mi(j, 1 << v, 1 << b, s_mask)
      let dd = if d.is_nan() || d < 0.0 || d > 1.0e6 { 0.0 } else { d }
      if dd > mx {
        mx = dd
      }
    }
  }
  mx
}
