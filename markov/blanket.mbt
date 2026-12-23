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
pub struct Dag {
  n : Int32
  par : Array[Array[Int32]] // par[v] = 父節點（升序、無重複；CPD 列編碼依此序）
}

///|
/// 由邊列表建 DAG（邊 (u,v) 表 u→v）。
pub fn Dag::Dag(n~ : Int32, edges : Array[(Int32, Int32)]) -> Dag {
  if n < 1 {
    abort("Dag: empty graph")
  }
  let par = Array::makei(n, fn(_) { Array::make(0, 0) })
  for e in edges {
    let u = e.0
    let v = e.1
    if u < 0 || u >= n || v < 0 || v >= n || u == v {
      abort("Dag: bad edge")
    }
    for p in par[v] {
      if p == u {
        abort("Dag: duplicate edge")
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
    abort("Dag: graph must be acyclic")
  }
  for ps in par {
    ps.sort() // bn_joint／twin_joint 之 CPD 列以父節點升序打包
  }
  Dag::{ n, par, }
}

///|
/// CPD 族的形狀：每節點一份 2^|父| → 2。
fn check_cpds(dag : Dag, cpds : Array[Kernel]) -> Unit {
  guard cpds.length() == dag.n else { abort("cpds: need one CPD per node") }
  for v in 0..<dag.n {
    guard cpds[v].rows == 1 << dag.par[v].length() && cpds[v].cols == 2 else {
      abort("cpds: binary CPD must be 2^|parents| → 2 (rank encoding)")
    }
  }
}

///|
/// 從 `seeds` 沿 `next` 可達的全部點（含起點）。
fn reach(
  n : Int32,
  seeds : Array[Int32],
  next : (Int32) -> Array[Int32],
) -> Array[Bool] {
  let seen = Array::make(n, false)
  let stack = seeds.copy()
  while stack.pop() is Some(v) {
    if !seen[v] {
      seen[v] = true
      stack.append(next(v))
    }
  }
  seen
}

///|
/// 每節點的子節點（升冪）。
fn Dag::children(self : Dag) -> Array[Array[Int32]] {
  let out = Array::makei(self.n, _ => [])
  for v, ps in self.par {
    for p in ps {
      out[p].push(v)
    }
  }
  out
}

///|
fn to_mask(flags : Array[Bool]) -> Int32 {
  flags.foldi(init=0, (v, m, on) => if on { m | (1 << v) } else { m })
}

///|
/// 後代封閉（含自身）：desc(S)。
pub fn descendants(dag : Dag, s_mask : Int32) -> Int32 {
  let kids = dag.children()
  to_mask(reach(dag.n, mask_bits(s_mask), v => kids[v]))
}

///|
/// 祖先封閉（含自身）：anc(S)——撞點 ∈ 此集則路徑開啟。
pub fn ancestors(dag : Dag, s_mask : Int32) -> Int32 {
  to_mask(reach(dag.n, mask_bits(s_mask), v => dag.par[v]))
}

///|
/// 馬可夫毯 MB(v) = parents ∪ children ∪ co-parents（遮罩）。
pub fn blanket(dag : Dag, v : Int32) -> Int32 {
  let near = dag.par[v].copy()
  for c in dag.children()[v] {
    near.push(c)
    near.append(dag.par[c].filter(p => p != v))
  }
  near.fold(init=0, (m, u) => m | (1 << u))
}

///|
/// d-分離判定（true = v ⊥ w | S）：在狀態圖上求可達性。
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
  let kids = dag.children()
  let up = u => dag.par[u].map(p => p * 2 + 1)
  let down = u => kids[u].map(c => c * 2)
  let seen = reach(dag.n * 2, up(v) + down(v), st => {
    let node = st / 2
    let through = ((s_mask >> node) & 1) == 0 // 非撞點：∉ S 才通
    if st % 2 == 1 {
      // 經子抵達：兩方向皆非撞點
      return if through { up(node) + down(node) } else { [] }
    }
    // 經父抵達：往子為非撞點；往父為撞點，∈ anc(S) 才通
    let out = if through { down(node) } else { [] }
    if ((open_set >> node) & 1) == 1 {
      out.append(up(node))
    }
    out
  })
  !(seen[w * 2] || seen[w * 2 + 1])
}

///|
/// BN 聯合分佈（全域位元編碼：bit v = 節點 v）。
/// cpds[v] : 父賦值 → 節點 v；父行以「升序父之 rank 打包」編碼
/// （row = Σ_j a_{p_j}·2^j，p_j 為 v 之父升序；故 rows = 2^{|par[v]|}）。
pub fn bn_joint(dag : Dag, cpds : Array[Kernel]) -> Kernel {
  check_cpds(dag, cpds)
  let total = 1 << dag.n
  Kernel(rows=1, cols=total, fn(_, col) {
    let mut p = 1.0
    for v in 0..<dag.n {
      let bit = u => (col >> u) & 1
      p = p * at(cpds[v], cell_of(dag.par[v], bit), bit(v))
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
  blanket(dag, v) & (-1 - (1 << v))
}

///|
/// 重劃分：於 dag 增（add=true）或刪（add=false）邊 u→w，回傳新圖。
pub fn redivide_dag(dag : Dag, edit : Edit, u : Int32, w : Int32) -> Dag {
  let list = Array::make(0, (0, 0))
  for x in 0..<dag.n {
    for p in dag.par[x] {
      if !(edit is Cut && x == w && p == u) {
        list.push((p, x))
      }
    }
  }
  if edit is Add {
    list.push((u, w))
  }
  Dag(n=dag.n, list)
}

///|
/// 動態重劃分：增刪邊後重算全體節點之毯（遮罩陣列，索引=節點）。
pub fn redivide_blankets(
  dag : Dag,
  edit : Edit,
  u : Int32,
  w : Int32,
) -> Array[Int32] {
  let d2 = redivide_dag(dag, edit, u, w)
  Array::makei(d2.n, fn(i) { blanket(d2, i) })
}

///|
/// 局部馬可夫性：I(v ; rest−MB−{v} | MB)（聯合 CMI；逐一節點各自為 0 並不蘊含聯合為 0）。
/// 捨入造成的微負值歸 0；NaN／∞ 原樣傳出（不得當作成立）。
pub fn blanket_cmi(j : Kernel, dag : Dag, v : Int32, s_mask : Int32) -> Double {
  let nb = dag.n
  let full = (1 << nb) - 1
  let rest = full ^ (full & ((1 << v) | s_mask))
  if rest == 0 {
    return 0.0
  }
  let d = cond_mi(j, 1 << v, rest, s_mask)
  if d < 0.0 {
    0.0
  } else {
    d
  }
}
