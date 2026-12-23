///|
/// ---------------- 範疇2：餘端與雙自然性（有限 profunctor 實例） ----------------
/// 餘端 ∫^c P(c,c) = ∐_c P(c,c) / ~，等價 ~ 由雙自然性生成：
/// 對態射 u : c→d 與 x ∈ P(c,d)：(c, P(c,u)(x)) ~ (d, P(u,d)(x))。
/// 定理：
///   T2-co-1 泛性質（機械驗證）：h 在同類上為常數 ⟺ 存在唯一 h′ 經商映射分解。
///   T2-co-2 同調實例：連通 zigzag → 單類；兩連通分量 → 兩類（π₀ 實例）。

///|
pub struct CoendData {
  n : Int32 // 物件數
  pts : Array[Int32] // pts[c] = |P(c,c)|
  edges : Array[(Int32, Int32)] // 全局點對（由雙自然性識別）
}

///|
/// 不變量：每個物件恰有一個點數；點對落在全局點範圍 [0, Σ pts)。
pub fn CoendData::CoendData(
  n~ : Int32,
  pts~ : Array[Int32],
  edges~ : Array[(Int32, Int32)] = [],
) -> CoendData {
  if n < 1 || pts.length() != n || !pts.all(p => p >= 0) {
    abort("CoendData: need one non-negative point count per object")
  }
  let total = pts.fold(init=0, (a, p) => a + p)
  for e in edges {
    if e.0 < 0 || e.0 >= total || e.1 < 0 || e.1 >= total {
      abort("CoendData: edge endpoint out of range")
    }
  }
  { n, pts, edges, }
}

///|
/// 全局點編號 (c, i) → offset(c) + i（包內用；外部經 dina_pairs 建邊）。
fn global_id(d : CoendData, c : Int32, i : Int32) -> Int32 {
  if c < 0 || c >= d.n || i < 0 || i >= d.pts[c] {
    abort("global_id: point out of range")
  }
  let mut off = 0
  let mut k = 0
  while k < c {
    off = off + d.pts[k]
    k = k + 1
  }
  off + i
}

///|
fn total_pts(d : CoendData) -> Int32 {
  let mut s = 0
  for p in d.pts {
    s = s + p
  }
  s
}

///|
/// 對態射 u : c→d 的雙自然性配對：x ∈ P(c,d) 以 0..|x|-1 索引，
/// l_u[x] = P(c,u)(x) ∈ P(c,c)、r_u[x] = P(u,d)(x) ∈ P(d,d)。
pub fn dina_pairs(
  d : CoendData,
  c : Int32,
  dd : Int32,
  l_u : Array[Int32],
  r_u : Array[Int32],
) -> Array[(Int32, Int32)] {
  if l_u.length() != r_u.length() {
    abort("dina_pairs: action tables must match")
  }
  let out = Array::make(0, (0, 0))
  for q in 0..<l_u.length() {
    out.push((global_id(d, c, l_u[q]), global_id(d, dd, r_u[q])))
  }
  out
}

///|
fn uf_find(parent : Array[Int32], x : Int32) -> Int32 {
  let mut root = x
  while parent[root] != root {
    root = parent[root]
  }
  let mut cur = x
  while parent[cur] != root {
    let nxt = parent[cur]
    parent[cur] = root
    cur = nxt
  }
  root
}

///|
/// 餘端商映射的類別編號（union-find；回傳每個全局點的類 id，壓縮至 0..k-1）。
pub fn coend_classes(d : CoendData) -> Array[Int32] {
  let total = total_pts(d)
  if total < 1 {
    abort("coend_classes: empty coend")
  }
  let parent = Array::makei(total, fn(i) { i })
  for e in d.edges {
    let a = e.0
    let b = e.1
    if a < 0 || a >= total || b < 0 || b >= total {
      abort("coend_classes: edge out of range")
    }
    let ra = uf_find(parent, a)
    let rb = uf_find(parent, b)
    if ra != rb {
      parent[ra] = rb
    }
  }
  // 壓縮類 id
  let rep = Array::make(total, -1)
  let mut k = 0
  for i in 0..<total {
    let r = uf_find(parent, i)
    if rep[r] < 0 {
      rep[r] = k
      k = k + 1
    }
    rep[i] = rep[r]
  }
  rep
}

///|
pub fn n_classes(cls : Array[Int32]) -> Int32 {
  let mut k = 0
  for c in cls {
    if c + 1 > k {
      k = c + 1
    }
  }
  k
}

///|
/// 泛性質判定（T2-co-1）：h : 全局點 → 值。
/// 若 h 常數於同類（雙自然），回傳唯一因子 h′（唯一性由商映射滿射保證）；否則 None。
pub fn coend_factor(
  d : CoendData,
  cls : Array[Int32],
  h : Array[Int32],
) -> Array[Int32]? {
  let total = total_pts(d)
  if h.length() != total || cls.length() != total {
    abort("coend_factor: shape mismatch")
  }
  let k = n_classes(cls)
  let h2 = Array::make(k, 0)
  let seen = Array::make(k, false)
  for i in 0..<total {
    let c = cls[i]
    if !seen[c] {
      seen[c] = true
      h2[c] = h[i]
    } else if h2[c] != h[i] {
      return None // 非常數於類 → 非雙自然 → 無因子
    }
  }
  Some(h2)
}

///|
/// ===== 三空間特化（普適定理置換：T2-co-1..2 → 正交／對偶／商） =====
///   [正交空間] T2-co-3 `co_orth_check`：類指示投影 P（對各類取均值）
///     為正交投影——對稱、冪等；不變 ⇔ 向量常數於類（真投影見證）。
///   [對偶空間] T2-co-4 `co_dual_check`：雙自然配對的分解刻畫——
///     h 常數於類 ⟺ 所有配對 (a,b) 同值且 coend_factor 存在；違配對即無因子。
///   [商空間]   T2-co-5 `co_quot_check`：π₀ 實例（連通/分離）＋
///     泛性質唯一提升 h = h′∘π（重建殘差 0、分離見證）。

///|
/// 類均值投影 P（cls 為類 id 陣列）。
fn class_project(x : Array[Double], cls : Array[Int32]) -> Array[Double] {
  let n = x.length()
  let k = n_classes(cls)
  let sum = Array::make(k, 0.0)
  let cnt = Array::make(k, 0)
  for i in 0..<n {
    let c = cls[i]
    sum[c] = sum[c] + x[i]
    cnt[c] = cnt[c] + 1
  }
  Array::makei(n, fn(i) { sum[cls[i]] / cnt[cls[i]].to_double() })
}

///|
/// T2-co-3 正交特化：類投影對稱冪等 + 不變⇔常數。
pub fn co_orth_check() -> Bool {
  // 兩類夾具：{0,1}、{2}
  let d = CoendData(n=1, pts=[3], edges=[(0, 1)])
  let cls = coend_classes(d)
  if n_classes(cls) != 2 {
    return false
  }
  let v = [1.5, -2.0, 0.5]
  let w = [-0.5, 1.0, 2.0]
  let pv = class_project(v, cls)
  let ppv = class_project(pv, cls)
  let pw = class_project(w, cls)
  let mut ok = true
  // 冪等
  for i in 0..<3 {
    if (pv[i] - ppv[i]).abs() > 1.0e-12 {
      ok = false
    }
  }
  // 對稱 ⟨Pv, w⟩ = ⟨v, Pw⟩
  let mut lhs = 0.0
  let mut rhs = 0.0
  for i in 0..<3 {
    lhs = lhs + pv[i] * w[i]
    rhs = rhs + v[i] * pw[i]
  }
  if (lhs - rhs).abs() > 1.0e-12 {
    ok = false
  }
  // 不變 ⇔ 常數於類
  let vc = [3.0, 3.0, 3.0]
  let pvc = class_project(vc, cls)
  for i in 0..<3 {
    if (pvc[i] - vc[i]).abs() > 1.0e-12 {
      ok = false
    }
  }
  let mut moved = 0.0
  for i in 0..<3 {
    let d0 = (pv[i] - v[i]).abs()
    if d0 > moved {
      moved = d0
    }
  }
  ok && moved > 1.0e-6
}

///|
/// T2-co-4 對偶特化：配對相容 ⟺ 分解存在（雙向機械驗證）。
pub fn co_dual_check() -> Bool {
  let seed = CoendData(n=2, pts=[2, 1], edges=[])
  let d = CoendData(
    n=2,
    pts=[2, 1],
    edges=dina_pairs(seed, 0, 1, [1], [0]) + [(0, 1)],
  )
  let cls = coend_classes(d)
  let mut ok = true
  // (a) 所有配對被商消沒
  for e in d.edges {
    if cls[e.0] != cls[e.1] {
      ok = false
    }
  }
  // (b) h 常數於類 ⇔ 配對同值 ∧ 因子存在
  let h_good = [7, 7, 7]
  let mut same_good = true
  for e in d.edges {
    if h_good[e.0] != h_good[e.1] {
      same_good = false
    }
  }
  let factor_good = coend_factor(d, cls, h_good)
  if !same_good || factor_good is None {
    ok = false
  }
  match factor_good {
    Some(h2) =>
      for i in 0..<3 {
        if h2[cls[i]] != h_good[i] {
          ok = false
        }
      }
    None => ok = false
  }
  // (c) 違配對 → 無因子（反向見證）
  let h_bad = [7, 8, 7]
  let mut same_bad = true
  for e in d.edges {
    if h_bad[e.0] != h_bad[e.1] {
      same_bad = false
    }
  }
  if same_bad || !(coend_factor(d, cls, h_bad) is None) {
    ok = false
  }
  ok
}

///|
/// T2-co-5 商特化：π₀ 實例 + 泛性質唯一提升 + 分離。
pub fn co_quot_check() -> Bool {
  // π₀：連通 zigzag → 1 類；分離 → 2 類
  let d1 = CoendData(n=1, pts=[3], edges=[(0, 1), (1, 2)])
  let c1 = coend_classes(d1)
  if n_classes(c1) != 1 {
    return false
  }
  let d2 = CoendData(n=1, pts=[3], edges=[(0, 1)])
  let c2 = coend_classes(d2)
  if n_classes(c2) != 2 {
    return false
  }
  // 唯一提升：h = h′∘π 重建殘差 0
  let h = [5, 5, 9]
  match coend_factor(d2, c2, h) {
    Some(h2) => {
      for i in 0..<3 {
        if h2[c2[i]] != h[i] {
          return false
        }
      }
      // 分離：不同類被提升函數分離
      if h2[c2[0]] == h2[c2[2]] {
        return false
      }
      // 商單射：π(a) = π(b) ⟺ h′(πa) = h′(πb)（此 h′ 上）
      for a in 0..<3 {
        for b in 0..<3 {
          let same_cls = c2[a] == c2[b]
          let same_val = h2[c2[a]] == h2[c2[b]]
          if same_cls != same_val {
            return false
          }
        }
      }
      true
    }
    None => false
  }
}
