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
  res : Int32 // 類數（建構時預計算）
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
  let d : CoendData = { n, pts, edges, res: 0, }
  { ..d, res: @markov.class_count(coend_classes(d)), }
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
/// 餘端商映射的類別編號（union-find；回傳每個全局點的類 id，壓縮至 0..k-1）。
pub fn coend_classes(d : CoendData) -> Array[Int32] {
  let total = total_pts(d)
  if total < 1 {
    abort("coend_classes: empty coend")
  }
  @markov.equiv_classes(total, d.edges)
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
  let k = @markov.class_count(cls)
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
