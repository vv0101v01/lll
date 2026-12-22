///|
/// ---------------- 範疇5：動態組織範疇 ----------------
/// 組織 = 有向圖（鄰接 Bool 陣 n×n）+ 節點狀態（長 n 向量）。
/// 態射 = 嵌入 f : V ↪ V'（單射 + 保邊：adj(i,j) ⟹ adj'(f i, f j)）——
/// 組織重構（增節點、保連接）之可執行模型。
/// 狀態輸送 transport(f, s)：s 沿嵌入搬移。
/// 定理：
///   T5-dynorg-1 恆等為嵌入；嵌入複合仍為嵌入（封閉）。
///   T5-dynorg-2 輸送涵子性：transport(g∘f) = transport(g)∘transport(f)（殘差 0）。

///|
/// 判定：f（長 src_n、值域 < dst_n）為圖嵌入（單射 + 保邊）。
pub fn is_org_embedding(
  src : Array[Bool],
  src_n : Int32,
  dst : Array[Bool],
  dst_n : Int32,
  f : Array[Int32],
) -> Bool {
  if f.length() != src_n ||
    src.length() != src_n * src_n ||
    dst.length() != dst_n * dst_n {
    return false
  }
  // 單射
  for i in 0..<src_n {
    if f[i] < 0 || f[i] >= dst_n {
      return false
    }
    for j in (i + 1)..<src_n {
      if f[i] == f[j] {
        return false
      }
    }
  }
  // 保邊
  for i in 0..<src_n {
    for j in 0..<src_n {
      if src[i * src_n + j] && !dst[f[i] * dst_n + f[j]] {
        return false
      }
    }
  }
  true
}

///|
/// 狀態輸送：新狀態[f(i)] = s[i]（嵌入單射故良定；他點為 0）。
pub fn org_transport(
  f : Array[Int32],
  dst_n : Int32,
  s : Array[Double],
) -> Array[Double] {
  if f.length() != s.length() {
    abort("org_transport: length mismatch")
  }
  let out = Array::make(dst_n, 0.0)
  for i in 0..<s.length() {
    if f[i] < 0 || f[i] >= dst_n {
      abort("org_transport: index out of range")
    }
    out[f[i]] = s[i]
  }
  out
}

///|
/// 複合嵌入（作為態射複合）。
pub fn org_compose(f : Array[Int32], g : Array[Int32]) -> Array[Int32] {
  // (g∘f)(i) = g[f[i]]（f: V→W、g: W→U）
  Array::makei(f.length(), fn(i) {
    if f[i] < 0 || f[i] >= g.length() {
      abort("org_compose: index out of range")
    }
    g[f[i]]
  })
}

///|
/// T5-dynorg-1 恆等嵌入。
pub fn org_identity_embedding(n : Int32) -> Bool {
  let adj = Array::makei(n * n, fn(t) { t / n != t % n }) // 完全圖（除自環）
  let id = Array::makei(n, fn(i) { i })
  is_org_embedding(adj, n, adj, n, id)
}

///|
/// T5-dynorg-1 複合封閉：嵌入 f、g ⟹ g∘f 為嵌入。
pub fn org_compose_closure_residual(
  a : Array[Bool],
  na : Int32,
  b : Array[Bool],
  nb : Int32,
  c : Array[Bool],
  nc : Int32,
  f : Array[Int32],
  g : Array[Int32],
) -> Double {
  if !is_org_embedding(a, na, b, nb, f) || !is_org_embedding(b, nb, c, nc, g) {
    return 1.0e300
  }
  let h = org_compose(f, g)
  if is_org_embedding(a, na, c, nc, h) {
    0.0
  } else {
    1.0
  }
}

///|
/// T5-dynorg-2 輸送涵子性：transport(g∘f) = transport(g)∘transport(f)。
/// （右側 = 先在 W 輸送、再在 U 輸送；中間域外補 0 後搬移。）
pub fn transport_functorial_residual(
  f : Array[Int32],
  nb : Int32,
  g : Array[Int32],
  nc : Int32,
  s : Array[Double],
) -> Double {
  let lhs = org_transport(org_compose(f, g), nc, s)
  let mid = org_transport(f, nb, s)
  let rhs = org_transport(g, nc, mid)
  let mut mx = 0.0
  for i in 0..<nc {
    let d = (lhs[i] - rhs[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}
