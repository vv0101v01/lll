///|
/// ---------------- 範疇5.6：動態組織範疇與等距嵌入算子（DynOrg）----------------
/// 實作結構：
///   - 組織 = 有向圖（鄰接矩陣 `n×n`）+ 節點狀態向量；
///   - 態射 = 圖嵌入 `f : V ↪ V'`（單射 + 保邊）；
///   - **算子橋接** `org_embedding_op(f, dst_n) -> TypedOp`：
///     每個單射嵌入 `f : V ↪ V'` 精確誘導等距 `TypedOp` 矩陣 `E_f : ℝ^{|V|} → ℝ^{|V'|}`
///     （滿足 `E_f† ∘ E_f = id_{|V|}` 且 `org_transport(f, dst_n, s) == E_f.apply(s)`！），
///     直接將組織範疇嵌入 `TypedOp` SMC。
///
/// 定理：
///   T5-dynorg-1 恆等為嵌入；嵌入複合封閉（仍為嵌入）。
///   T5-dynorg-2 狀態輸送函子性：transport(g∘f) = transport(g)∘transport(f)。
///   T5-dynorg-3 嵌入等距算子實現：E_f†∘E_f = id 且 E_f·s = transport(f, s)、E_{g∘f} = E_g ∘ E_f。

///|
/// 驗證 f 是否為 `0..<src_n → 0..<dst_n` 之單射。
fn is_injective_map(f : Array[Int32], dst_n : Int32) -> Bool {
  let src_n = f.length()
  if dst_n < src_n {
    return false
  }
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
  true
}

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
  if !is_injective_map(f, dst_n) {
    return false
  }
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
/// 將單射嵌入 `f : V ↪ V'` 實現為等距 `TypedOp` `E_f : |V| → |V'|`（`E_f[f[i], i] = 1`）。
pub fn org_embedding_op(f : Array[Int32], dst_n : Int32) -> TypedOp {
  let src_n = f.length()
  guard src_n >= 1 && is_injective_map(f, dst_n) else {
    abort("org_embedding_op: f must be a non-empty injection into 0..<dst_n")
  }
  let vals = Array::make(dst_n * src_n, 0.0)
  for i in 0..<src_n {
    vals[f[i] * src_n + i] = 1.0
  }
  TypedOp(inn=src_n, out=dst_n, vals)
}

///|
/// 狀態輸送：新狀態[f(i)] = s[i]（校驗單射與邊界，他點補 0）。
pub fn org_transport(
  f : Array[Int32],
  dst_n : Int32,
  s : Array[Double],
) -> Array[Double] {
  guard f.length() == s.length() && is_injective_map(f, dst_n) else {
    abort("org_transport: f must be an injection matching s length")
  }
  let out = Array::make(dst_n, 0.0)
  for i in 0..<s.length() {
    out[f[i]] = s[i]
  }
  out
}

///|
/// 複合嵌入 `(g ∘ f)(i) = g[f[i]]`（f : V → W, g : W → U）。
pub fn org_compose(f : Array[Int32], g : Array[Int32]) -> Array[Int32] {
  [
    for i in 0..<f.length() => {
      guard f[i] >= 0 && f[i] < g.length() else {
        abort("org_compose: index out of range")
      }
      g[f[i]]
    }
  ]
}

///|
/// T5-dynorg-1(a) 恆等映射為嵌入。
pub fn org_identity_embedding(n : Int32) -> Bool {
  guard n >= 1 else { abort("org_identity_embedding: n must be >= 1") }
  let adj = [ for t in 0..<(n * n) => t / n != t % n ]
  let id = [ for i in 0..<n => i ]
  is_org_embedding(adj, n, adj, n, id)
}

///|
/// T5-dynorg-1(b) 嵌入複合封閉殘差。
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
/// T5-dynorg-2 狀態輸送函子性殘差：‖transport(g∘f, s) − transport(g, transport(f, s))‖。
pub fn transport_functorial_residual(
  f : Array[Int32],
  nb : Int32,
  g : Array[Int32],
  nc : Int32,
  s : Array[Double],
) -> Double {
  let lhs = org_transport(org_compose(f, g), nc, s)
  let rhs = org_transport(g, nc, org_transport(f, nb, s))
  vec_max_diff(lhs, rhs)
}

///|
/// T5-dynorg-3 等距算子橋接殘差：
/// 驗證 `E_f†∘E_f = id`、`E_f·s = transport(f, s)`、`E_{g∘f} = E_g ∘ E_f`。
pub fn org_embedding_op_residual(
  f : Array[Int32],
  nb : Int32,
  g : Array[Int32],
  nc : Int32,
  s : Array[Double],
) -> Double {
  let ef = org_embedding_op(f, nb)
  let eg = org_embedding_op(g, nc)
  let egf = org_embedding_op(org_compose(f, g), nc)
  let e_iso = op_max_diff(op_compose(ef.adjoint(), ef), op_id(ef.inn))
  let e_act = vec_max_diff(ef.apply(s), org_transport(f, nb, s))
  let e_fun = op_max_diff(egf, op_compose(eg, ef))
  @markov.max_err(@markov.max_err(e_iso, e_act), e_fun)
}
