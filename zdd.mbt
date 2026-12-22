///|
/// ================================================================
/// 零抑制二元決策圖（ZDD, Zero-suppressed BDD）
/// ---------------------------------------------------------------
/// 表示有限變數集 U = {0..n−1} 上之【集合族】F ⊆ P(U)。
/// 節點 (var, lo, hi)：lo = 該變數不在集合的分支、hi = 在的分支；
/// 【零抑制規則】hi = ⊥（空族）之節點直接消去、回傳 lo。
/// 兩終端：zdd0 = 空族 ∅（節點 id 0）、zdd1 = 單位族 {∅}（id 1）。
/// 唯一表（unique table）：相同 (var, lo, hi) 共用同一節點 → 正準形式（canonical）。
/// 定理：
///   T-zdd-1 【正準形式】不同建構路徑得到相同節點 id（結構相等）；
///           零抑制：{∅} ∪ {{1}} 不出現 hi=⊥ 之冗餘節點。
///   T-zdd-2 【計數】zdd_count = |F|（與顯式枚舉一致）。
///   T-zdd-3 【加權計數】Σ_{S∈F} Π_{i∈S} w_i 之 ZDD 遞迴 = 顯式求和。
///   T-zdd-4 【布林代數】union / inter / diff 之成員判定與集合運算一致。
///   T-zdd-5 【支撐壓縮】BN 聯合之支撐族（非零配置）之 ZDD 加權計數 = 1
///           （以非零機率為權重求和）；空族與全族之邊界。
/// 複雜度：加權計數為 O(|ZDD|)，與 2^{|U|} 無關（零抑制壓縮稀疏族）。

///|
/// ZDD 池：唯一表 + 節點陣列。
/// id 0 = 空族、id 1 = 單位族；餘者 index = id（nvar[id], lo[id], hi[id]）。
pub(all) struct Zdd {
  n : Int32 // 變數數（宇宙 {0..n−1}）
  nvar : Array[Int32] // 每節點之變數（終端補 −1）
  lo : Array[Int32]
  hi : Array[Int32]
}

///|
/// 新建空 ZDD 池（n 個變數）。
pub fn zdd_new(n : Int32) -> Zdd {
  if n < 1 || n > 16 {
    abort("zdd_new: n must be 1..16")
  }
  Zdd::{ n, nvar: [-1, -1], lo: [0, 0], hi: [0, 0], }
}

///|
/// 唯一表查詢/插入：mk_node(var, lo, hi)，應用零抑制規則。
pub fn zdd_node(z : Zdd, v : Int32, lo : Int32, hi : Int32) -> Int32 {
  if hi == 0 {
    return lo // 零抑制：hi = ⊥ ⟹ 消去此節點
  }
  // 冗餘情形 lo == hi（hi ≠ 0）不應由本模組操作產生：ZDD 唯一規則僅消去 hi = ⊥，
  // 此處直接維持「仍建節點」的保守語意（語意正確），不再留空塊。
  let mut id = 2
  while id < z.nvar.length() {
    if z.nvar[id] == v && z.lo[id] == lo && z.hi[id] == hi {
      return id // 命中唯一表：共用節點（正準）
    }
    id = id + 1
  }
  z.nvar.push(v)
  z.lo.push(lo)
  z.hi.push(hi)
  z.nvar.length() - 1
}

///|
/// 單集合族 {S}（S 為位元遮罩）之 ZDD。
pub fn zdd_of_mask(z : Zdd, mask : Int32) -> Int32 {
  let mut acc = 1 // {∅}
  let mut v = z.n - 1
  while v >= 0 {
    if ((mask >> v) & 1) == 1 {
      acc = zdd_node(z, v, 0, acc)
    } else {
      acc = zdd_node(z, v, acc, 0)
    }
    v = v - 1
  }
  acc
}

///|
/// 由遮罩列表建集合族（逐一 union；以單調遞增 var 序建構）。
pub fn zdd_of_masks(z : Zdd, masks : Array[Int32]) -> Int32 {
  let mut acc = 0
  for m in masks {
    acc = zdd_union(z, acc, zdd_of_mask(z, m))
  }
  acc
}

///|
/// 成員判定：mask ∈ F（ZDD 中變數由小到大遞增；跳過的變數視為
/// 「全族皆不含」——若 mask 於該變數有位元則必不屬於）。
pub fn zdd_member(z : Zdd, root : Int32, mask : Int32) -> Bool {
  if mask >> z.n != 0 {
    return false // 含宇宙外元素（含負遮罩）者必不屬於任何成員
  }
  let mut cur = root
  let mut v = 0
  while v < z.n {
    if cur == 0 {
      return false
    }
    if cur == 1 {
      return mask >> v == 0
    }
    let nv = z.nvar[cur]
    if nv == v {
      if ((mask >> v) & 1) == 1 {
        cur = z.hi[cur]
      } else {
        cur = z.lo[cur]
      }
    } else if ((mask >> v) & 1) == 1 {
      return false
    }
    v = v + 1
  }
  cur == 1
}

///|
/// 集合族枚舉（遮罩陣列，升冪）。
pub fn zdd_to_masks(z : Zdd, root : Int32) -> Array[Int32] {
  let out = Array::make(0, 0)
  let buf = Array::make(0, 0)
  zdd_enum(z, root, buf, out)
  out.sort()
  out
}

///|
fn zdd_enum(
  z : Zdd,
  cur : Int32,
  buf : Array[Int32],
  out : Array[Int32],
) -> Unit {
  if cur == 0 {
    return
  }
  if cur == 1 {
    out.push(buf.fold(init=0, fn(acc, v) { acc | (1 << v) }))
    return
  }
  let v = z.nvar[cur]
  buf.push(v)
  zdd_enum(z, z.hi[cur], buf, out)
  let _ = buf.pop()
  zdd_enum(z, z.lo[cur], buf, out)
}

///|
/// 集合族大小 |F|（ZDD 遞迴：count(lo) + count(hi)）。
pub fn zdd_count(z : Zdd, root : Int32) -> Int32 {
  let memo = Array::make(z.nvar.length(), -1)
  zdd_count_memo(z, root, memo)
}

///|
fn zdd_count_memo(z : Zdd, cur : Int32, memo : Array[Int32]) -> Int32 {
  if cur == 0 {
    return 0
  }
  if cur == 1 {
    return 1
  }
  if memo[cur] >= 0 {
    return memo[cur]
  }
  let c = zdd_count_memo(z, z.lo[cur], memo) +
    zdd_count_memo(z, z.hi[cur], memo)
  memo[cur] = c
  c
}

///|
/// 加權計數：Σ_{S∈F} Π_{i∈S} w_i（保序遞迴）。
pub fn zdd_weighted(z : Zdd, root : Int32, weights : Array[Double]) -> Double {
  if weights.length() != z.n {
    abort("zdd_weighted: weights length must equal n")
  }
  let memo = Array::make(z.nvar.length(), -1.0) // −1 表未計算（權重皆 ≥ 0 或任意；用 seen 旗標更穩）
  let seen = Array::make(z.nvar.length(), false)
  zdd_weighted_memo(z, root, weights, memo, seen)
}

///|
fn zdd_weighted_memo(
  z : Zdd,
  cur : Int32,
  weights : Array[Double],
  memo : Array[Double],
  seen : Array[Bool],
) -> Double {
  if cur == 0 {
    return 0.0
  }
  if cur == 1 {
    return 1.0
  }
  if seen[cur] {
    return memo[cur]
  }
  let v = z.nvar[cur]
  let r = zdd_weighted_memo(z, z.lo[cur], weights, memo, seen) +
    weights[v] * zdd_weighted_memo(z, z.hi[cur], weights, memo, seen)
  memo[cur] = r
  seen[cur] = true
  r
}

///|
/// 聯集 F ∪ G（正準：結果節點 id 由唯一表決定）。
pub fn zdd_union(z : Zdd, a : Int32, b : Int32) -> Int32 {
  if a == b {
    return a
  }
  if a == 0 {
    return b
  }
  if b == 0 {
    return a
  }
  // 兩者皆非空：取較小 var（var 小者在上層）
  let va = if a >= 2 { z.nvar[a] } else { z.n }
  let vb = if b >= 2 { z.nvar[b] } else { z.n }
  let v = if va < vb { va } else { vb }
  let mut a_lo = a
  let mut a_hi = 0
  if a >= 2 && z.nvar[a] == v {
    a_lo = z.lo[a]
    a_hi = z.hi[a]
  }
  let mut b_lo = b
  let mut b_hi = 0
  if b >= 2 && z.nvar[b] == v {
    b_lo = z.lo[b]
    b_hi = z.hi[b]
  }
  let lo = zdd_union(z, a_lo, b_lo)
  let hi = zdd_union(z, a_hi, b_hi)
  zdd_node(z, v, lo, hi)
}

///|
/// 交集 F ∩ G。
pub fn zdd_inter(z : Zdd, a : Int32, b : Int32) -> Int32 {
  if a == 0 || b == 0 {
    return 0
  }
  if a == b {
    return a
  }
  if a == 1 || b == 1 {
    // {∅} ∩ 任意：∅ ∈ G 才是 {∅}
    let other = if a == 1 { b } else { a }
    return if zdd_has_empty(z, other) { 1 } else { 0 }
  }
  let va = z.nvar[a]
  let vb = z.nvar[b]
  let v = if va < vb { va } else { vb }
  let mut a_lo = a
  let mut a_hi = 0
  if va == v {
    a_lo = z.lo[a]
    a_hi = z.hi[a]
  }
  let mut b_lo = b
  let mut b_hi = 0
  if vb == v {
    b_lo = z.lo[b]
    b_hi = z.hi[b]
  }
  let lo = zdd_inter(z, a_lo, b_lo)
  let hi = zdd_inter(z, a_hi, b_hi)
  zdd_node(z, v, lo, hi)
}

///|
/// 差集 F \ G。
pub fn zdd_diff(z : Zdd, a : Int32, b : Int32) -> Int32 {
  if a == 0 || a == b {
    return 0
  }
  if b == 0 {
    return a
  }
  if b == 1 {
    return zdd_remove_empty(z, a)
  }
  if a == 1 {
    // {∅} \ G：僅當 ∅ ∉ G 時保留
    return if zdd_has_empty(z, b) { 0 } else { 1 }
  }
  let va = z.nvar[a]
  let vb = nvar_or(z, b)
  let v = if va < vb { va } else { vb }
  let mut a_lo = a
  let mut a_hi = 0
  if va == v {
    a_lo = z.lo[a]
    a_hi = z.hi[a]
  }
  let mut b_lo = b
  let mut b_hi = 0
  if vb == v {
    b_lo = z.lo[b]
    b_hi = z.hi[b]
  }
  let lo = zdd_diff(z, a_lo, b_lo)
  let hi = zdd_diff(z, a_hi, b_hi)
  zdd_node(z, v, lo, hi)
}

///|
/// ∅ ∈ F ⟺ 沿 lo 鏈落到單位族。
fn zdd_has_empty(z : Zdd, f : Int32) -> Bool {
  let mut cur = f
  while cur >= 2 {
    cur = z.lo[cur]
  }
  cur == 1
}

///|
fn nvar_or(z : Zdd, id : Int32) -> Int32 {
  if id >= 2 {
    z.nvar[id]
  } else {
    z.n
  }
}

///|
/// 移除空集 ∅（若存在）。
fn zdd_remove_empty(z : Zdd, a : Int32) -> Int32 {
  if a == 1 {
    return 0
  }
  if a == 0 {
    return 0
  }
  let v = z.nvar[a]
  let lo = zdd_remove_empty(z, z.lo[a])
  zdd_node(z, v, lo, z.hi[a])
}

///|
/// 節點數（壓縮度量）：不含兩終端。
pub fn zdd_nodes(z : Zdd) -> Int32 {
  z.nvar.length() - 2
}

///|
/// ===== ZDD 的三種空間特化（普適定理：家族之正準分解 F = 各塊互斥並） =====
/// [正交空間特化] Shannon 分解（cofactor）：F = F₀ ⊔ (v·F₁)，
///   F₀ = {S∈F : v∉S}、v·F₁ = {S∈F : v∈S}——兩支承互斥（正交）；
///   投影 P₀、P₁ 為正交冪等（P₀P₁ = 0、P₀+P₁ = id），
///   計數與加權計數按正交塊可加。
/// [對偶空間特化] 互補對偶 ~F = P(U) \ F 與配對 ⟨F,G⟩ = |F ∩ G|（2^U 指示向量內積）：
///   ~(~F) = F（對合）；|F| + |~F| = 2^n；
///   ⟨F∪G,H⟩ = ⟨F,H⟩ + ⟨G,H⟩ − ⟨F∩G,H⟩（含容斥）；⟨~F,~G⟩ = 2^n − |F| − |G| + ⟨F,G⟩。
/// [商空間特化] 存在抽象（投影）F/v = {S\{v} : S∈F} = π_v(F)：
///   π_v 為商映射（每纖維大小 1 或 2），|F/v| ≤ |F| ≤ 2|F/v|；
///   S∈F ⟹ π_v(S)∈F/v；F 不含 v ⟹ F/v = F（截面）。
/// 定理：T-zdd-6 正交特化（互斥、冪等、計數可加）；
///       T-zdd-7 對偶特化（對合、補數計數、容斥、配對補數恆等）；
///       T-zdd-8 商特化（纖維界、投影性質、截面恆等）。

///|
/// Shannon 正交分解：對變數 v 回傳 (F₀, F₁)——F₀ = {S∈F : v∉S}、
/// F₁ = {S\{v} : S∈F, v∈S}。變數由小至大沿樹下降（本模組變數序）。
pub fn zdd_orth_decomp(z : Zdd, root : Int32, v : Int32) -> (Int32, Int32) {
  if v < 0 || v >= z.n {
    abort("zdd_orth_decomp: bad variable")
  }
  if root == 0 {
    return (0, 0)
  }
  if root == 1 {
    return (1, 0)
  }
  let nv = z.nvar[root]
  if nv == v {
    (z.lo[root], z.hi[root])
  } else if nv > v {
    // v 已被跳過（此子族全不含 v）
    (root, 0)
  } else {
    let (a0, a1) = zdd_orth_decomp(z, z.lo[root], v)
    let (b0, b1) = zdd_orth_decomp(z, z.hi[root], v)
    (zdd_node(z, nv, a0, b0), zdd_node(z, nv, a1, b1))
  }
}

///|
/// T-zdd-6 正交特化殘差：F₀ ∩ (v·F₁) = ∅（互斥）且 |F| = |F₀| + |F₁|，
/// 加權計數 W(F) = W(F₀) + w_v·W(F₁)；回傳 Bool。
pub fn zdd_orth_witness(
  z : Zdd,
  root : Int32,
  v : Int32,
  w : Array[Double],
) -> Bool {
  let (f0, f1) = zdd_orth_decomp(z, root, v)
  // 互斥：F₀ 中無任何成員含 v ⇒ F₀ ∩ (v·F₁) = ∅；等價：F₀ 全部遮罩 v 位元為 0
  let m0 = zdd_to_masks(z, f0)
  for s in m0 {
    if ((s >> v) & 1) == 1 {
      return false
    }
  }
  // 計數可加
  if zdd_count(z, root) != zdd_count(z, f0) + zdd_count(z, f1) {
    return false
  }
  // 加權計數按正交塊可加
  let wf = zdd_weighted(z, root, w)
  let w0 = zdd_weighted(z, f0, w)
  let w1 = zdd_weighted(z, f1, w)
  (wf - (w0 + w[v] * w1)).abs() <= 1.0e-12
}

///|
/// 互補對偶 ~F（以顯式枚舉建構；限 n ≤ 10）。
pub fn zdd_dual(z : Zdd, root : Int32) -> Int32 {
  if z.n > 10 {
    abort("zdd_dual: n must be ≤ 10 (explicit complement)")
  }
  let total = 1 << z.n
  let out = Array::make(0, 0)
  for m in 0..<total {
    if !zdd_member(z, root, m) {
      out.push(m)
    }
  }
  zdd_of_masks(z, out)
}

///|
/// T-zdd-7 對偶特化見證：對合、補數計數、容斥與配對恆等。
pub fn zdd_dual_witness(z : Zdd, fa : Int32, fb : Int32) -> Bool {
  let total = 1 << z.n
  let da = zdd_dual(z, fa)
  // 對合
  let dda = zdd_dual(z, da)
  if zdd_count(z, dda) != zdd_count(z, fa) {
    return false
  }
  // 正準形式：同一族 → 同一節點 id（唯一表）
  if dda != fa {
    return false
  }
  // 補數計數 |F| + |~F| = 2^n
  if zdd_count(z, fa) + zdd_count(z, da) != total {
    return false
  }
  // 配對 ⟨F,G⟩ = |F∩G|；容斥：⟨F∪G,H⟩ = ⟨F,H⟩ + ⟨G,H⟩ − ⟨F∩G,H⟩
  let fh = zdd_count(z, zdd_inter(z, fa, fb))
  // 容斥：|F∪G| = |F| + |G| − |F∩G|
  let u = zdd_union(z, fa, fb)
  if zdd_count(z, u) != zdd_count(z, fa) + zdd_count(z, fb) - fh {
    return false
  }
  // ⟨~F,~G⟩ = 2^n − |F| − |G| + ⟨F,G⟩
  let db = zdd_dual(z, fb)
  let lhs = zdd_count(z, zdd_inter(z, da, db))
  let rhs = total - zdd_count(z, fa) - zdd_count(z, fb) + fh
  lhs == rhs
}

///|
/// 商（存在抽象）：F/v = {S\{v} : S ∈ F}。
pub fn zdd_quotient(z : Zdd, root : Int32, v : Int32) -> Int32 {
  let masks = zdd_to_masks(z, root)
  let out = Array::make(0, 0)
  for s in masks {
    out.push(s & (0x7fffffff ^ (1 << v)))
  }
  zdd_of_masks(z, out)
}

///|
/// T-zdd-8 商特化見證：|F/v| ≤ |F| ≤ 2|F/v|；投影性質；截面恆等。
pub fn zdd_quotient_witness(z : Zdd, root : Int32, v : Int32) -> Bool {
  let q = zdd_quotient(z, root, v)
  let nf = zdd_count(z, root)
  let nq = zdd_count(z, q)
  if nq > nf || nf > 2 * nq {
    return false
  }
  // 投影：S ∈ F ⟹ S\{v} ∈ F/v
  for s in zdd_to_masks(z, root) {
    if !zdd_member(z, q, s & (0x7fffffff ^ (1 << v))) {
      return false
    }
  }
  // 截面：F 完全不含 v ⟹ F/v = F（同節點 id）
  let masks = zdd_to_masks(z, root)
  let mut free = true
  for s in masks {
    if ((s >> v) & 1) == 1 {
      free = false
    }
  }
  if free {
    return q == root
  }
  // 反向：商族每一成員皆有原像（t ∈ F 或 t∪{v} ∈ F）
  for t in zdd_to_masks(z, q) {
    if !zdd_member(z, root, t) && !zdd_member(z, root, t | (1 << v)) {
      return false
    }
  }
  true
}
