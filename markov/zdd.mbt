///|
/// ================================================================
/// 零抑制二元決策圖（ZDD, Zero-suppressed BDD）
/// ---------------------------------------------------------------
/// 表示有限變數集 U = {0..n−1} 上之【集合族】F ⊆ P(U)。
/// 節點 (var, lo, hi)：lo = 該變數不在集合的分支、hi = 在的分支；
/// 【零抑制規則】hi = ⊥（空族）之節點直接消去、回傳 lo。
/// 兩終端：zdd0 = 空族 ∅（節點 id 0）、zdd1 = 單位族 {∅}（id 1）。
/// 唯一表（unique table）：相同 (var, lo, hi) 共用同一節點 → 正準形式（canonical）。
/// 子節點必先於父節點建立，故 id 序即拓撲序，計數類演算法不需遞迴。
/// 定理：
///   T-zdd-1 【正準形式】不同建構路徑得到相同節點 id（結構相等）；
///           零抑制：{∅} ∪ {{1}} 不出現 hi=⊥ 之冗餘節點。
///   T-zdd-2 【計數】zdd_count = |F|（與顯式枚舉一致）。
///   T-zdd-3 【加權計數】Σ_{S∈F} Π_{i∈S} w_i·Π_{i∉S} w̄_i 之 ZDD 掃描 = 顯式求和。
///   T-zdd-4 【布林代數】union / inter / diff 之成員判定與集合運算一致；
///           記憶化後節點數與時間皆 ≤ |F|·|G|。
///   T-zdd-5 【BN 即加權計數】每節點 v、每父列 r 引入獨立參數原子 θ_{v,r}，權重
///           (p, 1−p)、p = P(X_v=1|r)；狀態原子權重 (1, 1)。約束「父列為 r 時
///           x_v = θ_{v,r}」由 θ 唯一決定 x，故 W(F) = 1，x_v 的邊際即 P(X_v=1)；
///           再加規則則 W(F) = P(規則)，邊際即後驗（`wmc_posterior`）。
///   T-zdd-9 【一次掃描得全部後驗】W(F) 對每個 w_v 為一次式，故
///           Σ_{S∈F, v∈S} 權重 = w_v·∂W/∂w_v；由下而上得 W，由上而下得所有
///           偏導，總成本 O(n·|ZDD|)，不必對每個 v 各條件化一次。
///   T-zdd-10【碰集對偶】b(F) = 與 F 每個成員都相交的極小集合族。以 v 分解：不含 v 者
///           須碰到 F₀ ∪ F₁ 的每個成員，含 v 者只須再碰到 F₀，故
///               b(F) = b(F₀∪F₁) ⊔ v·(b(F₀) ∖ b(F₀∪F₁))。
///           （T ∈ b(F₀) 若包含某 R ∈ b(F₀∪F₁)，則 R 碰到 F₀ 而 T 極小，故 T = R；
///           所以直接相減即除盡非極小者。）b(b(F)) = F 的極小成員：衝突核族與
///           修復族互為對偶。最省成員由 `zdd_cheapest` 一次掃描得到，不列舉成員。
/// 複雜度與 2^{|U|} 無關；共享子圖只走訪一次。

///|
/// ZDD 池：唯一表 + 節點陣列。
/// id 0 = 空族、id 1 = 單位族；餘者 index = id（nvar[id], lo[id], hi[id]）。
pub struct Zdd {
  n : Int32 // 變數數（宇宙 {0..n−1}）
  nvar : Array[Int32] // 每節點之變數（終端記 n：位於所有變數之下）
  lo : Array[Int32]
  hi : Array[Int32]
  priv unique : Map[(Int32, Int32, Int32), Int32]
}

///|
/// 新建空 ZDD 池（n 個變數）。以遮罩表示集合的函數另要求 n ≤ 31。
pub fn Zdd::Zdd(n : Int32) -> Zdd {
  if n < 1 || n > 4096 {
    abort("Zdd: n must be 1..4096")
  }
  Zdd::{ n, nvar: [n, n], lo: [0, 0], hi: [0, 0], unique: Map([]), }
}

///|
/// 唯一表查詢/插入：mk_node(var, lo, hi)，應用零抑制規則。
pub fn zdd_node(z : Zdd, v : Int32, lo : Int32, hi : Int32) -> Int32 {
  if hi == 0 {
    return lo // 零抑制：hi = ⊥ ⟹ 消去此節點
  }
  let key = (v, lo, hi)
  match z.unique.get(key) {
    Some(id) => id
    None => {
      let id = z.nvar.length()
      z.nvar.push(v)
      z.lo.push(lo)
      z.hi.push(hi)
      z.unique[key] = id
      id
    }
  }
}

///|
/// 方體 {S ⊆ U : yes ⊆ S, no ∩ S = ∅}，至多 n 個節點。空的 yes、no 即冪集。
pub fn zdd_cube(
  z : Zdd,
  yes~ : Array[Int32] = [],
  no~ : Array[Int32] = [],
) -> Int32 {
  guard (yes + no).all(v => v >= 0 && v < z.n) else {
    abort("zdd_cube: variable outside the universe")
  }
  if yes.any(v => no.contains(v)) {
    return 0
  }
  let mut acc = 1
  for v in z.n>..0 {
    acc = if yes.contains(v) {
      zdd_node(z, v, 0, acc)
    } else if no.contains(v) {
      acc
    } else {
      zdd_node(z, v, acc, acc)
    }
  }
  acc
}

///|
/// 單集合族 {S}，S 以變數編號列出（次序不拘、不可重複）。
pub fn zdd_set(z : Zdd, members : Array[Int32]) -> Int32 {
  let down = members.copy()
  down.sort_by((a, b) => b.compare(a))
  let mut acc = 1
  let mut above = z.n
  for v in down {
    guard v >= 0 && v < above else {
      abort("zdd_set: members must be distinct variables of the universe")
    }
    above = v
    acc = zdd_node(z, v, 0, acc)
  }
  acc
}

///|
/// 單集合族 {S}（S 為位元遮罩）之 ZDD。
pub fn zdd_of_mask(z : Zdd, mask : Int32) -> Int32 {
  guard z.n <= 31 && mask >> z.n == 0 else {
    abort("zdd_of_mask: mask outside the universe")
  }
  zdd_set(z, mask_bits(mask))
}

///|
/// 由遮罩列表建集合族（逐一 union；以單調遞增 var 序建構）。
pub fn zdd_of_masks(z : Zdd, masks : Array[Int32]) -> Int32 {
  masks.fold(init=0, (acc, m) => zdd_union(z, acc, zdd_of_mask(z, m)))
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
    if z.nvar[cur] == v {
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
/// 從 root 可達的非終端節點，依 id 升冪（子先於父）。
fn zdd_reach(z : Zdd, root : Int32) -> Array[Int32] {
  let live = Array::make(root + 1, false)
  live[root] = true
  let out = []
  for id in root>=..2 {
    if live[id] {
      live[z.lo[id]] = true
      live[z.hi[id]] = true
      out.push(id)
    }
  }
  out.rev_in_place()
  out
}

///|
/// 集合族大小 |F|（n ≤ 62，故不溢位；更大的宇宙用 `zdd_weighted`）。
pub fn zdd_count(z : Zdd, root : Int32) -> Int64 {
  guard z.n <= 62 else { abort("zdd_count: universe too large for Int64") }
  let size = Array::make(root + 2, 0L)
  size[1] = 1L
  for id in zdd_reach(z, root) {
    size[id] = size[z.lo[id]] + size[z.hi[id]]
  }
  size[root]
}

///|
/// 跳過的變數 from..<to 都不在集合內，貢獻 Π w̄。
fn zdd_skip(out : Array[Double], from : Int32, to : Int32) -> Double {
  let mut p = 1.0
  for v in from..<to {
    p = p * out[v]
  }
  p
}

///|
/// 由下而上的部分和：up[id] = 只看變數 var(id)..n−1 時該子族的加權計數。
fn zdd_up(
  z : Zdd,
  root : Int32,
  w : Array[Double],
  out : Array[Double],
) -> Array[Double] {
  guard w.length() == z.n && out.length() == z.n else {
    abort("zdd_weighted: weights length must equal n")
  }
  let up = Array::make(root + 2, 0.0)
  up[1] = 1.0
  for id in zdd_reach(z, root) {
    let v = z.nvar[id]
    let part = c => zdd_skip(out, v + 1, z.nvar[c]) * up[c]
    up[id] = out[v] * part(z.lo[id]) + w[v] * part(z.hi[id])
  }
  up
}

///|
/// 加權計數 Σ_{S∈F} Π_{i∈S} w_i·Π_{i∉S} w̄_i；`out` 即 w̄，預設全為 1。
/// 取 w = p、w̄ = 1−p 即獨立伯努利下 S ∈ F 的機率。
pub fn zdd_weighted(
  z : Zdd,
  root : Int32,
  weights : Array[Double],
  out~ : Array[Double] = Array::make(z.n, 1.0),
) -> Double {
  zdd_skip(out, 0, z.nvar[root]) * zdd_up(z, root, weights, out)[root]
}

///|
/// T-zdd-9 回傳 (W(F), 每個 v 的 Σ_{S∈F, v∈S} 權重)；後者除以前者即後驗。
pub fn zdd_marginals(
  z : Zdd,
  root : Int32,
  weights : Array[Double],
  out~ : Array[Double] = Array::make(z.n, 1.0),
) -> (Double, Array[Double]) {
  let up = zdd_up(z, root, weights, out)
  let down = Array::make(root + 2, 0.0)
  down[root] = zdd_skip(out, 0, z.nvar[root])
  let total = down[root] * up[root]
  let mass = Array::make(z.n, 0.0)
  for id in zdd_reach(z, root).rev() {
    let v = z.nvar[id]
    let (lo, hi) = (z.lo[id], z.hi[id])
    let stay = down[id] * out[v] * zdd_skip(out, v + 1, z.nvar[lo])
    let take = down[id] * weights[v] * zdd_skip(out, v + 1, z.nvar[hi])
    down[lo] += stay
    down[hi] += take
    mass[v] += take * up[hi]
  }
  (total, mass)
}

///|
/// 子圖在變數 v 處的兩個餘因子：v 被跳過時表示全族不含 v。
fn zdd_split(z : Zdd, a : Int32, v : Int32) -> (Int32, Int32) {
  if z.nvar[a] == v {
    (z.lo[a], z.hi[a])
  } else {
    (a, 0)
  }
}

///|
/// 逐集合的布林運算。`keep(a∋S, b∋S)` 決定 S 是否留下，須有 keep(假,假)=假。
/// 記憶化：每對 (a, b) 只算一次。
fn zdd_apply(
  z : Zdd,
  a : Int32,
  b : Int32,
  keep : (Bool, Bool) -> Bool,
) -> Int32 {
  let (only_a, only_b, both) = (
    keep(true, false),
    keep(false, true),
    keep(true, true),
  )
  let memo : Map[(Int32, Int32), Int32] = Map([])
  letrec go = (a : Int32, b : Int32) => {
    if a == 0 {
      return if only_b { b } else { 0 }
    }
    if b == 0 {
      return if only_a { a } else { 0 }
    }
    if a == b {
      return if both { a } else { 0 }
    }
    if memo.get((a, b)) is Some(r) {
      return r
    }
    let v = if z.nvar[a] < z.nvar[b] { z.nvar[a] } else { z.nvar[b] }
    let (a0, a1) = zdd_split(z, a, v)
    let (b0, b1) = zdd_split(z, b, v)
    let lo = go(a0, b0)
    let r = zdd_node(z, v, lo, go(a1, b1))
    memo[(a, b)] = r
    r
  }
  go(a, b)
}

///|
/// 聯集 F ∪ G。
pub fn zdd_union(z : Zdd, a : Int32, b : Int32) -> Int32 {
  zdd_apply(z, a, b, (x, y) => x || y)
}

///|
/// 交集 F ∩ G。
pub fn zdd_inter(z : Zdd, a : Int32, b : Int32) -> Int32 {
  zdd_apply(z, a, b, (x, y) => x && y)
}

///|
/// 差集 F \ G。
pub fn zdd_diff(z : Zdd, a : Int32, b : Int32) -> Int32 {
  zdd_apply(z, a, b, (x, y) => x && !y)
}

///|
/// T-zdd-10 極小碰集族 b(F)：與 F 的每個成員都相交、且去掉任一元素即不然的集合。
/// b(∅) = {∅}；∅ ∈ F 時沒有碰集，b(F) = ∅。
pub fn zdd_blocker(z : Zdd, root : Int32) -> Int32 {
  let memo : Map[Int32, Int32] = Map([(0, 1), (1, 0)])
  letrec go = (id : Int32) => {
    if memo.get(id) is Some(r) {
      return r
    }
    let without = go(zdd_union(z, z.lo[id], z.hi[id]))
    let with_v = zdd_diff(z, go(z.lo[id]), without)
    let r = zdd_node(z, z.nvar[id], without, with_v)
    memo[id] = r
    r
  }
  go(root)
}

///|
/// 成本 Σ_{i∈S} cost[i] 最小的成員（升冪列出）；空族回 `None`。
pub fn zdd_cheapest(
  z : Zdd,
  root : Int32,
  cost : Array[Double],
) -> Array[Int32]? {
  guard cost.length() == z.n && cost.all(c => c >= 0.0) else {
    abort("zdd_cheapest: need one non-negative cost per variable")
  }
  guard root != 0 else { return None }
  let best = Array::make(root + 2, 1.0 / 0.0)
  best[1] = 0.0
  let take = id => cost[z.nvar[id]] + best[z.hi[id]]
  for id in zdd_reach(z, root) {
    best[id] = if take(id) < best[z.lo[id]] { take(id) } else { best[z.lo[id]] }
  }
  let out = []
  let mut id = root
  while id > 1 {
    if take(id) < best[z.lo[id]] {
      out.push(z.nvar[id])
      id = z.hi[id]
    } else {
      id = z.lo[id]
    }
  }
  Some(out)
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
/// F₁ = {S\{v} : S∈F, v∈S}。每個共享子圖只分解一次。
pub fn zdd_orth_decomp(z : Zdd, root : Int32, v : Int32) -> (Int32, Int32) {
  if v < 0 || v >= z.n {
    abort("zdd_orth_decomp: bad variable")
  }
  let memo : Map[Int32, (Int32, Int32)] = Map([])
  letrec go = (id : Int32) => {
    let top = z.nvar[id]
    if top >= v {
      return zdd_split(z, id, v)
    }
    if memo.get(id) is Some(r) {
      return r
    }
    let (a0, a1) = go(z.lo[id])
    let (b0, b1) = go(z.hi[id])
    let r = (zdd_node(z, top, a0, b0), zdd_node(z, top, a1, b1))
    memo[id] = r
    r
  }
  go(root)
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
/// 互補對偶 ~F = P(U) \ F。
pub fn zdd_dual(z : Zdd, root : Int32) -> Int32 {
  zdd_diff(z, zdd_cube(z), root)
}

///|
/// T-zdd-7 對偶特化見證：對合、補數計數、容斥與配對恆等。
pub fn zdd_dual_witness(z : Zdd, fa : Int32, fb : Int32) -> Bool {
  let total = 1L << z.n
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
/// 商（存在抽象）：F/v = {S\{v} : S ∈ F} = F₀ ∪ F₁。
pub fn zdd_quotient(z : Zdd, root : Int32, v : Int32) -> Int32 {
  let (f0, f1) = zdd_orth_decomp(z, root, v)
  zdd_union(z, f0, f1)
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
