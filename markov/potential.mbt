///|
/// ================================================================
/// 因式化推論：勢表代數、變數消去、有保證的上下界
/// ---------------------------------------------------------------
/// 分佈以局部勢表之積 p(x) ∝ Π_f φ_f(x_f) 表示，從不展開 2^n 的聯合表。
/// 變數以編號陣列表示（不是位元遮罩），故節點數沒有 32 的上限。
///
/// 定理：
///   T-ve-1【消去 = 邊緣化】任何消去序都得到 Σ_{x∖keep} Π_f φ_f；成本為
///           Σ_v 2^{|團_v|}，只取決於誘導寬度，與 n 無關。
///   T-ve-2【微桶夾擠】桶的合併範圍超過 `width` 時拆成 B₁,…,B_k。φ ≥ 0 故
///             (Σ_v ΠB₁)·Π_{i>1} min_v ΠB_i ≤ Σ_v Π B ≤ (Σ_v ΠB₁)·Π_{i>1} max_v ΠB_i
///           逐格成立。每格帶 [lo, hi]，乘與加都保序，故最終結果必夾住真值。
///           沒有拆桶時 lo、hi 是同一個陣列，即精確解。
///   T-ve-3【條件機率】P(q=1|e) = Z₁/(Z₀+Z₁) 對 Z₁ 增、對 Z₀ 減，故
///           [l₁/(l₁+h₀), h₁/(h₁+l₀)] 夾住真值。
///   T-ve-4【連結樹】集合族有連結樹 ⟺ 以交集大小為權的最大生成樹滿足
///           running intersection（Bernstein–Goodman）；Prim 於 O(m²) 判定。
/// （界對實數運算成立；浮點捨入量級為 1e-15·運算次數，未外向捨入。）

///|
/// 夾住真值的區間；`lo == hi` 即精確值。
#derive(Eq, Debug)
pub struct Interval {
  lo : Double
  hi : Double
}

///|
pub fn Interval::Interval(lo : Double, hi : Double) -> Interval {
  guard lo <= hi else { abort("Interval: need lo <= hi") }
  { lo, hi, }
}

///|
pub fn Interval::gap(self : Interval) -> Double {
  self.hi - self.lo
}

///|
/// 真值 x 是否落在區間內（容差吸收捨入）。
pub fn Interval::covers(
  self : Interval,
  x : Double,
  tol~ : Double = 1.0e-12,
) -> Bool {
  x >= self.lo - tol && x <= self.hi + tol
}

///|
/// 變數取值 → 表格索引：第 i 個變數的取值放在第 i 位元。
pub fn cell_of(vars : Array[Int32], value : (Int32) -> Int32) -> Int32 {
  vars.foldi(init=0, (i, t, v) => t | (value(v) << i))
}

///|
/// 單張表的變數上限（2^28 格 = 2 GiB）；`1 << n` 在此範圍內不溢位。
let max_scope : Int32 = 28

///|
/// n 個二元變數的聯合表格數 2ⁿ。配置之前先經此處：過寬即拒絕，不會先耗盡記憶體，
/// 也不會因 `1 << n` 繞回而得到錯誤的小表。
fn cells(n : Int32) -> Int32 {
  guard n >= 0 && n <= max_scope else {
    abort("joint scope too large to tabulate")
  }
  1 << n
}

///|
/// 二元變數上的非負勢表。第 t 格的第 i 位元是 vars[i] 的取值；vars 嚴格升冪。
/// 每格的真值在 [lo, hi] 內；精確時 hi 與 lo 是同一個陣列。
pub struct Potential {
  vars : Array[Int32]
  lo : Array[Double]
  hi : Array[Double]
}

///|
pub fn Potential::Potential(
  vars : Array[Int32],
  tab : Array[Double],
) -> Potential {
  guard tab.length() == cells(vars.length()) else {
    abort("Potential: table must have 2^|vars| cells")
  }
  for i in 1..<vars.length() {
    guard vars[i - 1] < vars[i] else {
      abort("Potential: vars must be strictly increasing")
    }
  }
  guard tab.all(x => x >= 0.0) else {
    abort("Potential: cells must be non-negative")
  }
  { vars, lo: tab, hi: tab, }
}

///|
/// 由遮罩（位元 v ↔ 變數 v）與緊密打包的表建構。
pub fn Potential::of_mask(mask : Int32, tab : Array[Double]) -> Potential {
  Potential(mask_bits(mask), tab)
}

///|
/// 逐格列表：`f` 收到取值查詢 (變數 → 0/1)。scope 可亂序、可重複。
pub fn Potential::tabulate(
  scope : Array[Int32],
  f : ((Int32) -> Int32) -> Double,
) -> Potential {
  let vars = scope.copy()
  vars.sort()
  vars.dedup()
  let pos = v => {
    match vars.search(v) {
      Some(i) => i
      None => abort("Potential::tabulate: variable outside scope")
    }
  }
  Potential(
    vars,
    Array::makei(cells(vars.length()), t => f(v => (t >> pos(v)) & 1)),
  )
}

///|
pub fn Potential::is_exact(self : Potential) -> Bool {
  physical_equal(self.lo, self.hi)
}

///|
/// 精確表；只有上下界時中止。供只對精確值成立的定理使用。
pub fn Potential::exact(self : Potential) -> Array[Double] {
  guard self.is_exact() else {
    abort("Potential: only bounds are known (induced width too large)")
  }
  self.lo
}

///|
/// 對 lo、hi 施同一運算；精確時只算一次並保持共用。
fn Potential::lift(
  self : Potential,
  vars : Array[Int32],
  low : (Array[Double]) -> Array[Double],
  high : (Array[Double]) -> Array[Double],
) -> Potential {
  let lo = low(self.lo)
  { vars, lo, hi: if self.is_exact() { lo } else { high(self.hi) }, }
}

///|
/// 大表格索引 → 小表格索引（small ⊆ big）。
fn sub_index(big : Array[Int32], small : Array[Int32]) -> Array[Int32] {
  let stride = big.map(v => {
    match small.search(v) {
      Some(i) => 1 << i
      None => 0
    }
  })
  let out = Array::make(cells(big.length()), 0)
  for t in 1..<out.length() {
    out[t] = out[t & (t - 1)] + stride[t.ctz()]
  }
  out
}

///|
fn union_vars(a : Array[Int32], b : Array[Int32]) -> Array[Int32] {
  let out = a.copy()
  for v in b {
    if !a.contains(v) {
      out.push(v)
    }
  }
  out.sort()
  out
}

///|
/// 逐格合併；範圍為聯集。op 須對兩個引數都遞增，界才保持有效。
fn Potential::zip(
  self : Potential,
  other : Potential,
  op : (Double, Double) -> Double,
) -> Potential {
  let vars = union_vars(self.vars, other.vars)
  let (ia, ib) = (sub_index(vars, self.vars), sub_index(vars, other.vars))
  let pass = (a : Array[Double], b : Array[Double]) => {
    Array::makei(ia.length(), t => op(a[ia[t]], b[ib[t]]))
  }
  let lo = pass(self.lo, other.lo)
  let exact = self.is_exact() && other.is_exact()
  { vars, lo, hi: if exact { lo } else { pass(self.hi, other.hi) }, }
}

///|
/// 逐點積。
pub fn Potential::join(self : Potential, other : Potential) -> Potential {
  self.zip(other, (a, b) => a * b)
}

///|
/// 沿變數 v 把兩個切片合成一個。
fn Potential::fold(
  self : Potential,
  v : Int32,
  low : (Double, Double) -> Double,
  high : (Double, Double) -> Double,
) -> Potential {
  guard self.vars.search(v) is Some(p) else {
    abort("Potential: variable not in scope")
  }
  let below = (1 << p) - 1
  let half = 1 << (self.vars.length() - 1)
  let pass = op => {
    (tab : Array[Double]) => {
      Array::makei(half, k => {
        let i = ((k & below.lnot()) << 1) | (k & below)
        op(tab[i], tab[i | (1 << p)])
      })
    }
  }
  self.lift(self.vars.filter(u => u != v), pass(low), pass(high))
}

///|
/// Σ_v φ。
pub fn Potential::sum_out(self : Potential, v : Int32) -> Potential {
  self.fold(v, (a, b) => a + b, (a, b) => a + b)
}

///|
/// [min_v φ, max_v φ]：不精確，但對 φ 的任何取值都有效。
fn Potential::span_out(self : Potential, v : Int32) -> Potential {
  let vars = self.vars.filter(u => u != v)
  let low = self.fold(v, (a, b) => if a <= b { a } else { b }, max_err)
  let high = self.fold(v, max_err, max_err)
  { vars, lo: low.lo, hi: high.hi, }
}

///|
/// 代入 v = value。
pub fn Potential::fix(self : Potential, v : Int32, value : Int32) -> Potential {
  guard value == 0 || value == 1 else {
    abort("Potential::fix: binary value expected")
  }
  let pick = (a, b) => if value == 1 { b } else { a }
  self.fold(v, pick, pick)
}

///|
/// 全部格的總和。
pub fn Potential::total(self : Potential) -> Interval {
  let sum = (tab : Array[Double]) => tab.fold(init=0.0, (a, b) => a + b)
  Interval(sum(self.lo), sum(self.hi))
}

///|
/// T-ve-3 由未歸一的質量界 (Z₀, Z₁) 得 Z₁/(Z₀+Z₁) 的界；總質量必為 0 時回 `None`。
/// 寫成 1/(1 + Z₀/Z₁)：三個浮點運算各自單調，捨入後仍有 lo ≤ hi；
/// Z₁/(Z₀+Z₁) 的分子分母同時變動，捨入後可能顛倒。
fn odds(z0 : Interval, z1 : Interval) -> Interval? {
  guard z0.hi + z1.hi > 0.0 else { return None }
  let part = (a, b) => if a > 0.0 { 1.0 / (1.0 + b / a) } else { 0.0 }
  Some(Interval(part(z1.lo, z0.hi), part(z1.hi, z0.lo)))
}

///|
/// 單變數勢表歸一後取 1 的機率；質量必為 0 時回 `None`。
pub fn Potential::posterior(self : Potential) -> Interval? {
  guard self.vars.length() == 1 else {
    abort("Potential::posterior: single variable required")
  }
  odds(Interval(self.lo[0], self.hi[0]), Interval(self.lo[1], self.hi[1]))
}

///|
/// 貪婪最小填充：消去後新增邊最少者先行，同分取度數小、編號小。
/// scopes 中沒有 `keep` 以外的變數時回 `None`。
fn next_out(scopes : Array[Array[Int32]], keep : Array[Int32]) -> Int32? {
  let vars : Array[Int32] = []
  for s in scopes {
    for v in s {
      vars.push(v)
    }
  }
  vars.sort()
  vars.dedup()
  let n = vars.length()
  let near = Array::make(n * n, false)
  let nbrs = Array::makei(n, _ => [])
  for s in scopes {
    let at = s.map(v => vars.search(v).unwrap())
    for i in at {
      for j in at {
        if i != j && !near[i * n + j] {
          near[i * n + j] = true
          nbrs[i].push(j)
        }
      }
    }
  }
  let mut best : (Int32, Int32, Int32)? = None
  for i in 0..<n {
    if keep.contains(vars[i]) {
      continue
    }
    let mut fill = 0
    for a in 0..<nbrs[i].length() {
      for b in 0..<a {
        if !near[nbrs[i][a] * n + nbrs[i][b]] {
          fill += 1
        }
      }
    }
    let score = (fill, nbrs[i].length(), vars[i])
    if best is None || score < best.unwrap() {
      best = Some(score)
    }
  }
  best.map(b => b.2)
}

///|
/// 消去一個桶。範圍放得進 `width` 就合併求和；否則拆成微桶（T-ve-2）。
fn clear_bucket(
  bucket : Array[Potential],
  v : Int32,
  width : Int32,
) -> Array[Potential] {
  let queue = bucket.copy()
  queue.sort_by((a, b) => b.vars.length().compare(a.vars.length()))
  let bins : Array[Potential] = []
  for f in queue {
    let mut placed = false
    for i in 0..<bins.length() {
      if union_vars(bins[i].vars, f.vars).length() <= width {
        bins[i] = bins[i].join(f)
        placed = true
        break
      }
    }
    if !placed {
      bins.push(f)
    }
  }
  bins.mapi((i, b) => if i == 0 { b.sum_out(v) } else { b.span_out(v) })
}

///|
/// Σ_{x∖keep} Π_f φ_f，表列於 `keep`（未歸一）。單一中間表至多 2^width 格
/// （原始因式與 keep 本身更大者除外）；放不下時結果為夾住真值的區間。
/// 不出現在任何因式中的變數不計入（其貢獻為每個 ×2，由呼叫端決定是否需要）。
pub fn sum_product(
  factors : Array[Potential],
  keep~ : Array[Int32],
  width~ : Int32 = 20,
) -> Potential {
  guard width >= 1 && width <= max_scope else {
    abort("sum_product: width must be 1..28")
  }
  let unit = Potential::tabulate(keep, _ => 1.0)
  let live = factors.copy()
  while next_out(live.map(f => f.vars), keep) is Some(v) {
    let bucket = live.filter(f => f.vars.contains(v))
    live.retain(f => !f.vars.contains(v))
    live.append(clear_bucket(bucket, v, width))
  }
  live.fold(init=unit, (acc, f) => acc.join(f))
}

///|
/// max_x Σ_k g_k(x_k)：同一套消去，改在 (max, +) 半環上進行；表值可為負。
pub fn max_sum(terms : Array[(Array[Int32], Array[Double])]) -> Double {
  let live = terms.map(t => Potential::{ vars: t.0, lo: t.1, hi: t.1, })
  while next_out(live.map(f => f.vars), []) is Some(v) {
    let bucket = live.filter(f => f.vars.contains(v))
    live.retain(f => !f.vars.contains(v))
    let scope = bucket.fold(init=[], (acc, f) => union_vars(acc, f.vars))
    let zero = Potential::tabulate(scope, _ => 0.0)
    let all = bucket.fold(init=zero, (acc, f) => acc.zip(f, (a, b) => a + b))
    live.push(all.fold(v, max_err, max_err))
  }
  live.fold(init=0.0, (acc, f) => acc + f.lo[0])
}

///|
/// T-ve-4 連結樹：依接合次序列出 (集合編號, 父編號)，根的父為 −1；沒有則 `None`。
pub fn join_tree(sets : Array[Array[Int32]]) -> Array[(Int32, Int32)]? {
  let m = sets.length()
  let shared = (i, j) => sets[i].filter(v => sets[j].contains(v))
  let used = Array::make(m, false)
  let link = Array::make(m, (-1, -1)) // (目前最大交集, 對方)
  let order : Array[(Int32, Int32)] = []
  for _ in 0..<m {
    let mut next = -1
    for i in 0..<m {
      if !used[i] && (next < 0 || link[i].0 > link[next].0) {
        next = i
      }
    }
    let parent = link[next].1
    // running intersection：與已接合者共有的變數須全在父集合內
    for j, _ in order {
      let seen = shared(next, order[j].0)
      if !seen.all(v => parent >= 0 && sets[parent].contains(v)) {
        return None
      }
    }
    used[next] = true
    order.push((next, parent))
    for i in 0..<m {
      let w = shared(i, next).length()
      if !used[i] && w > link[i].0 {
        link[i] = (w, next)
      }
    }
  }
  Some(order)
}

///|
/// 三角化後的極大團：依最小填充序符號消去各範圍。每個範圍含於某個團，
/// 且團族必有連結樹。
pub fn clique_cover(scopes : Array[Array[Int32]]) -> Array[Array[Int32]] {
  let live = scopes.copy()
  let bags : Array[Array[Int32]] = []
  while next_out(live, []) is Some(v) {
    let bag = live
      .filter(s => s.contains(v))
      .fold(init=[], (acc, s) => union_vars(acc, s))
    live.retain(s => !s.contains(v))
    live.push(bag.filter(u => u != v))
    if !bags.any(b => bag.all(u => b.contains(u))) {
      bags.push(bag)
    }
  }
  bags
}
