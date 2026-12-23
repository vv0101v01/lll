///|
/// 範疇1 eDSL：21 種語法（決策表見 docs/edsl.md §3）。
///
/// 每種語法三段：`T(...)` 只檢查與快照、`run` 才計算、`judge` 裁決主張。
/// 數值核心（`bayes`、`ci_glue`、`zdd_union`…）是執行層，不認識描述值。
/// `Lens`、`SmModel`、`Envelope` 本身就是領域型別，直接實作 `Syntax`。

///|
fn worst(a : Double, b : Double) -> Double {
  if a >= b || a.is_nan() {
    a
  } else {
    b
  }
}

///|
/// 固定探針核：k(i, j) = 100·i + j。窗口型語法以它驗證對位與別名。
fn probe(rows~ : Int32, cols~ : Int32) -> Kernel {
  Kernel(rows~, cols~, (i, j) => (100 * i + j).to_double())
}

///|
/// 探針上的位置讀值是否相符。
fn probed(k : Kernel, i : Int32, j : Int32, source : (Int32, Int32)) -> Bool {
  (at(k, i, j) - (100 * source.0 + source.1).to_double()).abs() < 0.5
}

///|
/// 貝氏反演 f†：後驗核 Y ⇝ X。
struct Dagger {
  f : Stoch
  prior : Law
}

///|
pub fn Dagger::Dagger(f : Stoch, prior~ : Law) -> Dagger raise IllFormed {
  require(
    prior.size() == f.dom(),
    by="dagger",
    "先驗須在 f 的定義域上",
  )
  { f, prior, }
}

///|
pub fn Dagger::run(self : Dagger) -> Kernel {
  bayes(self.f.k, self.prior.k)
}

///|
pub impl Notation for Dagger with fn notate(d, s) {
  s <+ "(\{d.f})† | \{d.prior}"
}

///|
pub impl Syntax for Dagger with fn sign(_) {
  Sign("dagger", cat=Markov, home="bayes", theorems="T-bayes-1..4")
}

///|
/// 貝氏恆等式：μ(x)·f(x,y) = ν(y)·f†(y,x)。
pub impl Syntax for Dagger with fn judge(d) {
  let (f, mu) = (d.f.k, d.prior.k)
  let back = d.run()
  let nu = pushforward(mu, f)
  let mut gap = 0.0
  for x in 0..<f.rows {
    for y in 0..<f.cols {
      let joint = at(mu, 0, x) * at(f, x, y)
      gap = worst((joint - at(nu, 0, y) * at(back, y, x)).abs(), gap)
    }
  }
  Verdict::within(gap)
}

///|
/// 解體 f : X ⇝ Y×Z 為邊緣與條件核，|Z| = tail。
struct Dis {
  f : Stoch
  tail : Int32
}

///|
pub fn Dis::Dis(f : Stoch, tail~ : Int32) -> Dis raise IllFormed {
  require(tail >= 1 && f.cod() % tail == 0, by="dis", "|Z| 須整除值域")
  { f, tail, }
}

///|
pub fn Dis::run(self : Dis) -> Disintegration {
  disintegrate(self.f.k, self.tail)
}

///|
pub impl Notation for Dis with fn notate(d, s) {
  s <+ "\{d.f} = g·h, |Z|=\{d.tail}"
}

///|
pub impl Syntax for Dis with fn sign(_) {
  Sign("dis", cat=Markov, home="conditional", theorems="T-dis-1..3")
}

///|
pub impl Syntax for Dis with fn judge(d) {
  Verdict::within(max_diff(reconstruct(d.run(), d.tail), d.f.k))
}

///|
/// 幾乎處處相等 f =_μ g。
struct AlmostSure {
  f : Stoch
  g : Stoch
  under : Law
}

///|
pub fn AlmostSure::AlmostSure(
  f : Stoch,
  g : Stoch,
  under~ : Law,
) -> AlmostSure raise IllFormed {
  let by = "ae"
  require(f.dom() == g.dom() && f.cod() == g.cod(), by~, "f、g 須同型")
  require(under.size() == f.dom(), by~, "測度須在定義域上")
  { f, g, under, }
}

///|
pub fn AlmostSure::run(self : AlmostSure) -> Bool {
  ae_eq(self.f.k, self.g.k, self.under.k)
}

///|
pub impl Notation for AlmostSure with fn notate(d, s) {
  s <+ "\{d.f} =_μ \{d.g}, μ : \{d.under}"
}

///|
pub impl Syntax for AlmostSure with fn sign(_) {
  Sign("ae", cat=Markov, home="ae", theorems="T-ae-1..4")
}

///|
pub impl Syntax for AlmostSure with fn judge(d) {
  Verdict::within(ae_gap(d.f.k, d.g.k, d.under.k))
}

///|
/// 條件獨立黏合：joint(a,b,c) = μ_A(a)·K_B(a→b)·K_C(a→c)。
struct Glue {
  apex : Law
  left : Stoch
  right : Stoch
  a : Vars
  b : Vars
  c : Vars
}

///|
pub fn Glue::Glue(
  apex~ : Law,
  left~ : Stoch,
  right~ : Stoch,
  a~ : Vars,
  b~ : Vars,
  c~ : Vars,
) -> Glue raise IllFormed {
  let by = "glue"
  require(
    (a & b).is_empty() && (a & c).is_empty() && (b & c).is_empty(),
    by~,
    "三組變數須互斥",
  )
  let size = mask_size(a.mask)
  require(apex.size() == size, by~, "頂點分佈須在 2^|A| 上")
  require(
    left.dom() == size && right.dom() == size,
    by~,
    "兩翼須自 A 出發",
  )
  require(
    left.cod() == mask_size(b.mask) && right.cod() == mask_size(c.mask),
    by~,
    "兩翼值域須為 2^|B|、2^|C|",
  )
  { apex, left, right, a, b, c, }
}

///|
pub fn Glue::run(self : Glue) -> Kernel {
  ci_glue(
    self.apex.k,
    self.a.mask,
    self.left.k,
    self.b.mask,
    self.right.k,
    self.c.mask,
  )
}

///|
pub impl Notation for Glue with fn notate(d, s) {
  s <+ "\{d.b} ⟵ \{d.a} ⟶ \{d.c}"
}

///|
pub impl Syntax for Glue with fn sign(_) {
  Sign("glue", cat=Markov, home="presheaf", theorems="T-pf-2,3")
}

///|
/// 黏合結果列隨機，且限制回 A∪B 時復原 μ_A·K_B。
pub impl Syntax for Glue with fn judge(d) {
  let joint = d.run()
  let all = d.a | d.b | d.c
  let ab = d.a | d.b
  // joint 以 all 的 rank 打包；只在 all 為前綴時可直接用遮罩，故逐格累加
  let marg = Array::make(mask_size(ab.mask), 0.0)
  for col in 0..<joint.cols {
    let key = expand_key(col, all.mask)
    let r = rank_of(key & ab.mask, ab.mask)
    marg[r] = marg[r] + at(joint, 0, col)
  }
  let mut gap = 0.0
  for r, got in marg {
    let key = expand_key(r, ab.mask)
    let x = rank_of(key & d.a.mask, d.a.mask)
    let y = rank_of(key & d.b.mask, d.b.mask)
    gap = worst((got - at(d.apex.k, 0, x) * at(d.left.k, x, y)).abs(), gap)
  }
  Verdict::holds(is_stochastic(joint)) & Verdict::within(gap)
}

///|
/// 因果查詢 v ⫫ w ∣ given（d-分離）。
struct Query {
  dag : Dag
  v : Int32
  w : Int32
  given : Vars
}

///|
pub fn Query::Query(
  dag : Dag,
  v~ : Int32,
  w~ : Int32,
  given~ : Vars = Vars::{ mask: 0, },
) -> Query raise IllFormed {
  let by = "query"
  require(v >= 0 && v < dag.n && w >= 0 && w < dag.n, by~, "節點須在圖內")
  require(v != w, by~, "兩端須相異")
  require(!given[v] && !given[w], by~, "端點不得同時為條件")
  require(given.mask >> dag.n == 0, by~, "條件集須在圖內")
  { dag, v, w, given, }
}

///|
pub fn Query::run(self : Query) -> Bool {
  d_separate(self.dag, self.v, self.w, self.given.mask)
}

///|
pub impl Notation for Query with fn notate(d, s) {
  s <+ "\{d.v} ⫫ \{d.w} ∣ \{d.given}"
}

///|
pub impl Syntax for Query with fn sign(_) {
  Sign("query", cat=Markov, home="blanket", theorems="T-ca-1..3")
}

///|
pub impl Syntax for Query with fn judge(d) {
  Verdict::holds(d.run())
}

///|
/// 布萊克威爾序 e ⪯ below：e 可由 below 加噪得到。
struct Order {
  e : Stoch
  below : Stoch
}

///|
pub fn Order::Order(e : Stoch, below~ : Stoch) -> Order raise IllFormed {
  require(
    e.dom() == below.dom(),
    by="order",
    "兩實驗須共用同一狀態空間",
  )
  { e, below, }
}

///|
/// 回傳粗化見證；`None` 表未找到（不等於否證）。
pub fn Order::run(self : Order) -> Kernel? {
  blackwell_le(self.e.k, self.below.k)
}

///|
pub impl Notation for Order with fn notate(d, s) {
  s <+ "\{d.e} ⪯ \{d.below}"
}

///|
pub impl Syntax for Order with fn sign(_) {
  Sign("order", cat=Markov, home="blackwell", theorems="T-bl-1..4")
}

///|
pub impl Syntax for Order with fn judge(d) {
  match d.run() {
    Some(g) => Verdict::within(garbling_residual(d.e.k, d.below.k, g))
    None => Verdict::holds(false)
  }
}

///|
/// 柯爾莫哥洛夫乘積 μ ⊗ ν。
struct Indep {
  mu : Law
  nu : Law
}

///|
pub fn Indep::Indep(mu : Law, nu : Law) -> Indep {
  { mu, nu, }
}

///|
pub fn Indep::run(self : Indep) -> Kernel {
  kproduct(self.mu.k, self.nu.k)
}

///|
pub impl Notation for Indep with fn notate(d, s) {
  s <+ "\{d.mu} ⊗ \{d.nu}"
}

///|
pub impl Syntax for Indep with fn sign(_) {
  Sign("indep", cat=Markov, home="kproduct", theorems="T-kp-1..4")
}

///|
/// 互資訊為 0，且兩側邊緣復原。
pub impl Syntax for Indep with fn judge(d) {
  let joint = d.run()
  let nx = d.mu.size()
  Verdict::within(mutual_info(joint, nx).abs()) &
  Verdict::within(max_diff(marginal(joint, nx, 0), d.mu.k)) &
  Verdict::within(max_diff(marginal(joint, nx, 1), d.nu.k))
}

///|
/// 參數化強制子 X×P ⇝ Y×P，(x,p) ↦ (f(x), p)。
struct Lift {
  f : Stoch
  params : Law
}

///|
pub fn Lift::Lift(f : Stoch, params~ : Law) -> Lift {
  { f, params, }
}

///|
pub fn Lift::run(self : Lift) -> Kernel {
  strength(self.f.k, self.params.k)
}

///|
pub impl Notation for Lift with fn notate(d, s) {
  s <+ "\{d.f} ⋉ \{d.params}"
}

///|
pub impl Syntax for Lift with fn sign(_) {
  Sign("lift", cat=Markov, home="param", theorems="T-par-1..4")
}

///|
/// 對均勻輸入推前後：Y 側復原 f 的推前，P 側保留 ν。
pub impl Syntax for Lift with fn judge(d) {
  let mu = uniform(d.f.dom())
  let joint = pushforward(kproduct(mu, d.params.k), d.run())
  let ny = d.f.cod()
  Verdict::within(max_diff(marginal(joint, ny, 0), pushforward(mu, d.f.k))) &
  Verdict::within(max_diff(marginal(joint, ny, 1), d.params.k))
}

///|
/// 逐纖維複合 after ∘ f。
struct Fiberwise {
  f : FiberMap
  after : FiberMap
}

///|
pub fn Fiberwise::Fiberwise(
  f : FiberMap,
  after~ : FiberMap,
) -> Fiberwise raise IllFormed {
  let by = "fiberwise"
  require(f.ks.length() == after.ks.length(), by~, "索引集須一致")
  for i, k in f.ks {
    require(k.cols == after.ks[i].rows, by~, "逐纖維須可合成")
  }
  { f, after, }
}

///|
pub fn Fiberwise::run(self : Fiberwise) -> FiberMap {
  fiber_seq(self.f, self.after)
}

///|
pub impl Notation for Fiberwise with fn notate(d, s) {
  s <+ "[\{d.after.ks}] ∘ᵢ [\{d.f.ks}]"
}

///|
pub impl Syntax for Fiberwise with fn sign(_) {
  Sign("fiberwise", cat=Markov, home="indexed", theorems="T-idx-1")
}

///|
/// 前後各接單位族，結果不變。
pub impl Syntax for Fiberwise with fn judge(d) {
  let out = d.run()
  let before = fiber_seq(fiber_id(out.ks.map(k => k.rows)), out)
  let behind = fiber_seq(out, fiber_id(out.ks.map(k => k.cols)))
  Verdict::within(fiber_max_diff(before, out)) &
  Verdict::within(fiber_max_diff(behind, out))
}

///|
/// 三律（GetPut、PutGet、PutPut）的最大殘差。
pub fn Lens::run(self : Lens) -> Double {
  worst(
    law_lens_getput(self),
    worst(law_lens_putget(self), law_lens_putput(self)),
  )
}

///|
pub impl Notation for Lens with fn notate(l, s) {
  s <+ "lens(get \{l.get}, put \{l.put})"
}

///|
pub impl Syntax for Lens with fn sign(_) {
  Sign("lens", cat=Markov, home="indexed", theorems="T-lens-1..3")
}

///|
pub impl Syntax for Lens with fn judge(l) {
  Verdict::within(l.run())
}

///|
/// 隨機餘代數 c : X ⇝ X×Y 的 n 步行為。
struct Evolve {
  c : Stoch
  out : Int32
  steps : Int32
}

///|
pub fn Evolve::Evolve(
  c : Stoch,
  out~ : Int32,
  steps~ : Int32 = 1,
) -> Evolve raise IllFormed {
  let by = "evolve"
  require(out >= 1 && c.cod() == c.dom() * out, by~, "須為 c : X → X×Y")
  require(steps >= 1, by~, "步數須 ≥ 1")
  { c, out, steps, }
}

///|
pub fn Evolve::run(self : Evolve) -> Kernel {
  behavior(self.c.k, self.out, self.steps)
}

///|
pub impl Notation for Evolve with fn notate(d, s) {
  s <+ "(\{d.c})^\{d.steps}"
}

///|
pub impl Syntax for Evolve with fn sign(_) {
  Sign("evolve", cat=Markov, home="coalgebra", theorems="T-co-1..3")
}

///|
pub impl Syntax for Evolve with fn judge(d) {
  Verdict::within(max_diff(d.run(), behavior_paths(d.c.k, d.out, d.steps)))
}

///|
/// 確定性態射（以映射表指定唯一像）。
struct Det {
  table : Array[Int32]
  cod : Int32
}

///|
pub fn Det::Det(table : Array[Int32], cod~ : Int32) -> Det raise IllFormed {
  require(table.length() >= 1, by="det", "定義域非空")
  require(table.all(y => y >= 0 && y < cod), by="det", "像須在值域內")
  { table: table.copy(), cod, }
}

///|
pub fn Det::run(self : Det) -> Kernel {
  Kernel::det(self.table, cod=self.cod)
}

///|
pub impl Notation for Det with fn notate(d, s) {
  s <+ "x ↦ [\{d.table}]_\{d.cod}"
}

///|
pub impl Syntax for Det with fn sign(_) {
  Sign("det", cat=Markov, home="det", theorems="T-det-1..4")
}

///|
pub impl Syntax for Det with fn judge(d) {
  Verdict::within(law_copy_naturality(d.run()))
}

///|
/// 圖重寫：對已通過型別推導的表達式套用保義規則至不動點。
struct Rewrite {
  e : Expr
}

///|
/// 型別推導失敗（合成不接、配對輸入不同）即拒絕建構。
pub fn Rewrite::Rewrite(e : Expr) -> Rewrite raise IllFormed {
  ignore(infer(e))
  { e, }
}

///|
pub fn Rewrite::run(self : Rewrite) -> Expr {
  optimize(self.e)
}

///|
pub impl Notation for Rewrite with fn notate(d, s) {
  s <+ "⟦\{d.e}⟧"
}

///|
pub impl Syntax for Rewrite with fn sign(_) {
  Sign("rewrite", cat=Markov, tier=Low, home="rewrite", theorems="T-rw-1..3")
}

///|
pub impl Syntax for Rewrite with fn judge(d) {
  let out = d.run()
  Verdict::within(max_diff(eval(out), eval(d.e))) &
  Verdict::holds(expr_size(out) <= expr_size(d.e))
}

///|
/// 零拷貝列視圖的窗口形狀；緩衝在 `run(k)` 才出現。
struct View {
  row : Int32
}

///|
pub fn View::View(row~ : Int32) -> View raise IllFormed {
  require(row >= 0, by="view", "列號須 ≥ 0")
  { row, }
}

///|
pub fn View::run(self : View, k : Kernel) -> ZView raise IllFormed {
  require(self.row < k.rows, by="view", "列號超出核的列數")
  zrow(k, self.row)
}

///|
pub impl Notation for View with fn notate(d, s) {
  s <+ "k[\{d.row}, ·]"
}

///|
pub impl Syntax for View with fn sign(_) {
  Sign("view", cat=Markov, tier=Low, home="zerocopy", theorems="T-zc-1..3")
}

///|
/// 在探針核上：經視圖寫入，原核同一格立即可見。
pub impl Syntax for View with fn judge(d) {
  let k = probe(rows=d.row + 1, cols=3)
  let v = zrow(k, d.row)
  zset(v, 2, -1.0)
  Verdict::holds(physical_equal(v.buf, k.buf) && v.len == k.cols) &
  Verdict::within((at(k, d.row, 2) + 1.0).abs())
}

///|
/// 馬可夫毯動態重劃分：對邊 u→w 施以 `edit` 後，節點 `at` 的新毯。
struct Reblanket {
  dag : Dag
  at : Int32
  edge : (Int32, Int32)
  edit : Edit
}

///|
pub fn Reblanket::Reblanket(
  dag : Dag,
  at~ : Int32,
  edge~ : (Int32, Int32),
  edit~ : Edit = Add,
) -> Reblanket raise IllFormed {
  let by = "reblanket"
  let (u, w) = edge
  let inside = fn(v : Int32) { v >= 0 && v < dag.n }
  require(inside(at) && inside(u) && inside(w), by~, "節點須在圖內")
  if edit is Add {
    require(!dag.par[w].contains(u), by~, "欲增之邊已存在")
    require(
      ((descendants(dag, 1 << w) >> u) & 1) == 0,
      by~,
      "增邊後須仍無環",
    )
  }
  { dag, at, edge, edit, }
}

///|
fn Reblanket::edited(self : Reblanket) -> Dag {
  redivide_dag(self.dag, self.edit, self.edge.0, self.edge.1)
}

///|
pub fn Reblanket::run(self : Reblanket) -> Vars {
  Vars::{ mask: blanket(self.edited(), self.at), }
}

///|
pub impl Notation for Reblanket with fn notate(d, s) {
  let op = match d.edit {
    Add => "+"
    Cut => "−"
  }
  s <+ "MB(\{d.at}; G \{op} \{d.edge.0}→\{d.edge.1})"
}

///|
pub impl Syntax for Reblanket with fn sign(_) {
  Sign("reblanket", cat=Markov, home="blanket", theorems="T-ca-4..6")
}

///|
/// 毯的刻畫：給定毯時與其餘節點全部 d-分離，且毯中任一點都不可省。
pub impl Syntax for Reblanket with fn judge(d) {
  let dag = d.edited()
  let mb = d.run()
  let mut ok = true
  for w in 0..<dag.n {
    if w == d.at {
      continue
    }
    let rest = if mb[w] { mb.mask ^ (1 << w) } else { mb.mask }
    ok = ok && d_separate(dag, d.at, w, rest) != mb[w]
  }
  Verdict::holds(ok)
}

///|
/// 零成本結構遷移：共享緩衝上的子視圖窗口。
struct Migrate {
  at : (Int32, Int32)
  size : (Int32, Int32)
}

///|
pub fn Migrate::Migrate(
  at~ : (Int32, Int32) = (0, 0),
  size~ : (Int32, Int32),
) -> Migrate raise IllFormed {
  require(at.0 >= 0 && at.1 >= 0, by="migrate", "起點須 ≥ 0")
  require(size.0 >= 1 && size.1 >= 1, by="migrate", "窗口非空")
  { at, size, }
}

///|
pub fn Migrate::run(self : Migrate, k : Kernel) -> Kernel raise IllFormed {
  require(
    self.at.0 + self.size.0 <= k.rows && self.at.1 + self.size.1 <= k.cols,
    by="migrate",
    "窗口須落在核內",
  )
  zslide(k, self.at.0, self.at.1, self.size.0, self.size.1)
}

///|
pub impl Notation for Migrate with fn notate(d, s) {
  s <+ "k[\{d.at.0}:+\{d.size.0}, \{d.at.1}:+\{d.size.1}]"
}

///|
pub impl Syntax for Migrate with fn sign(_) {
  Sign("migrate", cat=Markov, home="zerocopy", theorems="T-zc-4")
}

///|
pub impl Syntax for Migrate with fn judge(d) {
  let ((r, c), (rows, cols)) = (d.at, d.size)
  let k = probe(rows=r + rows, cols=c + cols)
  let w = zslide(k, r, c, rows, cols)
  Verdict::holds(
    physical_equal(w.buf, k.buf) &&
    probed(w, 0, 0, (r, c)) &&
    probed(w, rows - 1, cols - 1, (r + rows - 1, c + cols - 1)),
  )
}

///|
/// 干預截斷與反事實孿生圖：把 `pin` 內的節點釘住，屬於 `to` 者為 1、其餘為 0。
struct Twin {
  dag : Dag
  cpds : Array[Kernel]
  pin : Vars
  to : Vars
}

///|
pub fn Twin::Twin(
  dag : Dag,
  cpds~ : Array[Stoch],
  pin~ : Vars,
  to~ : Vars,
) -> Twin raise IllFormed {
  let by = "twin"
  require(dag.n <= 6, by~, "稠密孿生圖上限 6 節點")
  require(cpds.length() == dag.n, by~, "每節點一份 CPD")
  for v, c in cpds {
    require(
      c.cod() == 2 && c.dom() == 1 << dag.par[v].length(),
      by~,
      "CPD 須為 2^|父| → 2",
    )
  }
  require(pin.mask >> dag.n == 0, by~, "干預集須在圖內")
  require(to.within(pin), by~, "取值 1 的節點須屬於干預集")
  { dag, cpds: cpds.map(c => c.k), pin, to, }
}

///|
pub fn Twin::run(self : Twin) -> Kernel {
  twin_joint(self.dag, self.cpds, self.pin.mask, self.to.mask)
}

///|
pub impl Notation for Twin with fn notate(d, s) {
  s <+ "P(V, V′ | do(\{d.to}=1, \{d.pin - d.to}=0))"
}

///|
pub impl Syntax for Twin with fn sign(_) {
  Sign("twin", cat=Markov, home="causal", theorems="T-cf-1..4")
}

///|
/// 孿生聯合為分佈；事實側復原原聯合、反事實側等於截斷聯合。
pub impl Syntax for Twin with fn judge(d) {
  Verdict::holds(is_stochastic(d.run())) &
  Verdict::within(
    twin_consistency_residual(d.dag, d.cpds, d.pin.mask, d.to.mask),
  )
}

///|
/// 零分配重讀：同一緩衝換一種形狀。
struct Reinterpret {
  rows : Int32
  cols : Int32
}

///|
pub fn Reinterpret::Reinterpret(
  rows~ : Int32,
  cols~ : Int32,
) -> Reinterpret raise IllFormed {
  require(rows >= 1 && cols >= 1, by="reinterpret", "形狀非空")
  { rows, cols, }
}

///|
pub fn Reinterpret::run(
  self : Reinterpret,
  k : Kernel,
) -> Kernel raise IllFormed {
  require(
    k.rows * k.cols == self.rows * self.cols,
    by="reinterpret",
    "元素個數須相同",
  )
  require(is_contiguous(k), by="reinterpret", "來源須為連續佈局")
  zcast(k, self.rows, self.cols)
}

///|
pub impl Notation for Reinterpret with fn notate(d, s) {
  s <+ "k ⇒ \{d.rows}×\{d.cols}"
}

///|
pub impl Syntax for Reinterpret with fn sign(_) {
  Sign("reinterpret", cat=Markov, tier=Low, home="zerocopy", theorems="T-zc-4")
}

///|
pub impl Syntax for Reinterpret with fn judge(d) {
  let n = d.rows * d.cols
  let k = probe(rows=1, cols=n)
  let r = zcast(k, d.rows, d.cols)
  Verdict::holds(
    physical_equal(r.buf, k.buf) &&
    probed(r, 0, 0, (0, 0)) &&
    probed(r, d.rows - 1, d.cols - 1, (0, n - 1)),
  )
}

///|
/// release → glue 全程是否同一緩衝。
pub fn Envelope::run(self : Envelope) -> Bool {
  zshare_witness(self)
}

///|
pub impl Notation for Envelope with fn notate(e, s) {
  s <+ "\{e.port.name()} ⇄ [\{e.off}:]"
}

///|
pub impl Syntax for Envelope with fn sign(_) {
  Sign("zshare", cat=Markov, tier=Low, home="envelope", theorems="T-zc-5")
}

///|
pub impl Syntax for Envelope with fn judge(e) {
  Verdict::holds(e.run())
}

///|
priv enum FamTree {
  Members(Array[Int32])
  Union(FamTree, FamTree)
  Meet(FamTree, FamTree)
  Minus(FamTree, FamTree)
}

///|
/// 集合族；`|` 聯、`&` 交、`-` 差只組描述，`run` 才編譯成 ZDD。
struct SetFam {
  n : Int32
  body : FamTree
}

///|
pub fn SetFam::SetFam(
  n~ : Int32,
  members : Array[Vars],
) -> SetFam raise IllFormed {
  require(n >= 1 && n <= 16, by="zdd", "變數數須在 1..16")
  require(members.all(m => m.mask >> n == 0), by="zdd", "成員須在宇宙內")
  { n, body: Members(members.map(m => m.mask)), }
}

///|
fn SetFam::join(
  a : SetFam,
  b : SetFam,
  op : (FamTree, FamTree) -> FamTree,
) -> SetFam {
  { n: if a.n >= b.n { a.n } else { b.n }, body: op(a.body, b.body), }
}

///|
pub impl BitOr for SetFam with fn lor(a, b) {
  a.join(b, (x, y) => Union(x, y))
}

///|
pub impl BitAnd for SetFam with fn land(a, b) {
  a.join(b, (x, y) => Meet(x, y))
}

///|
pub impl Sub for SetFam with fn sub(a, b) {
  a.join(b, (x, y) => Minus(x, y))
}

///|
/// 編譯成零抑制決策圖，回傳（圖, 根節點）。
pub fn SetFam::run(self : SetFam) -> (Zdd, Int32) {
  let z = Zdd(self.n)
  letrec go = (body : FamTree) => {
    match body {
      Members(ms) => zdd_of_masks(z, ms)
      Union(a, b) => zdd_union(z, go(a), go(b))
      Meet(a, b) => zdd_inter(z, go(a), go(b))
      Minus(a, b) => zdd_diff(z, go(a), go(b))
    }
  }
  (z, go(self.body))
}

///|
fn FamTree::contains(self : FamTree, m : Int32) -> Bool {
  match self {
    Members(ms) => ms.contains(m)
    Union(a, b) => a.contains(m) || b.contains(m)
    Meet(a, b) => a.contains(m) && b.contains(m)
    Minus(a, b) => a.contains(m) && !b.contains(m)
  }
}

///|
impl Notation for FamTree with fn notate(b, s) {
  match b {
    Members(ms) => s <+ "F\{ms.length()}"
    Union(x, y) => s <+ "(\{x} ∪ \{y})"
    Meet(x, y) => s <+ "(\{x} ∩ \{y})"
    Minus(x, y) => s <+ "(\{x} ∖ \{y})"
  }
}

///|
pub impl Notation for SetFam with fn notate(d, s) {
  s <+ "\{d.body} ⊆ 2^\{d.n}"
}

///|
pub impl Syntax for SetFam with fn sign(_) {
  Sign("zdd", cat=Markov, home="zdd", theorems="T-zdd-1..8")
}

///|
/// 對整個冪集逐一清點，成員與計數都須與 ZDD 一致。
pub impl Syntax for SetFam with fn judge(d) {
  let (z, root) = d.run()
  let mut count = 0
  let mut ok = true
  for m in 0..<(1 << d.n) {
    let inside = d.body.contains(m)
    if inside {
      count = count + 1
    }
    ok = ok && zdd_member(z, root, m) == inside
  }
  Verdict::holds(ok && zdd_count(z, root) == count)
}

///|
/// c-分解殘差：觀測邊際與 c-因子乘積的最大差。
pub fn SmModel::run(self : SmModel) -> Double {
  c_factorization_residual(self)
}

///|
pub impl Notation for SmModel with fn notate(m, s) {
  s <+ "P(v) = ∏ Q_S, |V|=\{m.n_obs}/\{m.dag.n}"
}

///|
pub impl Syntax for SmModel with fn sign(_) {
  Sign("cfactor", cat=Markov, home="ccfactor", theorems="T-cc-1..4")
}

///|
pub impl Syntax for SmModel with fn judge(m) {
  Verdict::within(m.run()) & Verdict::within(c_factor_normalization_residual(m))
}

///|
/// 本範疇每種語法一個主張成立的樣本；`length()` 即語法種數。
pub fn gallery() -> Array[&Syntax] raise IllFormed {
  let mu = Law::of([0.4, 0.6])
  let f = Stoch(random_kernel(2, 4, 181))
  let coin = Stoch(Kernel::flat(rows=1, cols=2, [0.4, 0.6]))
  let flip = Stoch(Kernel::flat(rows=2, cols=2, [0.7, 0.3, 0.2, 0.8]))
  let same = Stoch(idn(2))
  let chain = Dag(n=3, [(0, 1), (1, 2)])
  let edge = Dag(n=2, [(0, 1)])
  [
    f |> Dagger(prior=mu),
    f |> Dis(tail=2),
    AlmostSure(f, f, under=mu),
    Glue(apex=mu, left=flip, right=same, a=Vars([0]), b=Vars([1]), c=Vars([2])),
    chain |> Query(v=0, w=2, given=Vars([1])),
    f |> Order(below=same),
    Indep(mu, Law::of([0.2, 0.3, 0.5])),
    flip |> Lift(params=mu),
    FiberMap([flip.k]) |> Fiberwise(after=FiberMap([f.k])),
    projection_lens(3, 2),
    f |> Evolve(out=2, steps=3),
    [0, 1, 1] |> Det(cod=2),
    Rewrite(EId(4) * EAtom(f.k)),
    View(row=1),
    Dag(n=4, [(0, 2), (0, 1), (1, 2)]) |> Reblanket(at=2, edge=(2, 3)),
    Migrate(at=(1, 1), size=(2, 2)),
    Twin(edge, cpds=[coin, flip], pin=Vars([0]), to=Vars([0])),
    Reinterpret(rows=3, cols=4),
    iface_release(random_kernel(2, 3, 189)),
    SetFam(n=3, [Vars([0]), Vars([1])]) | SetFam(n=3, [Vars([0, 1])]),
    SmModel(edge, cpds=[coin.k, flip.k], observed=2),
  ]
}
