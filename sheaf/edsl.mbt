///|
/// 範疇4 eDSL：22 種語法（19 高階 + 3 底層；決策表見 docs/edsl.md §3）。
/// `Site`、`CellSheaf`、`Hypergraph`、`Cosheaf` 本身就是領域型別，直接實作 `Syntax`。
/// 開集一律是 `Vars`（點的集合）；截面是在全空間上取值、開集外為 0 的陣列。

///|
using @markov {
  type IllFormed,
  type Kernel,
  type Law,
  type Vars,
  type Verdict,
  trait Notation,
  trait Syntax,
  require,
}

///|
using @optics {type FreeEnergy}

///|
/// 全空間 0..n-1。
fn space(n : Int32) -> Int32 {
  (1 << n) - 1
}

///|
/// 截面長度即點數；開集須落在空間內。
fn require_section(
  v : Array[Double],
  opens : Array[Vars],
  by~ : String,
) -> Unit raise IllFormed {
  let n = v.length()
  require(n >= 1 && n < 30, by~, "點數須在 1..29")
  for u in opens {
    require((u.mask & space(n)) == u.mask, by~, "開集須落在空間內")
  }
}

///|
fn gap(a : Array[Double], b : Array[Double]) -> Double {
  let mut m = 0.0
  for i, x in a {
    let d = (x - b[i]).abs()
    if d > m || d.is_nan() {
      m = d
    }
  }
  m
}

///|
/// 截面沿 to ⊆ from 的限制。
struct Restrict {
  v : Array[Double]
  from : Vars
  to : Vars
}

///|
pub fn Restrict::Restrict(
  v : Array[Double],
  from~ : Vars,
  to~ : Vars,
) -> Restrict raise IllFormed {
  let by = "restrict"
  require_section(v, [from], by~)
  require(to.within(from), by~, "須 V ⊆ U")
  { v: v.copy(), from, to, }
}

///|
pub fn Restrict::run(self : Restrict) -> Array[Double] {
  fn_restrict(self.v, self.from.mask, self.to.mask)
}

///|
pub impl Notation for Restrict with fn notate(d, s) {
  s <+ "s|\{d.from} → s|\{d.to}"
}

///|
pub impl Syntax for Restrict with fn sign(_) {
  Sign("restrict", cat=Sheaf, home="site", theorems="T4-res-1")
}

///|
/// 函子性：同開集限制為恆等，且逐點經 V 限制到 W 等於直接限制到 W。
pub impl Syntax for Restrict with fn judge(d) {
  let once = d.run()
  let (u, v) = (d.from.mask, d.to.mask)
  let mut out = Verdict::within(gap(fn_restrict(once, v, v), once))
  for x in d.to.items() {
    let w = v ^ (1 << x)
    let direct = fn_restrict(d.v, u, w)
    out = out & Verdict::within(gap(fn_restrict(once, v, w), direct))
  }
  out
}

///|
/// 景的三條公理 (J1)(J2)(J3)。
pub fn Site::run(self : Site) -> Bool {
  j_axioms(self)
}

///|
pub impl Notation for Site with fn notate(d, s) {
  s <+ "(C, J), |C|=\{d.poset.n}"
}

///|
pub impl Syntax for Site with fn sign(_) {
  Sign("site", cat=Sheaf, home="site", theorems="T4-site-1")
}

///|
pub impl Syntax for Site with fn judge(d) {
  Verdict::holds(d.run())
}

///|
/// 下降：兩開集上的截面黏成聯集上的截面。
struct Descent {
  left : Array[Double]
  u : Vars
  right : Array[Double]
  v : Vars
}

///|
pub fn Descent::Descent(
  left~ : Array[Double],
  u~ : Vars,
  right~ : Array[Double],
  v~ : Vars,
) -> Descent raise IllFormed {
  let by = "descent"
  require(left.length() == right.length(), by~, "兩截面須在同一空間")
  require_section(left, [u, v], by~)
  { left: left.copy(), u, right: right.copy(), v, }
}

///|
/// （黏合結果, 交集上是否相容）。
pub fn Descent::run(self : Descent) -> (Array[Double], Bool) {
  fn_glue(self.left, self.u.mask, self.right, self.v.mask)
}

///|
pub impl Notation for Descent with fn notate(d, s) {
  s <+ "s|\{d.u} ∪ s|\{d.v}"
}

///|
pub impl Syntax for Descent with fn sign(_) {
  Sign("descent", cat=Sheaf, home="descent", theorems="T4-descent-1a")
}

///|
pub impl Syntax for Descent with fn judge(d) {
  Verdict::holds(fn_glue_unique(d.left, d.u.mask, d.right, d.v.mask))
}

///|
/// 限制保芽。
struct Germ {
  v : Array[Double]
  from : Vars
  to : Vars
}

///|
pub fn Germ::Germ(
  v : Array[Double],
  from~ : Vars,
  to~ : Vars,
) -> Germ raise IllFormed {
  require_section(v, [from], by="germ")
  require(to.within(from), by="germ", "須 V ⊆ U")
  { v: v.copy(), from, to, }
}

///|
pub fn Germ::run(self : Germ) -> Double {
  germ_restrict_residual(self.v, self.from.mask, self.to.mask)
}

///|
pub impl Notation for Germ with fn notate(d, s) {
  s <+ "germₓ(s|\{d.to}) = germₓ(s|\{d.from})"
}

///|
pub impl Syntax for Germ with fn sign(_) {
  Sign("germ", cat=Sheaf, home="stalk", theorems="T4-germ-1a")
}

///|
pub impl Syntax for Germ with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 常數預層 c 的層化單位 η 之自然性。
struct Sheafify {
  c : Double
  from : Vars
  to : Vars
  n : Int32
}

///|
pub fn Sheafify::Sheafify(
  c : Double,
  from~ : Vars,
  to~ : Vars,
  n~ : Int32,
) -> Sheafify raise IllFormed {
  let by = "sheafify"
  require(n >= 1 && n < 30, by~, "點數須在 1..29")
  require((from.mask & space(n)) == from.mask, by~, "開集須落在空間內")
  require(to.within(from), by~, "須 V ⊆ U")
  { c, from, to, n, }
}

///|
pub fn Sheafify::run(self : Sheafify) -> Double {
  sheafify_unit_natural(self.c, self.from.mask, self.to.mask, self.n)
}

///|
pub impl Notation for Sheafify with fn notate(d, s) {
  s <+ "η(\{d.c}|\{d.to}) = η(\{d.c})|\{d.to}"
}

///|
pub impl Syntax for Sheafify with fn sign(_) {
  Sign("sheafify", cat=Sheaf, home="sheafify", theorems="T4-sheaf-1b")
}

///|
pub impl Syntax for Sheafify with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 沿包含 i : A ↪ X 拉回後限制；s 是 from 上的截面。
struct Pullback {
  s : Array[Double]
  along : Vars
  from : Vars
  to : Vars
}

///|
pub fn Pullback::Pullback(
  s : Array[Double],
  along~ : Vars,
  from~ : Vars,
  to~ : Vars,
) -> Pullback raise IllFormed {
  let by = "pullback"
  require_section(s, [along], by~)
  require(to.within(from) && from.within(along), by~, "須 W ⊆ U ⊆ A")
  for i, x in s {
    require(from[i] || x == 0.0, by~, "截面須支撐在 U 上")
  }
  { s: s.copy(), along, from, to, }
}

///|
pub fn Pullback::run(self : Pullback) -> Double {
  pullback_natural_residual(
    self.s,
    self.along.mask,
    self.from.mask,
    self.to.mask,
  )
}

///|
pub impl Notation for Pullback with fn notate(d, s) {
  s <+ "i*F(\{d.from}) → i*F(\{d.to}), A=\{d.along}"
}

///|
pub impl Syntax for Pullback with fn sign(_) {
  Sign("pullback", cat=Sheaf, home="geom", theorems="T4-geo-pull-1")
}

///|
pub impl Syntax for Pullback with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 沿包含 i : A ↪ X 前推後限制。
struct Pushforward {
  s : Array[Double]
  along : Vars
  from : Vars
  to : Vars
}

///|
pub fn Pushforward::Pushforward(
  s : Array[Double],
  along~ : Vars,
  from~ : Vars,
  to~ : Vars,
) -> Pushforward raise IllFormed {
  let by = "pushforward"
  require_section(s, [along, from], by~)
  require(to.within(from), by~, "須 V′ ⊆ V")
  { s: s.copy(), along, from, to, }
}

///|
pub fn Pushforward::run(self : Pushforward) -> Double {
  unit_natural_residual(self.s, self.along.mask, self.from.mask, self.to.mask)
}

///|
pub impl Notation for Pushforward with fn notate(d, s) {
  s <+ "i₊F(\{d.from}) → i₊F(\{d.to}), A=\{d.along}"
}

///|
pub impl Syntax for Pushforward with fn sign(_) {
  Sign("pushforward", cat=Sheaf, home="geom", theorems="T4-geo-push-1")
}

///|
pub impl Syntax for Pushforward with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 上邊界複形的缺口 ‖δ¹δ⁰‖。
pub fn CellSheaf::run(self : CellSheaf) -> Double {
  coboundary_residual(self)
}

///|
pub impl Notation for CellSheaf with fn notate(_, s) {
  s <+ "δ¹∘δ⁰ = 0 on △"
}

///|
pub impl Syntax for CellSheaf with fn sign(_) {
  Sign("cellular", cat=Sheaf, home="cellular", theorems="T4-cell-1")
}

///|
pub impl Syntax for CellSheaf with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 層拉普拉斯在 0 階與 1 階的能量恆等式。
struct Laplacian {
  cell : CellSheaf
  x : Array[Double]
}

///|
pub fn Laplacian::Laplacian(
  cell : CellSheaf,
  x : Array[Double],
) -> Laplacian raise IllFormed {
  require(
    x.length() == 3,
    by="laplacian",
    "三角胞腔的餘鏈有 3 個分量",
  )
  { cell, x: x.copy(), }
}

///|
/// （0 階缺口, 1 階缺口）。
pub fn Laplacian::run(self : Laplacian) -> (Double, Double) {
  (lap_psd_residual0(self.cell, self.x), lap_psd_residual1(self.cell, self.x))
}

///|
pub impl Notation for Laplacian with fn notate(_, s) {
  s <+ "⟨x, Lx⟩ = ‖δx‖² + ‖δᵀx‖²"
}

///|
pub impl Syntax for Laplacian with fn sign(_) {
  Sign("laplacian", cat=Sheaf, home="laplacian", theorems="T4-lap-1")
}

///|
pub impl Syntax for Laplacian with fn judge(d) {
  let (deg0, deg1) = d.run()
  Verdict::within(deg0) & Verdict::within(deg1)
}

///|
fn masks(vs : Array[Vars]) -> Array[Int32] {
  vs.map(v => v.mask)
}

///|
/// 函式層在覆蓋上的切赫 H⁰。
struct Cech {
  cover : Array[Int32]
  n : Int32
}

///|
pub fn Cech::Cech(cover : Array[Vars], n~ : Int32) -> Cech raise IllFormed {
  let by = "cech"
  require(n >= 1 && n < 30, by~, "點數須在 1..29")
  let cover = masks(cover)
  require(cech_cover_ok(cover, n), by~, "開集族的聯集須恰為全空間")
  { cover, n, }
}

///|
/// dim H⁰。
pub fn Cech::run(self : Cech) -> Int32 {
  cech_h0_dim(self.cover, self.n)
}

///|
pub impl Notation for Cech with fn notate(d, s) {
  s <+ "Ȟ⁰(𝒰), |𝒰|=\{d.cover.length()}, |X|=\{d.n}"
}

///|
pub impl Syntax for Cech with fn sign(_) {
  Sign("cech", cat=Sheaf, home="cech", theorems="T4-cech-1..2")
}

///|
/// 函式層是鬆弛層：對任意覆蓋皆有 dim H⁰ = |X|、H¹ = 0。
pub impl Syntax for Cech with fn judge(d) {
  Verdict::holds(d.run() == d.n) &
  Verdict::holds(cech_h1_dim(d.cover, d.n) == 0)
}

///|
/// 語境族是否有連結樹（沃羅比約夫：有則任意相容邊緣可黏合）。
struct Vorobev {
  contexts : Array[Int32]
}

///|
pub fn Vorobev::Vorobev(contexts : Array[Vars]) -> Vorobev raise IllFormed {
  require(
    contexts.length() >= 1 && contexts.length() <= 6,
    by="vorobev",
    "窮舉範圍為 1..6 個語境",
  )
  { contexts: masks(contexts), }
}

///|
pub fn Vorobev::run(self : Vorobev) -> Bool {
  has_join_tree(self.contexts)
}

///|
pub impl Notation for Vorobev with fn notate(d, s) {
  s <+ "∃ join tree over \{d.contexts.length()} contexts"
}

///|
pub impl Syntax for Vorobev with fn sign(_) {
  Sign("vorobev", cat=Sheaf, home="vorobev", theorems="T4-vorobev-1a")
}

///|
pub impl Syntax for Vorobev with fn judge(d) {
  Verdict::holds(d.run())
}

///|
/// 由語境邊緣以 IPFP 黏出最大熵聯合。
struct CiGlue {
  margs : Array[Kernel]
  over : Array[Int32]
  n : Int32
  sweeps : Int32
}

///|
/// 邊緣的支撐須彼此可實現：若某個有質量的邊緣格不屬任何聯合支撐點，
/// 就不存在具這些邊緣的聯合分佈，IPFP 也無法進行。
pub fn CiGlue::CiGlue(
  margs : Array[Law],
  over~ : Array[Vars],
  n~ : Int32,
  sweeps~ : Int32 = 50,
) -> CiGlue raise IllFormed {
  let by = "ci"
  require(n >= 1 && n <= 10, by~, "變數數須在 1..10")
  require(sweeps >= 1, by~, "掃描次數須 ≥ 1")
  require(
    margs.length() >= 1 && margs.length() == over.length(),
    by~,
    "每個語境恰有一個邊緣",
  )
  for i, v in over {
    require(
      (v.mask & space(n)) == v.mask,
      by~,
      "語境須落在變數範圍內",
    )
    require(
      margs[i].size() == @markov.mask_size(v.mask),
      by~,
      "邊緣須在其語境的狀態空間上",
    )
  }
  let over = masks(over)
  let margs = margs.map(m => m.kernel())
  let cell = (i : Int32, col : Int32) => {
    @markov.at(margs[i], 0, @markov.rank_of(col & over[i], over[i]))
  }
  let live = Array::makei(1 << n, col => col).filter(col => {
    Array::makei(over.length(), i => cell(i, col) > 0.0).all(ok => ok)
  })
  for i, m in margs {
    let hit = Array::make(m.cols, false)
    for col in live {
      hit[@markov.rank_of(col & over[i], over[i])] = true
    }
    for key, ok in hit {
      require(
        ok || @markov.at(m, 0, key) <= 0.0,
        by~,
        "邊緣的支撐互相矛盾（無聯合分佈）",
      )
    }
  }
  { margs, over, n, sweeps, }
}

///|
pub fn CiGlue::run(self : CiGlue) -> Kernel {
  ipfp(self.margs, self.over, self.n, self.sweeps)
}

///|
pub impl Notation for CiGlue with fn notate(d, s) {
  s <+ "IPFP(\{d.over.length()} margs → Δ(2^\{d.n})) ×\{d.sweeps}"
}

///|
pub impl Syntax for CiGlue with fn sign(_) {
  Sign("ci", cat=Sheaf, home="ci", theorems="T4-ci-1")
}

///|
pub impl Syntax for CiGlue with fn judge(d) {
  Verdict::within(ipfp_marginal_residual(d.run(), d.margs, d.over))
}

///|
/// star 在與 rival 同邊緣的分佈中熵不小於 rival。
struct MaxEnt {
  star : Kernel
  rival : Kernel
  over : Array[Int32]
}

///|
pub fn MaxEnt::MaxEnt(
  star : Law,
  rival~ : Law,
  over~ : Array[Vars],
) -> MaxEnt raise IllFormed {
  let by = "maxent"
  let size = star.size()
  require(rival.size() == size, by~, "兩分佈須在同一空間")
  require((size & (size - 1)) == 0, by~, "空間須為 {0,1}ⁿ")
  for v in over {
    require(
      (v.mask & (size - 1)) == v.mask,
      by~,
      "語境須落在變數範圍內",
    )
  }
  { star: star.kernel(), rival: rival.kernel(), over: masks(over), }
}

///|
pub fn MaxEnt::run(self : MaxEnt) -> Bool {
  maxent_witness(self.star, self.rival, self.over) &&
  maxent_entropy_order(self.star, self.rival)
}

///|
pub impl Notation for MaxEnt with fn notate(d, s) {
  s <+ "H(p*) ≥ H(q), 同 \{d.over.length()} 個邊緣"
}

///|
pub impl Syntax for MaxEnt with fn sign(_) {
  Sign("maxent", cat=Sheaf, home="ci", theorems="T4-maxent-1")
}

///|
pub impl Syntax for MaxEnt with fn judge(d) {
  Verdict::holds(d.run())
}

///|
/// 長度 n 的時間軸上，區間行為層的限制函子性。
struct Behaviour {
  n : Int32
}

///|
pub fn Behaviour::Behaviour(n : Int32) -> Behaviour raise IllFormed {
  require(
    n >= 6 && n < 30,
    by="behaviour",
    "檢驗用區間 [1,5] 需 6..29 個時刻",
  )
  { n, }
}

///|
pub fn Behaviour::run(self : Behaviour) -> Double {
  behaviour_functorial_residual(self.n)
}

///|
pub impl Notation for Behaviour with fn notate(d, s) {
  s <+ "B[1,5] → B[2,4] → B[3,3] on 0..<\{d.n}"
}

///|
pub impl Syntax for Behaviour with fn sign(_) {
  Sign("behaviour", cat=Sheaf, home="behaviour", theorems="T4-behav-1")
}

///|
pub impl Syntax for Behaviour with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 分塊稀疏 matvec：保留稠密來源，因此能驗證壓縮沒有漏塊。
struct BlockSparse {
  full : Array[Double]
  n : Int32
  block : Int32
}

///|
pub fn BlockSparse::BlockSparse(
  full : Array[Double],
  n~ : Int32,
  block~ : Int32,
) -> BlockSparse raise IllFormed {
  let by = "bsr"
  require(n >= 1 && full.length() == n * n, by~, "矩陣須為 n×n")
  require(block >= 1 && n % block == 0, by~, "塊大小須整除 n")
  { full: full.copy(), n, block, }
}

///|
pub fn BlockSparse::run(
  self : BlockSparse,
  x : Array[Double],
) -> Array[Double] raise IllFormed {
  require(x.length() == self.n, by="bsr", "向量長度須等於 n")
  bsr_matvec(Bsr(self.full, n=self.n, block=self.block), x)
}

///|
pub impl Notation for BlockSparse with fn notate(d, s) {
  s <+ "BSR(\{d.n}×\{d.n} / \{d.block})·x"
}

///|
pub impl Syntax for BlockSparse with fn sign(_) {
  Sign("bsr", cat=Sheaf, tier=Low, home="perf4", theorems="T4-pf-1")
}

///|
/// 逐標準基向量比對，故任何漏塊都會被抓到。
pub impl Syntax for BlockSparse with fn judge(d) {
  let mut out = Verdict::holds(true)
  for j in 0..<d.n {
    let e = Array::makei(d.n, i => if i == j { 1.0 } else { 0.0 })
    out = out & Verdict::within(bsr_residual(d.full, d.n, d.block, e))
  }
  out
}

///|
/// 線性 DAG 的增量更新：把節點 set.0 固定為 set.1，只重算其影響域。
struct Dirty {
  dag : Array[Array[Int32]]
  weight : Array[Array[Double]]
  bias : Array[Double]
  value : Array[Double]
  set : (Int32, Double)
}

///|
/// dag[v] 為前驅表，節點編號即拓撲序。
pub fn Dirty::Dirty(
  dag : Array[Array[Int32]],
  weight~ : Array[Array[Double]],
  bias~ : Array[Double],
  value~ : Array[Double],
  set~ : (Int32, Double),
) -> Dirty raise IllFormed {
  let by = "dirty"
  let n = dag.length()
  require(
    n >= 1 && weight.length() == n && bias.length() == n && value.length() == n,
    by~,
    "每個節點須有前驅表、權重、偏置與現值",
  )
  for v, preds in dag {
    require(
      preds.length() == weight[v].length(),
      by~,
      "每條入邊恰有一個權重",
    )
    require(
      preds.all(u => u >= 0 && u < v),
      by~,
      "前驅編號須小於節點（拓撲序）",
    )
  }
  require(set.0 >= 0 && set.0 < n, by~, "被改的節點須存在")
  {
    dag: dag.map(xs => xs.copy()),
    weight: weight.map(xs => xs.copy()),
    bias: bias.copy(),
    value: value.copy(),
    set,
  }
}

///|
/// 更新後的全部節點值。
pub fn Dirty::run(self : Dirty) -> Array[Double] {
  let value = self.value.copy()
  value[self.set.0] = self.set.1
  dirty_recompute(self.dag, self.weight, self.bias, value, self.set.0)
}

///|
pub impl Notation for Dirty with fn notate(d, s) {
  s <+ "v\{d.set.0} ← \{d.set.1}, |V|=\{d.dag.length()}"
}

///|
pub impl Syntax for Dirty with fn sign(_) {
  Sign("dirty", cat=Sheaf, tier=Low, home="perf4", theorems="T4-pf-2")
}

///|
/// 增量 = 全量（現值若非前向計算的結果，就不成立）。
pub impl Syntax for Dirty with fn judge(d) {
  Verdict::within(
    dirty_equivalence_residual(
      d.dag,
      d.weight,
      d.bias,
      d.value,
      d.set.0,
      d.set.1,
    ),
  )
}

///|
/// 零拷貝切片的窗口形狀；緩衝在 `run(view)` 才出現。
struct ZSlice {
  at : Int32
  len : Int32
}

///|
pub fn ZSlice::ZSlice(at~ : Int32, len~ : Int32) -> ZSlice raise IllFormed {
  require(at >= 0 && len >= 0, by="zview", "窗口須非負")
  { at, len, }
}

///|
/// 與來源視圖共享緩衝。
pub fn ZSlice::run(self : ZSlice, v : ZView) -> ZView raise IllFormed {
  require(self.at + self.len <= v.len, by="zview", "窗口超出視圖")
  zview_sub(v, self.at, self.len)
}

///|
pub impl Notation for ZSlice with fn notate(d, s) {
  s <+ "v[\{d.at}:+\{d.len}]"
}

///|
pub impl Syntax for ZSlice with fn sign(_) {
  Sign("zview", cat=Sheaf, tier=Low, home="perf4", theorems="T4-pf-3")
}

///|
/// 在探針視圖上：讀值對位、偏移相加，且改底層即時可見。
pub impl Syntax for ZSlice with fn judge(d) {
  let base = Array::makei(d.at + d.len + 1, i => i.to_double())
  let v = ZView(base, off=1, len=d.at + d.len)
  let sub = zview_sub(v, d.at, d.len)
  let read = zview_readslice_residual(sub)
  let hop = zview_compose_residual(v, d.at, d.len)
  let out = Verdict::within(read) & Verdict::within(hop)
  if d.len == 0 {
    return out
  }
  out &
  Verdict::holds(zview_alias_witness(sub, 0, -7.0) && base[d.at + 1] < 0.0)
}

///|
/// 弦化：加邊使每個長環有弦。
struct Chord {
  g : Graph
}

///|
pub fn Chord::Chord(g : Graph) -> Chord {
  { g, }
}

///|
pub fn Chord::run(self : Chord) -> Graph {
  triangulate(self.g)
}

///|
pub impl Notation for Chord with fn notate(d, s) {
  s <+ "G ⊆ chordal(G), |V|=\{d.g.n}"
}

///|
pub impl Syntax for Chord with fn sign(_) {
  Sign("chord", cat=Sheaf, home="chordal", theorems="T4-ch-1..2")
}

///|
/// 結果為弦圖，且只增邊。
pub impl Syntax for Chord with fn judge(d) {
  let (chordal, grows) = triangulation_witness(d.g)
  Verdict::holds(chordal && grows)
}

///|
/// 團樹。
struct JTree {
  g : Graph
}

///|
pub fn JTree::JTree(g : Graph) -> JTree raise IllFormed {
  require(g.n < 30, by="jtree", "袋以遮罩表示，頂點數須 < 30")
  { g, }
}

///|
/// （各袋的頂點遮罩, 父袋編號；根為 −1）。
pub fn JTree::run(self : JTree) -> (Array[Int32], Array[Int32]) {
  junction_tree(self.g)
}

///|
pub impl Notation for JTree with fn notate(d, s) {
  s <+ "jtree(G), |V|=\{d.g.n}"
}

///|
pub impl Syntax for JTree with fn sign(_) {
  Sign("jtree", cat=Sheaf, home="junction", theorems="T4-jt-1..4")
}

///|
/// running intersection：違規的（頂點, 袋對）數為 0。
pub impl Syntax for JTree with fn judge(d) {
  let (bags, parents) = d.run()
  Verdict::within(running_intersection_residual(bags, parents, d.g.n))
}

///|
/// α-非循環。
pub fn Hypergraph::run(self : Hypergraph) -> Bool {
  is_acyclic(self)
}

///|
pub impl Notation for Hypergraph with fn notate(h, s) {
  s <+ "H=(\{h.n}, \{h.edges.length()})"
}

///|
pub impl Syntax for Hypergraph with fn sign(_) {
  Sign("hyper", cat=Sheaf, home="hypergraph", theorems="T4-hg-1..4")
}

///|
pub impl Syntax for Hypergraph with fn judge(h) {
  Verdict::holds(h.run() && dual_involution_witness(h))
}

///|
/// 勢函數相乘並歸一的聯合分佈。
pub fn Cosheaf::run(self : Cosheaf) -> Kernel {
  glue_cosheaf(self)
}

///|
pub impl Notation for Cosheaf with fn notate(c, s) {
  s <+ "Z⁻¹·∏φₑ, \{c.h}"
}

///|
pub impl Syntax for Cosheaf with fn sign(_) {
  Sign("coglue", cat=Sheaf, home="cosheaf", theorems="T4-coh-1..3")
}

///|
/// 消去法與直接求和的分割函數相等。
pub impl Syntax for Cosheaf with fn judge(c) {
  Verdict::within(cosheaf_glue_residual(c))
}

///|
/// 部分張量的截面黏合：補全後限制回 rank 個模態。
struct NtfSection {
  s : Kernel
  rank : Int32
  fe : FreeEnergy
}

///|
pub fn NtfSection::NtfSection(
  s : Kernel,
  rank~ : Int32,
  fe~ : FreeEnergy = FreeEnergy::lossless(),
) -> NtfSection raise IllFormed {
  require(rank >= 0, by="ntf_section", "模態數須非負")
  { s: s.snapshot(), rank, fe, }
}

///|
/// （限制—黏合殘差, 容量增益）。
pub fn NtfSection::run(self : NtfSection) -> (Double, Double) {
  let { lambda, eps, .. } = self.fe
  let tau = self.fe.threshold()
  (
    ntf_section_restrict_residual(self.s, lambda, eps, tau, self.rank),
    ntf_section_capacity_gain(self.s, lambda, eps, tau),
  )
}

///|
pub impl Notation for NtfSection with fn notate(d, s) {
  s <+ "res(glue(\{d.s}))|\{d.rank}, \{d.fe}"
}

///|
pub impl Syntax for NtfSection with fn sign(_) {
  Sign("ntf_section", cat=Sheaf, home="ntf_section", theorems="T-ntf-sec-1..3")
}

///|
/// 限制—黏合律：須 λ = 0 且 rank 不小於觀測秩。
pub impl Syntax for NtfSection with fn judge(d) {
  Verdict::within(d.run().0)
}

///|
/// 主張成立的樣本，每種語法一個；`length()` 即語法種數。
pub fn gallery() -> Array[&Syntax] raise IllFormed {
  let v = [1.0, 2.0, 3.0, 0.0]
  let (all, low) = (Vars([0, 1, 2, 3]), Vars([0, 1, 2]))
  let (ab, bc, ca) = (Vars([0, 1]), Vars([1, 2]), Vars([0, 2]))
  let ones = [1.0, 1.0, 1.0]
  let cell = CellSheaf(
    alpha=ones,
    beta=ones,
    gamma=compatible_gamma(ones, ones),
  )
  let coin2 = Law::of([0.25, 0.25, 0.25, 0.25])
  // 奇偶分佈：成對邊緣皆均勻，熵比均勻分佈少 ln 2
  let parity = Law(parity_joint(true))
  let path = Hypergraph(n=3, [ab.mask, bc.mask])
  let low_rank = Kernel(rows=3, cols=4, (i, j) => {
    (i + 1).to_double() * (j + 1).to_double()
  })
  [
    v |> Restrict(from=all, to=low),
    subset_coverage(3),
    Descent(left=v, u=low, right=[0.0, 2.0, 3.0, 4.0], v=Vars([1, 2, 3])),
    v |> Germ(from=all, to=low),
    Sheafify(1.0, from=low, to=ab, n=3),
    [1.0, 2.0, 0.0, 0.0] |> Pullback(along=low, from=ab, to=Vars([0])),
    v |> Pushforward(along=low, from=all, to=low),
    cell,
    cell |> Laplacian([1.0, 0.5, -1.0]),
    [low, Vars([1, 2, 3])] |> Cech(n=4),
    Vorobev([ab, bc]),
    [coin2, coin2] |> CiGlue(over=[ab, bc], n=3),
    Law(@markov.uniform(8)) |> MaxEnt(rival=parity, over=[ab, bc, ca]),
    Behaviour(6),
    [
      1.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 4.0,
      0.0,
    ]
    |> BlockSparse(n=4, block=2),
    [[], [0], [1]]
    |> Dirty(
      weight=[[], [2.0], [2.0]],
      bias=[1.0, 0.5, 1.5],
      value=[1.0, 2.5, 6.5],
      set=(0, 2.0),
    ),
    ZSlice(at=1, len=2),
    Chord(Graph(n=4, [(0, 1), (1, 2), (2, 3), (3, 0)])),
    JTree(Graph(n=3, [(0, 1), (1, 2), (0, 2)])),
    path,
    Cosheaf(path, [
      Factor(mask=ab.mask, [1.0, 2.0, 3.0, 4.0]),
      Factor(mask=bc.mask, [0.5, 1.5, 2.5, 3.5]),
    ]),
    low_rank |> NtfSection(rank=1, fe=FreeEnergy(tau=1.0e-9)),
  ]
}
