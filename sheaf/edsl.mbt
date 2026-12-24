///|
/// 範疇4 eDSL（決策表見 docs/edsl.md §3；底層語法在 `edsl_low/`）。
/// `Site`、`CellSheaf`、`Hypergraph`、`Cosheaf` 本身就是領域型別，直接實作 `Syntax`。
/// 開集一律是 `Vars`（點的集合）；截面是在全空間上取值、開集外為 0 的陣列。

///|
using @markov {
  type IllFormed,
  type Kernel,
  type Law,
  type Potential,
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
/// 截面沿 to ⊆ from 的限制。
struct Restrict {
  v : Array[Double]
  from : Vars
  to : Vars
  res : Array[Double]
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
  let vs = v.copy()
  { v: vs, from, to, res: fn_restrict(vs, from.mask, to.mask), }
}

///|
pub fn Restrict::run(self : Restrict) -> Array[Double] {
  self.res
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
  let mut out = Verdict::within(tab_gap(fn_restrict(once, v, v), once))
  for x in d.to.items() {
    let w = v ^ (1 << x)
    let direct = fn_restrict(d.v, u, w)
    out = out & Verdict::within(tab_gap(fn_restrict(once, v, w), direct))
  }
  out
}

///|
/// 景的三條公理 (J1)(J2)(J3)。
pub fn Site::run(self : Site) -> Bool {
  self.res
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
  res : (Array[Double], Bool)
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
  let ls = left.copy()
  let rs = right.copy()
  { left: ls, u, right: rs, v, res: fn_glue(ls, u.mask, rs, v.mask), }
}

///|
/// （黏合結果, 交集上是否相容）。
pub fn Descent::run(self : Descent) -> (Array[Double], Bool) {
  self.res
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
  res : Double
}

///|
pub fn Germ::Germ(
  v : Array[Double],
  from~ : Vars,
  to~ : Vars,
) -> Germ raise IllFormed {
  require_section(v, [from], by="germ")
  require(to.within(from), by="germ", "須 V ⊆ U")
  let d : Germ = { v: v.copy(), from, to, res: 0.0, }
  { ..d, res: germ_restrict_residual(d.v, d.from.mask, d.to.mask), }
}

///|
pub fn Germ::run(self : Germ) -> Double {
  self.res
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
  res : Double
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
  let d : Sheafify = { c, from, to, n, res: 0.0, }
  { ..d, res: sheafify_unit_natural(d.c, d.from.mask, d.to.mask, d.n), }
}

///|
pub fn Sheafify::run(self : Sheafify) -> Double {
  self.res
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
  res : Double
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
  let d : Pullback = { s: s.copy(), along, from, to, res: 0.0, }
  {
    ..d,
    res: pullback_natural_residual(d.s, d.along.mask, d.from.mask, d.to.mask),
  }
}

///|
pub fn Pullback::run(self : Pullback) -> Double {
  self.res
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
  res : Double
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
  let d : Pushforward = { s: s.copy(), along, from, to, res: 0.0, }
  {
    ..d,
    res: unit_natural_residual(d.s, d.along.mask, d.from.mask, d.to.mask),
  }
}

///|
pub fn Pushforward::run(self : Pushforward) -> Double {
  self.res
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
  self.res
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
  res : (Double, Double)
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
  let d : Laplacian = { cell, x: x.copy(), res: (0.0, 0.0), }
  {
    ..d,
    res: (lap_psd_residual0(d.cell, d.x), lap_psd_residual1(d.cell, d.x)),
  }
}

///|
/// （0 階缺口, 1 階缺口）。
pub fn Laplacian::run(self : Laplacian) -> (Double, Double) {
  self.res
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
  res : Int32
}

///|
pub fn Cech::Cech(cover : Array[Vars], n~ : Int32) -> Cech raise IllFormed {
  let by = "cech"
  require(n >= 1 && n < 30, by~, "點數須在 1..29")
  let cover = masks(cover)
  require(cech_cover_ok(cover, n), by~, "開集族的聯集須恰為全空間")
  { cover, n, res: cech_h0_dim(cover, n), }
}

///|
/// dim H⁰。
pub fn Cech::run(self : Cech) -> Int32 {
  self.res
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
/// 語境族是否有連結樹（沃羅比約夫：有則任意兩兩相容的邊緣可黏合）。
struct Vorobev {
  contexts : Array[Int32]
  res : Bool
}

///|
pub fn Vorobev::Vorobev(contexts : Array[Vars]) -> Vorobev raise IllFormed {
  require(contexts.length() >= 1, by="vorobev", "至少一個語境")
  let ms = masks(contexts)
  {
    contexts: ms,
    res: @markov.join_tree(ms.map(@markov.mask_bits)) is Some(_),
  }
}

///|
pub fn Vorobev::run(self : Vorobev) -> Bool {
  self.res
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
/// 語境與其上的邊緣分佈 → 勢表；檢查一一對應與狀態空間大小。
fn context_tables(
  margs : Array[Law],
  over : Array[Vars],
  by : String,
) -> Array[Potential] raise IllFormed {
  require(
    margs.length() >= 1 && margs.length() == over.length(),
    by~,
    "每個語境恰有一個邊緣",
  )
  for i, v in over {
    require(
      margs[i].size() == @markov.mask_size(v.mask),
      by~,
      "邊緣須在其語境的狀態空間上",
    )
  }
  margs.mapi((i, m) => {
    let k = m.kernel()
    Potential::of_mask(
      over[i].mask,
      Array::makei(k.cols, c => @markov.at(k, 0, c)),
    )
  })
}

///|
/// 語境邊緣是否來自同一個聯合分佈；否則指出極小的矛盾語境集。
struct Contexts {
  tables : Array[Potential]
  res : Array[Int32]?
}

///|
pub fn Contexts::Contexts(
  margs : Array[Law],
  over~ : Array[Vars],
) -> Contexts raise IllFormed {
  let ts = context_tables(margs, over, "contexts")
  { tables: ts, res: conflict_contexts(ts), }
}

///|
/// 極小的不相容語境編號；`None` 表示聯合存在。
pub fn Contexts::run(self : Contexts) -> Array[Int32]? {
  self.res
}

///|
pub impl Notation for Contexts with fn notate(d, s) {
  s <+ "∃p ∀C : p|_C = μ_C, \{d.tables.length()} contexts"
}

///|
pub impl Syntax for Contexts with fn sign(_) {
  Sign("contexts", cat=Sheaf, home="vorobev", theorems="T4-vorobev-2..4")
}

///|
pub impl Syntax for Contexts with fn judge(d) {
  Verdict::holds(d.run() is None)
}

///|
/// 精度加權層擴散：由初值流到離它最近的能量極小點。
struct Diffuse {
  sheaf : GraphSheaf
  from : Array[Double]
  res : Array[Double]
}

///|
pub fn Diffuse::Diffuse(
  dims : Array[Int32],
  links~ : Array[Link],
  from~ : Array[Double],
) -> Diffuse raise IllFormed {
  let by = "diffuse"
  let n = dims.length()
  require(dims.all(d => d >= 1), by~, "莖維數須 ≥ 1")
  require(
    links.all(e => {
      e.u < n &&
      e.v < n &&
      e.fu.cols == dims[e.u] &&
      (e.v < 0 || e.fv.cols == dims[e.v])
    }),
    by~,
    "限制映射須接在兩端的莖上",
  )
  require(
    from.length() == dims.fold(init=0, (a, b) => a + b),
    by~,
    "初值須涵蓋每個莖",
  )
  let sh = GraphSheaf(dims, links)
  let fs = from.copy()
  { sheaf: sh, from: fs, res: sh.settle(fs), }
}

///|
/// 極限截面。
pub fn Diffuse::run(self : Diffuse) -> Array[Double] {
  self.res
}

///|
pub impl Notation for Diffuse with fn notate(d, s) {
  s <+ "ẋ = −δᵀΓ(δx − b), \{d.sheaf.links.length()} links"
}

///|
pub impl Syntax for Diffuse with fn sign(_) {
  Sign("diffuse", cat=Sheaf, home="diffusion", theorems="T4-dif-1..5")
}

///|
/// 極限處梯度為零，且單位步長的能量收支平衡。
pub impl Syntax for Diffuse with fn judge(d) {
  let rest = d.sheaf.gradient(d.run())
  Verdict::within(tab_gap(rest, rest.map(_ => 0.0))) &
  Verdict::within(d.sheaf.dissipation_residual(d.from, 1.0))
}

///|
/// 由語境邊緣以 IPFP 黏出最大熵聯合。
struct CiGlue {
  margs : Array[Potential]
  n : Int32
  sweeps : Int32
  res : Gibbs
}

///|
/// 沒有任何聯合分佈具這些邊緣時（T4-vorobev-2 完整判定）拒絕建構。
pub fn CiGlue::CiGlue(
  margs : Array[Law],
  over~ : Array[Vars],
  n~ : Int32,
  sweeps~ : Int32 = 50,
) -> CiGlue raise IllFormed {
  let by = "ci"
  require(n >= 1 && n <= 30, by~, "變數數須在 1..30")
  require(sweeps >= 1, by~, "掃描次數須 ≥ 1")
  require(
    over.all(v => v.mask >> n == 0),
    by~,
    "語境須落在變數範圍內",
  )
  let margs = context_tables(margs, over, by)
  require(
    glue_marginals(margs) is Joint(_),
    by~,
    "邊緣互相矛盾（無聯合分佈）",
  )
  { margs, n, sweeps, res: ipfp(margs, n~, sweeps~), }
}

///|
/// 最大熵聯合的因式形式。
pub fn CiGlue::run(self : CiGlue) -> Gibbs {
  self.res
}

///|
pub impl Notation for CiGlue with fn notate(d, s) {
  s <+ "IPFP(\{d.margs.length()} margs → Δ(2^\{d.n})) ×\{d.sweeps}"
}

///|
pub impl Syntax for CiGlue with fn sign(_) {
  Sign("ci", cat=Sheaf, home="ci", theorems="T4-ci-1..2")
}

///|
pub impl Syntax for CiGlue with fn judge(d) {
  Verdict::within(ipfp_marginal_residual(d.run(), d.margs))
}

///|
/// star 在與 rival 同邊緣的分佈中熵不小於 rival。
struct MaxEnt {
  star : Kernel
  rival : Kernel
  over : Array[Int32]
  res : Bool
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
  let d : MaxEnt = {
    star: star.kernel(),
    rival: rival.kernel(),
    over: masks(over),
    res: false,
  }
  {
    ..d,
    res: maxent_witness(d.star, d.rival, d.over) &&
    maxent_entropy_order(d.star, d.rival),
  }
}

///|
pub fn MaxEnt::run(self : MaxEnt) -> Bool {
  self.res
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
  res : Double
}

///|
pub fn Behaviour::Behaviour(n : Int32) -> Behaviour raise IllFormed {
  require(
    n >= 6 && n < 30,
    by="behaviour",
    "檢驗用區間 [1,5] 需 6..29 個時刻",
  )
  { n, res: behaviour_functorial_residual(n), }
}

///|
pub fn Behaviour::run(self : Behaviour) -> Double {
  self.res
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
/// 弦化：加邊使每個長環有弦。
struct Chord {
  g : Graph
  res : Graph
}

///|
pub fn Chord::Chord(g : Graph) -> Chord {
  { g, res: triangulate(g), }
}

///|
pub fn Chord::run(self : Chord) -> Graph {
  self.res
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
  res : (Array[Int32], Array[Int32])
}

///|
pub fn JTree::JTree(g : Graph) -> JTree raise IllFormed {
  require(g.n < 30, by="jtree", "袋以遮罩表示，頂點數須 < 30")
  { g, res: junction_tree(g), }
}

///|
/// （各袋的頂點遮罩, 父袋編號；根為 −1）。
pub fn JTree::run(self : JTree) -> (Array[Int32], Array[Int32]) {
  self.res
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
  self.res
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
/// 小模型於建構時預計算（查表）；逾枚舉規模上限者於此動態計算。
pub fn Cosheaf::run(self : Cosheaf) -> Kernel {
  match self.res {
    Some(k) => k
    None => glue_cosheaf(self)
  }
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
  res : (Double, Double)
}

///|
pub fn NtfSection::NtfSection(
  s : Kernel,
  rank~ : Int32,
  fe~ : FreeEnergy = FreeEnergy::lossless(),
) -> NtfSection raise IllFormed {
  require(rank >= 0, by="ntf_section", "模態數須非負")
  let ss = s.snapshot()
  {
    s: ss,
    rank,
    fe,
    res: (
      ntf_section_restrict_residual(ss, fe.lambda, fe.eps, fe.threshold(), rank),
      ntf_section_capacity_gain(ss, fe.lambda, fe.eps, fe.threshold()),
    ),
  }
}

///|
/// （限制—黏合殘差, 容量增益）。
pub fn NtfSection::run(self : NtfSection) -> (Double, Double) {
  self.res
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
    [1, 1]
    |> Diffuse(
      links=[
        Link(0, @markov.idn(1), 1, @markov.idn(1), prec=[4.0]),
        Link::pin(0, [1.0], prec=[1.0]),
        Link::pin(1, [3.0], prec=[1.0]),
      ],
      from=[0.0, 0.0],
    ),
    [coin2, coin2, coin2] |> Contexts(over=[ab, bc, ca]),
    [coin2, coin2] |> CiGlue(over=[ab, bc], n=3),
    Law(@markov.uniform(8)) |> MaxEnt(rival=parity, over=[ab, bc, ca]),
    Behaviour(6),
    Chord(Graph(n=4, [(0, 1), (1, 2), (2, 3), (3, 0)])),
    JTree(Graph(n=3, [(0, 1), (1, 2), (0, 2)])),
    path,
    Cosheaf(path, [
      Potential::of_mask(ab.mask, [1.0, 2.0, 3.0, 4.0]),
      Potential::of_mask(bc.mask, [0.5, 1.5, 2.5, 3.5]),
    ]),
    low_rank |> NtfSection(rank=1, fe=FreeEnergy(tau=1.0e-9)),
  ]
}
