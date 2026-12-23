///|
/// 範疇2 eDSL：23 種語法（17 種光學與底層 + 6 種神經張量；決策表見 docs/edsl.md §3）。
/// `CoendData`、`FiberLens`、`ExactBayes`、`ParamLens`、`FeedbackLoop` 本身就是
/// 領域型別，直接實作 `Syntax`。

///|
using @markov {
  type IllFormed,
  type Law,
  type Stoch,
  type Verdict,
  trait Notation,
  trait Syntax,
  require,
}

///|
/// 等變：f∘σ = τ∘f。
struct Action {
  f : Kernel
  source : Kernel
  target : Kernel
}

///|
pub fn Action::Action(
  f : Stoch,
  source~ : Stoch,
  target~ : Stoch,
) -> Action raise IllFormed {
  let by = "action"
  require(source.dom() == source.cod(), by~, "source 須為 X → X")
  require(target.dom() == target.cod(), by~, "target 須為 Y → Y")
  require(
    f.dom() == source.dom() && f.cod() == target.dom(),
    by~,
    "f 須為 X → Y",
  )
  { f: f.kernel(), source: source.kernel(), target: target.kernel(), }
}

///|
pub fn Action::run(self : Action) -> Double {
  action_hom_residual(self.source, self.target, self.f)
}

///|
pub impl Notation for Action with fn notate(d, s) {
  s <+ "(\{d.f}) ∘ σ = τ ∘ (\{d.f})"
}

///|
pub impl Syntax for Action with fn sign(_) {
  Sign("action", cat=Optics, home="action", theorems="T2-ac-1..2")
}

///|
pub impl Syntax for Action with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 重參數化 2-胞腔 cell : (P, from) ⇒ (Q, to)。
struct PDouble {
  cell : Kernel
  from : Param1
  to : Param1
}

///|
pub fn PDouble::PDouble(
  cell~ : Stoch,
  from~ : Param1,
  to~ : Param1,
) -> PDouble raise IllFormed {
  let by = "pdouble"
  require(from.x == to.x && from.y == to.y, by~, "兩態射須同 X → Y")
  require(
    cell.dom() == from.p && cell.cod() == to.p,
    by~,
    "2-胞腔須為 P → Q",
  )
  { cell: cell.kernel(), from, to, }
}

///|
pub fn PDouble::run(self : PDouble) -> Double {
  repar2_residual(self.cell, self.from, self.to)
}

///|
pub impl Notation for PDouble with fn notate(d, s) {
  s <+ "v(\{d.cell}) : (\{d.from.f}) ⇒ (\{d.to.f})"
}

///|
pub impl Syntax for PDouble with fn sign(_) {
  Sign("pdouble", cat=Optics, home="pdouble", theorems="T2-pd-1..3")
}

///|
pub impl Syntax for PDouble with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 以置換 u 重參數化恆等態射，狀態空間大小為 state。
struct Repar2 {
  u : Kernel
  state : Int32
}

///|
pub fn Repar2::Repar2(u : Stoch, state~ : Int32) -> Repar2 raise IllFormed {
  let u = u.kernel()
  require(@markov.is_stochastic_iso(u), by="repar2", "u 須為置換")
  require(state >= 1, by="repar2", "狀態空間非空")
  { u, state, }
}

///|
pub fn Repar2::run(self : Repar2) -> Param1 {
  Param1(@markov.tensor(@markov.idn(self.state), self.u), p=self.u.rows)
}

///|
pub impl Notation for Repar2 with fn notate(d, s) {
  s <+ "id\{d.state} ⊗ u(\{d.u})"
}

///|
pub impl Syntax for Repar2 with fn sign(_) {
  Sign("repar2", cat=Optics, home="pdouble", theorems="T2-pd-2")
}

///|
pub impl Syntax for Repar2 with fn judge(d) {
  Verdict::holds(@markov.is_stochastic_iso(d.run().f))
}

///|
/// 光學鏈：`Optic(l1).then(l2)` 只串接，`run` 才合成透鏡。
struct Optic {
  stages : Array[@markov.Lens]
}

///|
pub fn Optic::Optic(l : @markov.Lens) -> Optic raise IllFormed {
  require(
    @markov.is_deterministic(l.get),
    by="optic",
    "get 須確定（值級合成才良定義）",
  )
  { stages: [l], }
}

///|
/// 接上下一段；焦點與下一段的來源須同型，因此可能被拒。
pub fn Optic::then(self : Optic, next : @markov.Lens) -> Optic raise IllFormed {
  let one = Optic(next)
  let tail = self.stages[self.stages.length() - 1]
  require(tail.a == next.s, by="optic", "前段焦點須等於後段來源")
  { stages: [..self.stages, ..one.stages], }
}

///|
pub fn Optic::run(self : Optic) -> @markov.Lens {
  let mut out = self.stages[0]
  for i in 1..<self.stages.length() {
    out = comp_lens(out, self.stages[i])
  }
  out
}

///|
pub impl Notation for Optic with fn notate(d, s) {
  for i, l in d.stages {
    if i > 0 {
      s <+ " ⨟ "
    }
    s <+ "\{l}"
  }
}

///|
pub impl Syntax for Optic with fn sign(_) {
  Sign("optic", cat=Optics, home="optic", theorems="T2-op-1..3")
}

///|
pub impl Syntax for Optic with fn judge(d) {
  Verdict::within(lens_law_max(d.run()))
}

///|
/// 餘端的類數。
pub fn CoendData::run(self : CoendData) -> Int32 {
  @markov.class_count(coend_classes(self))
}

///|
pub impl Notation for CoendData with fn notate(d, s) {
  s <+ "∫ᶜ P(c,c), |P|=[\{d.pts}]"
}

///|
pub impl Syntax for CoendData with fn sign(_) {
  Sign("coend", cat=Optics, home="coend", theorems="T2-co-1..3")
}

///|
/// 商映射在每個生成關係上恆定，且類號恰為 0..k-1。
pub impl Syntax for CoendData with fn judge(d) {
  let cls = coend_classes(d)
  let k = d.run()
  Verdict::holds(
    d.edges.all(e => cls[e.0] == cls[e.1]) &&
    Array::makei(k, i => cls.contains(i)).all(b => b),
  )
}

///|
/// 殘差（記住先驗的態射）：後驗加權平均復原先驗。
struct Residual {
  ctx : Ctx
}

///|
pub fn Residual::Residual(f : Stoch, prior~ : Law) -> Residual raise IllFormed {
  require(
    prior.size() == f.dom(),
    by="residual",
    "先驗須在 f 的定義域上",
  )
  { ctx: Ctx(f.kernel(), prior=prior.kernel()), }
}

///|
pub fn Residual::run(self : Residual) -> Double {
  total_probability_residual(self.ctx)
}

///|
pub impl Notation for Residual with fn notate(d, s) {
  s <+ "Σ_y ν(y)·post_y = μ, f : \{d.ctx.f}"
}

///|
pub impl Syntax for Residual with fn sign(_) {
  Sign("residual", cat=Optics, home="residual", theorems="T2-rs-1..2")
}

///|
pub impl Syntax for Residual with fn judge(d) {
  Verdict::within(d.run()) & Verdict::within(bayes_identity_residual(d.ctx))
}

///|
/// 田原強度的自然性：沿 D 作用、基底 X、以 g : Y → Y′ 檢驗。
struct Tambara {
  g : Kernel
  along : Int32
  base : Int32
}

///|
pub fn Tambara::Tambara(
  g : Stoch,
  along~ : Int32,
  base~ : Int32,
) -> Tambara raise IllFormed {
  require(along >= 1 && base >= 1, by="tambara", "作用對象與基底非空")
  { g: g.kernel(), along, base, }
}

///|
pub fn Tambara::run(self : Tambara) -> Double {
  tambara_natural_residual(self.along, self.base, self.g.rows, self.g)
}

///|
pub impl Notation for Tambara with fn notate(d, s) {
  s <+
    "ζ_\{d.along} : (\{d.base}·Y)·\{d.along} ≅ (\{d.base}·\{d.along})·Y"
}

///|
pub impl Syntax for Tambara with fn sign(_) {
  Sign("tambara", cat=Optics, home="tambara", theorems="T2-tm-1..2")
}

///|
pub impl Syntax for Tambara with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 逐纖維透鏡律的最大殘差。
pub fn FiberLens::run(self : FiberLens) -> Double {
  fiber_lens_residual(self)
}

///|
pub impl Notation for FiberLens with fn notate(d, s) {
  s <+ "{lᵢ : [\{d.s}] ⇆ [\{d.a}]}"
}

///|
pub impl Syntax for FiberLens with fn sign(_) {
  Sign("six", cat=Optics, home="six", theorems="T2-sx-1..2")
}

///|
pub impl Syntax for FiberLens with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 格羅滕迪克構造：纖維透鏡族的總空間透鏡。
struct Groth {
  fl : FiberLens
}

///|
pub fn Groth::Groth(fl : FiberLens) -> Groth {
  { fl, }
}

///|
pub fn Groth::run(self : Groth) -> @markov.Lens {
  groth_total(self.fl)
}

///|
pub impl Notation for Groth with fn notate(d, s) {
  s <+ "∫ \{d.fl}"
}

///|
pub impl Syntax for Groth with fn sign(_) {
  Sign("groth", cat=Optics, home="groth", theorems="T2-gr-1..3")
}

///|
pub impl Syntax for Groth with fn judge(d) {
  Verdict::within(lens_law_max(d.run()))
}

///|
/// 精確貝氏透鏡的 GetPut 殘差。
pub fn ExactBayes::run(self : ExactBayes) -> Double {
  ex_getput_residual(self)
}

///|
pub impl Notation for ExactBayes with fn notate(d, s) {
  s <+ "exact(μ : \{d.mu}, o : \{d.o})"
}

///|
pub impl Syntax for ExactBayes with fn sign(_) {
  Sign("blex", cat=Optics, home="blex", theorems="T2-ex-1..2")
}

///|
pub impl Syntax for ExactBayes with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 變分缺口：觀測 obs 下，猜測 guess 的 ELBO 距證據多遠。
struct Elbo {
  mu : Kernel
  o : Kernel
  obs : Int32
  q : Kernel
}

///|
pub fn Elbo::Elbo(
  prior~ : Law,
  likelihood~ : Stoch,
  obs~ : Int32,
  guess~ : Law,
) -> Elbo raise IllFormed {
  let by = "bvar"
  require(
    prior.size() == likelihood.dom() && guess.size() == likelihood.dom(),
    by~,
    "先驗與猜測須在隱狀態上",
  )
  require(obs >= 0 && obs < likelihood.cod(), by~, "觀測須在值域內")
  let (mu, o) = (prior.kernel(), likelihood.kernel())
  let mut evidence = 0.0
  for x in 0..<mu.cols {
    evidence = evidence + at(mu, 0, x) * at(o, x, obs)
  }
  require(evidence > 0.0, by~, "觀測的證據須為正")
  { mu, o, obs, q: guess.kernel(), }
}

///|
pub fn Elbo::run(self : Elbo) -> Double {
  elbo_gap(self.mu, self.o, self.obs, self.q)
}

///|
pub impl Notation for Elbo with fn notate(d, s) {
  s <+ "ln p(y=\{d.obs}) − ELBO(q)"
}

///|
pub impl Syntax for Elbo with fn sign(_) {
  Sign("bvar", cat=Optics, home="bvar", theorems="T2-vb-1..4")
}

///|
/// 缺口 = KL(q‖post)。
pub impl Syntax for Elbo with fn judge(d) {
  Verdict::within((d.run() - kl_q_post(d.mu, d.o, d.obs, d.q)).abs())
}

///|
/// 參數化光學三律的最大殘差。
pub fn ParamLens::run(self : ParamLens) -> Double {
  popt_law_max(self)
}

///|
pub impl Notation for ParamLens with fn notate(l, s) {
  s <+ "lens_P(|S|=\{l.s}, |A|=\{l.a}, |P|=\{l.p})"
}

///|
pub impl Syntax for ParamLens with fn sign(_) {
  Sign("popt", cat=Optics, home="popt", theorems="T2-po-1..2")
}

///|
pub impl Syntax for ParamLens with fn judge(l) {
  Verdict::within(l.run())
}

///|
/// 反饋迴路橋恆等式的殘差。
pub fn FeedbackLoop::run(self : FeedbackLoop) -> Double {
  (fb_bridge_lhs(self) - fb_bridge_rhs(self)).abs()
}

///|
pub impl Notation for FeedbackLoop with fn notate(l, s) {
  s <+ "E_ν KL(post_y‖q), \{l.d}"
}

///|
pub impl Syntax for FeedbackLoop with fn sign(_) {
  Sign("fb", cat=Optics, home="fb", theorems="T2-fb-1..4")
}

///|
pub impl Syntax for FeedbackLoop with fn judge(l) {
  Verdict::within(l.run())
}

///|
/// 兩個動態透鏡在深度 depth 內的軌跡比對。
struct Dyn {
  l : DynLens
  against : DynLens
  depth : Int32
}

///|
pub fn Dyn::Dyn(
  l : DynLens,
  against~ : DynLens,
  depth~ : Int32 = 1,
) -> Dyn raise IllFormed {
  let by = "dyn"
  require(
    l.x == against.x && l.y == against.y && l.xp == against.xp,
    by~,
    "兩系統須同型",
  )
  require(depth >= 0, by~, "深度須 ≥ 0")
  { l, against, depth, }
}

///|
/// 雙模擬狀態對中，軌跡不一致的次數。
pub fn Dyn::run(self : Dyn) -> Double {
  dyn_trace_residual(self.l, self.against, self.depth)
}

///|
pub impl Notation for Dyn with fn notate(d, s) {
  s <+ "l ~ g @ depth \{d.depth}, l : \{d.l.o}"
}

///|
pub impl Syntax for Dyn with fn sign(_) {
  Sign("dyn", cat=Optics, home="dynamic", theorems="T2-dy-1..4")
}

///|
pub impl Syntax for Dyn with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 快取行走訪：位址序列、每行元素數、LRU 窗口。
struct CacheLine {
  trace : Array[Double]
  lines : Int32
  window : Int32
}

///|
pub fn CacheLine::CacheLine(
  trace : Array[Double],
  lines~ : Int32,
  window~ : Int32 = 1,
) -> CacheLine raise IllFormed {
  let by = "cl"
  require(trace.length() >= 1, by~, "走訪序列非空")
  require(lines >= 1 && window >= 1, by~, "行大小與窗口須 ≥ 1")
  { trace: trace.copy(), lines, window, }
}

///|
/// （命中率, 未命中率）。
pub fn CacheLine::run(self : CacheLine) -> (Double, Double) {
  cl_stats(self.trace, self.lines, self.window)
}

///|
pub impl Notation for CacheLine with fn notate(d, s) {
  s <+ "walk(\{d.trace.length()}) / line \{d.lines} × LRU \{d.window}"
}

///|
pub impl Syntax for CacheLine with fn sign(_) {
  Sign("cl", cat=Optics, tier=Low, home="perf", theorems="T2-pf-1")
}

///|
pub impl Syntax for CacheLine with fn judge(d) {
  let (hit, miss) = d.run()
  Verdict::holds(hit >= 0.0 && miss >= 0.0) &
  Verdict::within((hit + miss - 1.0).abs())
}

///|
/// 分段搬運的形狀；來源與暫存在 `run` 才出現。
struct Dma {
  off : Int32
  len : Int32
  stage : Int32
}

///|
pub fn Dma::Dma(
  off~ : Int32 = 0,
  len~ : Int32,
  stage~ : Int32,
) -> Dma raise IllFormed {
  require(off >= 0 && len >= 0, by="dma", "搬運範圍須非負")
  require(stage >= 1, by="dma", "分段長度須 ≥ 1")
  { off, len, stage, }
}

///|
pub fn Dma::run(
  self : Dma,
  src : Array[Double],
  staging~ : Array[Double],
) -> Array[Double] raise IllFormed {
  require(self.off + self.len <= src.length(), by="dma", "範圍超出來源")
  require(staging.length() >= self.stage, by="dma", "暫存短於分段長度")
  dma_stage(src, self.off, self.len, staging, self.stage)
}

///|
pub impl Notation for Dma with fn notate(d, s) {
  s <+ "src[\{d.off}:+\{d.len}] ⇢ staging \{d.stage}"
}

///|
pub impl Syntax for Dma with fn sign(_) {
  Sign("dma", cat=Optics, tier=Low, home="perf", theorems="T2-pf-2")
}

///|
/// 在探針來源上與直接複製逐元素相等。
pub impl Syntax for Dma with fn judge(d) {
  let src = Array::makei(d.off + d.len, i => i.to_double())
  let staging = Array::make(d.stage, -1.0)
  let out = dma_stage(src, d.off, d.len, staging, d.stage)
  Verdict::holds(out == src[d.off:].to_owned())
}

///|
/// 雙緩衝的規格；每次 `run` 給出一組獨立緩衝。
struct DoubleBuffer {
  n : Int32
}

///|
pub fn DoubleBuffer::DoubleBuffer(n : Int32) -> DoubleBuffer raise IllFormed {
  require(n >= 1, by="db", "緩衝非空")
  { n, }
}

///|
pub fn DoubleBuffer::run(self : DoubleBuffer) -> DblBuf {
  DblBuf(self.n)
}

///|
pub impl Notation for DoubleBuffer with fn notate(d, s) {
  s <+ "front ⇄ back [\{d.n}]"
}

///|
pub impl Syntax for DoubleBuffer with fn sign(_) {
  Sign("db", cat=Optics, tier=Low, home="perf", theorems="T2-pf-3")
}

///|
/// 交換只換指標：兩側緩衝互換身分，內容不搬。
pub impl Syntax for DoubleBuffer with fn judge(d) {
  let b = d.run()
  let (front, back) = (b.front, b.back)
  swap_buf(b)
  Verdict::holds(physical_equal(b.back, front) && physical_equal(b.front, back))
}

///|
/// 一個語法樣本所需的全部主張都成立的 `gallery`；`length()` 即語法種數。
pub fn gallery() -> Array[&Syntax] raise IllFormed {
  let mu = Law::of([0.2, 0.5, 0.3])
  let guess = Law::of([0.6, 0.2, 0.2])
  let obs = Stoch(@markov.random_kernel(3, 2, 392))
  let f = Stoch(@markov.random_kernel(3, 4, 391))
  let eye = n => Stoch(@markov.idn(n))
  let proj = @markov.projection_lens(2, 3)
  let small = @markov.projection_lens(2, 1)
  let fl = FiberLens([small, small])
  let exact = ExactBayes(prior=mu.kernel(), likelihood=obs.kernel())
  let pid = param1_id(2, 2)
  let swap = Stoch(@markov.Kernel::det([1, 0], cod=2))
  // 參數化投影透鏡：S×P 編碼 s·2+p，get 取 s，put 覆寫 s、保留 p
  let carrying = ParamLens(
    p=2,
    get=@markov.Kernel::det([0, 0, 1, 1], cod=2),
    put=@markov.Kernel::det([0, 2, 1, 3, 0, 2, 1, 3], cod=4),
  )
  let sys = DynLens(
    get=@markov.Kernel::det([0, 1, 0, 1], cod=2),
    put=@markov.Kernel::det([0, 1, 0, 1, 2, 3, 2, 3], cod=4),
    step=@markov.idn(4),
  )
  let k = @markov.random_kernel(4, 4, 611)
  let (_, q) = ntf_project_store(k, 2)
  [
    f |> Action(source=eye(3), target=eye(4)),
    PDouble(cell=eye(2), from=pid, to=pid),
    swap |> Repar2(state=2),
    Optic(proj).then(small),
    CoendData(n=2, pts=[2, 1], edges=[(0, 2)]),
    f |> Residual(prior=mu),
    Stoch(@markov.random_kernel(2, 3, 393)) |> Tambara(along=2, base=3),
    fl,
    Groth(fl),
    exact,
    Elbo(prior=mu, likelihood=obs, obs=0, guess~),
    carrying,
    FeedbackLoop(exact, guess=guess.kernel()),
    sys |> Dyn(against=sys, depth=3),
    [0.0, 8.0, 16.0, 24.0] |> CacheLine(lines=2, window=2),
    Dma(off=1, len=6, stage=4),
    DoubleBuffer(3),
    k |> NtfLens(read=q),
    NtfFill(k),
    k |> NtfProject(rank=2),
    k |> NtfPack(onto=q),
    k |> NtfTail(fe=FreeEnergy(delta=0.05)),
    NtfFill(k).run() |> NtfTcore(x=[1.0, 0.0, 0.0, 0.0], y=[0.0, 1.0, 0.0, 0.0]),
  ]
}
