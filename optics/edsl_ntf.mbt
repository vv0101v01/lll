///|
/// 範疇2 · 神經張量融合語法（4 種）與其自由能參數。

///|
/// 自由能參數的合法域。預設為無收縮、無截斷的無損設定。
#derive(Eq, Debug)
pub struct FreeEnergy {
  lambda : Double // 溫度 λ ≥ 0；0 = 無收縮
  eps : Double // 正則 ε > 0
  tau : Double? // 觀測門檻；`None` = 停用補全
  delta : Double // 尾能量容許比 δ ≥ 0；0 = 不截斷
}

///|
pub fn FreeEnergy::FreeEnergy(
  lambda~ : Double = 0.0,
  eps~ : Double = 1.0e-3,
  tau? : Double,
  delta~ : Double = 0.0,
) -> FreeEnergy raise IllFormed {
  let by = "FreeEnergy"
  require(lambda >= 0.0, by~, "λ 須 ≥ 0")
  require(eps > 0.0, by~, "ε 須 > 0")
  require(delta >= 0.0, by~, "δ 須 ≥ 0")
  if tau is Some(t) {
    require(t >= 0.0, by~, "τ 須 ≥ 0（省略即停用補全）")
  }
  { lambda, eps, tau, delta, }
}

///|
/// 無損設定：λ = 0、δ = 0、不補全。
pub fn FreeEnergy::lossless() -> FreeEnergy {
  { lambda: 0.0, eps: 1.0e-3, tau: None, delta: 0.0, }
}

///|
/// 執行層以負門檻表示停用補全。
pub fn FreeEnergy::threshold(self : FreeEnergy) -> Double {
  self.tau.unwrap_or(-1.0)
}

///|
pub impl Notation for FreeEnergy with fn notate(fe, s) {
  s <+ "λ=\{fe.lambda}, δ=\{fe.delta}"
}

///|
/// ‖M·Mᵀ − I‖：列向量組的正交缺口。
fn frame_gap(m : Kernel) -> Double {
  max_diff(matmul(m, transpose(m)), @markov.idn(m.rows))
}

///|
/// 張量透鏡：以基底 q 讀出座標再寫回。
struct NtfLens {
  k : Kernel
  q : Kernel
  fe : FreeEnergy
  res : (Double, Double)
}

///|
pub fn NtfLens::NtfLens(
  k : Kernel,
  read~ : Kernel,
  fe~ : FreeEnergy = FreeEnergy::lossless(),
) -> NtfLens raise IllFormed {
  require(read.cols == k.cols, by="ntf_lens", "基底須為 r×cols")
  let d : NtfLens = {
    k: k.snapshot(),
    q: read.snapshot(),
    fe,
    res: (0.0, 0.0),
  }
  {
    ..d,
    res: (
      ntf_lens_roundtrip_residual(d.k, d.q),
      ntf_lens_shrink_residual(d.k, d.fe.lambda, d.fe.eps),
    ),
  }
}

///|
/// （往返殘差, 收縮律違反量）。
pub fn NtfLens::run(self : NtfLens) -> (Double, Double) {
  self.res
}

///|
pub impl Notation for NtfLens with fn notate(d, s) {
  s <+ "put∘get : \{d.k} via \{d.q}, \{d.fe}"
}

///|
pub impl Syntax for NtfLens with fn sign(_) {
  Sign("ntf_lens", cat=Optics, home="ntf_lens", theorems="T-ntf-lens-1..2")
}

///|
/// 收縮律成立，且 QᵀQ 確為正交投影（否則 put∘get 不冪等）。
pub impl Syntax for NtfLens with fn judge(d) {
  Verdict::within(d.run().1) & Verdict::within(projector_residual(d.q))
}

///|
/// 融合成 bond 受限的張量層；未觀測與被截斷的能量記為無方向的變異數預算。
struct NtfFill {
  k : Kernel
  fe : FreeEnergy
  res : NtfLayer
}

///|
pub fn NtfFill::NtfFill(
  k : Kernel,
  fe~ : FreeEnergy = FreeEnergy::lossless(),
) -> NtfFill {
  let ks = k.snapshot()
  { k: ks, fe, res: ntf_fuse(ks, fe.lambda, fe.eps, fe.threshold(), fe.delta), }
}

///|
pub fn NtfFill::run(self : NtfFill) -> NtfLayer {
  self.res
}

///|
pub impl Notation for NtfFill with fn notate(d, s) {
  s <+ "fuse(\{d.k}; \{d.fe})"
}

///|
pub impl Syntax for NtfFill with fn sign(_) {
  Sign("ntf_fill", cat=Optics, home="ntf", theorems="T-ntf-1..5")
}

///|
/// 左右基底皆正交；不收縮、不補全時能量守恆；且對座標置換等變。
pub impl Syntax for NtfFill with fn judge(d) {
  let layer = d.run()
  let frames = Verdict::within(frame_gap(layer.q)) &
    Verdict::within(frame_gap(transpose(layer.u)))
  let energy = if d.fe.lambda == 0.0 && d.fe.tau is None {
    let e = @markov.fro2(d.k)
    Verdict::within((layer.energy() - e).abs() / @markov.max_err(e, 1.0))
  } else {
    Verdict::holds(true)
  }
  let flip = (k : Kernel) => {
    Kernel(rows=k.rows, cols=k.cols, (i, j) => {
      at(k, k.rows - 1 - i, k.cols - 1 - j)
    })
  }
  let moved = NtfFill(flip(d.k), fe=d.fe).run()
  frames &
  energy &
  Verdict::within(max_diff(ntf_read(moved), flip(ntf_read(layer)))) &
  Verdict::within((moved.slack - layer.slack).abs())
}

///|
/// 秩 rank 的正交投影儲存。
struct NtfProject {
  k : Kernel
  rank : Int32
  res : Kernel
}

///|
pub fn NtfProject::NtfProject(
  k : Kernel,
  rank~ : Int32,
) -> NtfProject raise IllFormed {
  require(rank >= 1, by="ntf_project", "秩須 ≥ 1")
  let ks = k.snapshot()
  { k: ks, rank, res: ntf_project_store(ks, rank).0, }
}

///|
pub fn NtfProject::run(self : NtfProject) -> Kernel {
  self.res
}

///|
pub impl Notation for NtfProject with fn notate(d, s) {
  s <+ "K·QᵀQ, rank ≤ \{d.rank}, K : \{d.k}"
}

///|
pub impl Syntax for NtfProject with fn sign(_) {
  Sign("ntf_project", cat=Optics, home="ntf", theorems="T-ntf-3..4")
}

///|
/// 殘差與投影正交，且 P² = P = Pᵀ。
pub impl Syntax for NtfProject with fn judge(d) {
  let (_, q) = ntf_project_store(d.k, d.rank)
  Verdict::within(orthogonality_residual(d.k, q)) &
  Verdict::within(projector_residual(q))
}

///|
/// 幾何尾巴：以等比級數摘要被截去的譜，能量守恆。
struct NtfTail {
  k : Kernel
  fe : FreeEnergy
  scale : Double
  underflow : Double
  res : (Double, Int64, Double)
}

///|
pub fn NtfTail::NtfTail(
  k : Kernel,
  fe~ : FreeEnergy = FreeEnergy::lossless(),
  scale~ : Double = 1.0,
  underflow~ : Double = 1.0e-30,
) -> NtfTail raise IllFormed {
  require(scale > 0.0, by="ntf_tail", "尾巴起始比例須 > 0")
  require(underflow > 0.0, by="ntf_tail", "下溢門檻須 > 0")
  let d : NtfTail = {
    k: k.snapshot(),
    fe,
    scale,
    underflow,
    res: (0.0, 0, 0.0),
  }
  let layer = NtfFill(d.k, fe=d.fe).run()
  let tail = GeoTail(
    layer.slack,
    anchor=layer.sigma[layer.sigma.length() - 1],
    scale=d.scale,
    uf=d.underflow,
    iters=96,
  )
  let gap = geo_conservation_residual(tail.a, tail.rho, tail.target)
  { ..d, res: (tail.rho, tail.terms, gap), }
}

///|
/// （公比 ρ, 有效模態數, 守恆殘差）。
pub fn NtfTail::run(self : NtfTail) -> (Double, Int64, Double) {
  self.res
}

///|
pub impl Notation for NtfTail with fn notate(d, s) {
  s <+ "σ̂ = \{d.scale}·σ_r·ρʲ, \{d.fe}"
}

///|
pub impl Syntax for NtfTail with fn sign(_) {
  Sign("ntf_tail", cat=Optics, home="ntf_tail", theorems="T-ntf-tail-1..4")
}

///|
pub impl Syntax for NtfTail with fn judge(d) {
  Verdict::within(d.run().2, tol=1.0e-6)
}
