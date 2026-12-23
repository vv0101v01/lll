///|
/// 範疇2 · 神經張量融合語法（6 種）與其自由能參數。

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
  lambda? : Double = 0.0,
  eps? : Double = 1.0e-3,
  tau? : Double,
  delta? : Double = 0.0,
) -> FreeEnergy raise IllFormed {
  let by = "FreeEnergy"
  require(lambda >= 0.0, by~, "λ 須 ≥ 0")
  require(eps > 0.0, by~, "ε 須 > 0")
  require(delta >= 0.0, by~, "δ 須 ≥ 0")
  if tau is Some(t) {
    require(t >= 0.0, by~, "τ 須 ≥ 0（省略即停用補全）")
  }
  { lambda, eps, tau, delta }
}

///|
/// 無損設定：λ = 0、δ = 0、不補全。
pub fn FreeEnergy::lossless() -> FreeEnergy {
  { lambda: 0.0, eps: 1.0e-3, tau: None, delta: 0.0 }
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
fn fresh(k : Kernel) -> Kernel {
  Kernel::flat(rows=k.rows, cols=k.cols, @markov.contiguous_buf(k).copy())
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
}

///|
pub fn NtfLens::NtfLens(
  k : Kernel,
  read~ : Kernel,
  fe? : FreeEnergy = FreeEnergy::lossless(),
) -> NtfLens raise IllFormed {
  require(read.cols == k.cols, by="ntf_lens", "基底須為 r×cols")
  { k: fresh(k), q: fresh(read), fe }
}

///|
/// （往返殘差, 收縮律違反量）。
pub fn NtfLens::run(self : NtfLens) -> (Double, Double) {
  (
    ntf_lens_roundtrip_residual(self.k, self.q),
    ntf_lens_shrink_residual(self.k, self.fe.lambda, self.fe.eps),
  )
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
/// 奇異值補全並融合成 bond 受限的張量層。
struct NtfFill {
  k : Kernel
  fe : FreeEnergy
}

///|
pub fn NtfFill::NtfFill(
  k : Kernel,
  fe? : FreeEnergy = FreeEnergy::lossless(),
) -> NtfFill {
  { k: fresh(k), fe }
}

///|
pub fn NtfFill::run(self : NtfFill) -> NtfLayer {
  let fe = self.fe
  ntf_fuse(self.k, fe.lambda, fe.eps, fe.threshold(), fe.delta)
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
/// 左右基底皆正交。
pub impl Syntax for NtfFill with fn judge(d) {
  let layer = d.run()
  Verdict::within(frame_gap(layer.q)) &
  Verdict::within(frame_gap(transpose(layer.u)))
}

///|
/// 秩 rank 的正交投影儲存。
struct NtfProject {
  k : Kernel
  rank : Int32
}

///|
pub fn NtfProject::NtfProject(
  k : Kernel,
  rank~ : Int32,
) -> NtfProject raise IllFormed {
  require(rank >= 1, by="ntf_project", "秩須 ≥ 1")
  { k: fresh(k), rank }
}

///|
pub fn NtfProject::run(self : NtfProject) -> Kernel {
  ntf_project_store(self.k, self.rank).0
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
/// 分塊融合投影（tile×tile）。
struct NtfPack {
  k : Kernel
  q : Kernel
  tile : Int32
}

///|
pub fn NtfPack::NtfPack(
  k : Kernel,
  onto~ : Kernel,
  tile? : Int32 = 4,
) -> NtfPack raise IllFormed {
  require(onto.cols == k.cols, by="ntf_pack", "基底須為 r×cols")
  require(tile >= 1, by="ntf_pack", "分塊大小須 ≥ 1")
  { k: fresh(k), q: fresh(onto), tile }
}

///|
/// 分塊與樸素投影的最大差。
pub fn NtfPack::run(self : NtfPack) -> Double {
  block_project_residual(self.k, self.q, self.tile)
}

///|
pub impl Notation for NtfPack with fn notate(d, s) {
  s <+ "K·QᵀQ / \{d.tile}×\{d.tile}, K : \{d.k}"
}

///|
pub impl Syntax for NtfPack with fn sign(_) {
  Sign("ntf_pack", cat=Optics, tier=Low, home="ntf", theorems="T-ntf-9")
}

///|
pub impl Syntax for NtfPack with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 幾何尾巴：以等比級數補齊被截去的譜，能量守恆。
struct NtfTail {
  k : Kernel
  fe : FreeEnergy
  scale : Double
  underflow : Double
}

///|
pub fn NtfTail::NtfTail(
  k : Kernel,
  fe? : FreeEnergy = FreeEnergy::lossless(),
  scale? : Double = 1.0,
  underflow? : Double = 1.0e-30,
) -> NtfTail raise IllFormed {
  require(scale > 0.0, by="ntf_tail", "尾巴起始比例須 > 0")
  require(underflow > 0.0, by="ntf_tail", "下溢門檻須 > 0")
  { k: fresh(k), fe, scale, underflow }
}

///|
/// （公比 ρ, 尾巴長度, 守恆殘差）。
pub fn NtfTail::run(self : NtfTail) -> (Double, Int32, Double) {
  let fe = self.fe
  let sp = svd_small(self.k, 64)
  let sigma = ntf_spectrum_prime(sp, fe.lambda, fe.eps, fe.threshold())
  let r = bond_choose(sigma, fe.delta)
  let cap = sigma.length() - r
  let tail = geo_tail_build(sigma, r, self.scale, self.underflow, 96, cap)
  let head = tail.c * tail.sigma_r
  (
    tail.rho,
    tail.j_max,
    geo_conservation_residual(head, tail.rho, tail.target),
  )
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
  Verdict::within(d.run().2.abs(), tol=1.0e-6)
}

///|
/// 不物化張量，直接在因式層算 xᵀK̂y。
struct NtfTcore {
  layer : NtfLayer
  x : Array[Double]
  y : Array[Double]
}

///|
pub fn NtfTcore::NtfTcore(
  layer : NtfLayer,
  x~ : Array[Double],
  y~ : Array[Double],
) -> NtfTcore raise IllFormed {
  require(
    x.length() == layer.dims[0] && y.length() == layer.dims[1],
    by="ntf_tcore",
    "x、y 長度須為 rows、cols",
  )
  { layer, x: x.copy(), y: y.copy() }
}

///|
/// （與物化參考的相對差, 搬運量比）。
pub fn NtfTcore::run(self : NtfTcore) -> (Double, Double) {
  let t = TCore(self.layer)
  (tcore_quad_residual(t, self.layer, self.x, self.y), tcore_traffic_ratio(t))
}

///|
pub impl Notation for NtfTcore with fn notate(d, s) {
  s <+ "xᵀ(U·Σ·Q)y, dims [\{d.layer.dims}], bond [\{d.layer.bonds}]"
}

///|
pub impl Syntax for NtfTcore with fn sign(_) {
  Sign(
    "ntf_tcore",
    cat=Optics,
    tier=Low,
    home="ntf_tcore",
    theorems="T-ntf-tcore-1..4",
  )
}

///|
pub impl Syntax for NtfTcore with fn judge(d) {
  Verdict::within(d.run().0)
}
