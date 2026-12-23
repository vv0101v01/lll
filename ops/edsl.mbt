///|
/// 範疇5 eDSL：19 種語法（14 高階 + 5 底層；決策表見 docs/edsl.md §3）。
/// `Poly` 本身就是領域型別，直接實作 `Syntax`；線路用 `*`、`&` 組圖，再交給 `Plan` 定型。

///|
using @markov {
  type IllFormed,
  type Kernel,
  type Stoch,
  type Verdict,
  trait Notation,
  trait Syntax,
  require,
}

///|
/// 方陣（自態射）的平面內容。
fn square(k : Kernel, by~ : String) -> Array[Double] raise IllFormed {
  require(k.rows == k.cols && k.rows >= 1, by~, "須為非空方陣")
  @markov.contiguous_buf(k.snapshot())
}

///|
/// 有型算子的交換律 (f₂⊗g₂)∘(f⊗g) = (f₂∘f)⊗(g₂∘g)。
struct Interchange {
  f : TypedOp
  g : TypedOp
  f2 : TypedOp
  g2 : TypedOp
}

///|
pub fn Interchange::Interchange(
  f~ : TypedOp,
  g~ : TypedOp,
  f2~ : TypedOp,
  g2~ : TypedOp,
) -> Interchange raise IllFormed {
  require(f.out == f2.inn, by="typed", "須 out f = inn f₂")
  require(g.out == g2.inn, by="typed", "須 out g = inn g₂")
  { f, g, f2, g2 }
}

///|
pub fn Interchange::run(self : Interchange) -> Double {
  interchange_residual(self.f, self.g, self.f2, self.g2)
}

///|
pub impl Notation for TypedOp with fn notate(f, s) {
  s <+ "\{f.inn}→\{f.out}"
}

///|
pub impl Notation for Interchange with fn notate(d, s) {
  s <+ "(\{d.f2} ⊗ \{d.g2}) ∘ (\{d.f} ⊗ \{d.g})"
}

///|
pub impl Syntax for Interchange with fn sign(_) {
  Sign("typed", cat=Ops, home="typed", theorems="T5-typed-1")
}

///|
pub impl Syntax for Interchange with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 線路求值計畫：線寬推導成功後，以最佳化的形式求值。
struct Plan {
  c : Circuit
}

///|
/// 線寬推導失敗（串聯不接、偏跡寬度不整除）即拒絕建構。
pub fn Plan::Plan(c : Circuit) -> Plan raise IllFormed {
  ignore(circuit_infer(c))
  { c, }
}

///|
pub fn Plan::run(self : Plan) -> TypedOp {
  circuit_eval(circuit_optimize(self.c))
}

///|
pub impl Notation for Plan with fn notate(d, s) {
  s <+ "⟦\{d.c}⟧"
}

///|
pub impl Syntax for Plan with fn sign(_) {
  Sign("circuit", cat=Ops, home="circuit", theorems="T5-circuit-3")
}

///|
/// 最佳化保義，且節點不增。
pub impl Syntax for Plan with fn judge(d) {
  Verdict::within(op_max_diff(d.run(), circuit_eval(d.c))) &
  Verdict::holds(circuit_size(circuit_optimize(d.c)) <= circuit_size(d.c))
}

///|
/// 馬可夫算子列對複合與張量封閉。
struct OpClosure {
  ops : Array[TypedOp]
}

///|
pub fn OpClosure::OpClosure(
  ops : Array[TypedOp],
) -> OpClosure raise IllFormed {
  let by = "opalg"
  require(ops.length() >= 1, by~, "至少一個算子")
  for i, op in ops {
    require(is_markov_op(op), by~, "每個算子須列隨機")
    require(i == 0 || ops[i - 1].out == op.inn, by~, "相鄰算子須首尾相接")
  }
  { ops: ops.copy() }
}

///|
/// 複合（與前兩項張量）偏離列隨機的程度。
pub fn OpClosure::run(self : OpClosure) -> Double {
  markov_closure_residual(self.ops)
}

///|
pub impl Notation for OpClosure with fn notate(d, s) {
  s <+ "∏ₖPₖ ∈ Stoch, k=\{d.ops.length()}"
}

///|
pub impl Syntax for OpClosure with fn sign(_) {
  Sign("opalg", cat=Ops, home="opalg", theorems="T5-opalg-1")
}

///|
pub impl Syntax for OpClosure with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 拉直律 Tr^X(σ) = id_X。
struct Yank {
  x : Int32
}

///|
pub fn Yank::Yank(x : Int32) -> Yank raise IllFormed {
  require(x >= 1, by="trace", "線寬須 ≥ 1")
  { x, }
}

///|
pub fn Yank::run(self : Yank) -> Double {
  trace_yanking_residual(self.x)
}

///|
pub impl Notation for Yank with fn notate(d, s) {
  s <+ "Tr\{d.x}(σ) = id\{d.x}"
}

///|
pub impl Syntax for Yank with fn sign(_) {
  Sign("trace", cat=Ops, home="traced", theorems="T5-trace-1")
}

///|
pub impl Syntax for Yank with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 單位律 p∘y ≅ p ≅ y∘p。
pub fn Poly::run(self : Poly) -> Bool {
  poly_equiv(poly_compose(self, poly_unit()), self) &&
  poly_equiv(poly_compose(poly_unit(), self), self)
}

///|
/// 模式匹配寫法 Σ yᵃ。
pub impl Notation for Poly with fn notate(p, s) {
  for i, a in p.arity {
    if i > 0 {
      s <+ " + "
    }
    s <+ "y^\{a}"
  }
}

///|
pub impl Syntax for Poly with fn sign(_) {
  Sign("poly", cat=Ops, home="poly", theorems="T5-poly-1")
}

///|
pub impl Syntax for Poly with fn judge(p) {
  Verdict::holds(p.run())
}

///|
/// 狀態 s 沿單射 f、g 依序輸送。
struct Transport {
  s : Array[Double]
  f : Array[Int32]
  via : Int32
  g : Array[Int32]
  into : Int32
}

///|
/// f : |s| ↪ via，g : via ↪ into。
pub fn Transport::Transport(
  s : Array[Double],
  f~ : Array[Int32],
  via~ : Int32,
  g~ : Array[Int32],
  into~ : Int32,
) -> Transport raise IllFormed {
  let by = "dynorg"
  require(s.length() >= 1 && f.length() == s.length(), by~, "f 須定義在每個狀態上")
  require(is_injective_map(f, via), by~, "f 須為到 via 的單射")
  require(g.length() == via, by~, "g 須定義在整個 via 上")
  require(is_injective_map(g, into), by~, "g 須為到 into 的單射")
  { s: s.copy(), f: f.copy(), via, g: g.copy(), into }
}

///|
pub fn Transport::run(self : Transport) -> Double {
  transport_functorial_residual(self.f, self.via, self.g, self.into, self.s)
}

///|
pub impl Notation for Transport with fn notate(d, s) {
  s <+ "(g∘f)₊ = g₊∘f₊ : \{d.s.length()} ↪ \{d.via} ↪ \{d.into}"
}

///|
pub impl Syntax for Transport with fn sign(_) {
  Sign("dynorg", cat=Ops, home="dynorg", theorems="T5-dynorg-2")
}

///|
pub impl Syntax for Transport with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 三個開放系統的串聯，與括號化無關。
struct Series3 {
  s1 : OpenSys
  s2 : OpenSys
  s3 : OpenSys
}

///|
/// 依訊號流向排列：s1 先行。
pub fn Series3::Series3(
  s1 : OpenSys,
  s2 : OpenSys,
  s3 : OpenSys,
) -> Series3 raise IllFormed {
  require(s1.no == s2.ni, by="odsys", "須 out s₁ = in s₂")
  require(s2.no == s3.ni, by="odsys", "須 out s₂ = in s₃")
  { s1, s2, s3 }
}

///|
pub fn Series3::run(self : Series3) -> Double {
  series_associative_residual(self.s1, self.s2, self.s3)
}

///|
pub impl Notation for OpenSys with fn notate(d, s) {
  s <+ "⟨\{d.ni}→\{d.no}; x\{d.ns}⟩"
}

///|
pub impl Notation for Series3 with fn notate(d, s) {
  s <+ "\{d.s3} ∘ \{d.s2} ∘ \{d.s1}"
}

///|
pub impl Syntax for Series3 with fn sign(_) {
  Sign("odsys", cat=Ops, home="odsys", theorems="T5-odsys-1")
}

///|
pub impl Syntax for Series3 with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 線性流 exp(tM) 的半群律。
struct Flow {
  m : Array[Double]
  n : Int32
  s : Double
  t : Double
}

///|
pub fn Flow::Flow(m : Kernel, s~ : Double, t~ : Double) -> Flow raise IllFormed {
  let a = square(m, by="flow")
  { m: a, n: m.rows, s, t }
}

///|
pub fn Flow::run(self : Flow) -> Double {
  flow_semigroup_residual(self.m, self.n, self.s, self.t)
}

///|
pub impl Notation for Flow with fn notate(d, s) {
  s <+ "e^\{d.s}M · e^\{d.t}M = e^\{d.s + d.t}M, M : \{d.n}×\{d.n}"
}

///|
pub impl Syntax for Flow with fn sign(_) {
  Sign("flow", cat=Ops, home="tangent", theorems="T5-flow-1")
}

///|
pub impl Syntax for Flow with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 動力系統雙範疇的 2-胞交換律。
struct DynCat {
  s1 : Array[Double]
  s2 : Array[Double]
  t1 : Array[Double]
  t2 : Array[Double]
  n1 : Int32
  n2 : Int32
}

///|
/// s₂∘s₁ 與 t₂∘t₁ 各在自己的狀態空間上。
pub fn DynCat::DynCat(
  s1~ : Kernel,
  s2~ : Kernel,
  t1~ : Kernel,
  t2~ : Kernel,
) -> DynCat raise IllFormed {
  let by = "dyncat"
  let (a1, a2, b1, b2) = (
    square(s1, by~),
    square(s2, by~),
    square(t1, by~),
    square(t2, by~),
  )
  require(s1.rows == s2.rows, by~, "s₁、s₂ 須同階")
  require(t1.rows == t2.rows, by~, "t₁、t₂ 須同階")
  { s1: a1, s2: a2, t1: b1, t2: b2, n1: s1.rows, n2: t1.rows }
}

///|
pub fn DynCat::run(self : DynCat) -> Double {
  interchange_law_residual(
    self.s1,
    self.s2,
    self.t1,
    self.t2,
    self.n1,
    self.n2,
  )
}

///|
pub impl Notation for DynCat with fn notate(d, s) {
  s <+ "(S₂⊗T₂)∘(S₁⊗T₁), \{d.n1}⊗\{d.n2}"
}

///|
pub impl Syntax for DynCat with fn sign(_) {
  Sign("dyncat", cat=Ops, home="dyncat", theorems="T5-dyncat-2")
}

///|
pub impl Syntax for DynCat with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 確定性觀測系統上的最大自雙模擬。
struct Bisim {
  f : Array[Int32]
  obs : Array[Int32]
}

///|
pub fn Bisim::Bisim(
  f : Array[Int32],
  obs~ : Array[Int32],
) -> Bisim raise IllFormed {
  let by = "bisim"
  let n = f.length()
  require(n >= 1 && obs.length() == n, by~, "每個狀態須有後繼與觀測")
  require(f.all(y => y >= 0 && y < n), by~, "後繼須在狀態空間內")
  { f: f.copy(), obs: obs.copy() }
}

///|
/// 每個狀態所屬類的代表元（類中最小編號）。
pub fn Bisim::run(self : Bisim) -> Array[Int32] {
  let n = self.f.length()
  bisim_classes(bisim_self(self.f, self.obs, n), n)
}

///|
pub impl Notation for Bisim with fn notate(d, s) {
  s <+ "S/∼, |S|=\{d.f.length()}"
}

///|
pub impl Syntax for Bisim with fn sign(_) {
  Sign("bisim", cat=Ops, home="bisim", theorems="T5-bisim-1..2")
}

///|
/// 是等價關係，且商系統的後繼良定。
pub impl Syntax for Bisim with fn judge(d) {
  let n = d.f.length()
  Verdict::within(bisim_equivalence_residual(d.f, d.obs, n)) &
  Verdict::within(quotient_semiconjugacy_residual(d.f, d.obs, n))
}

///|
/// 隨機動力系統的 Chapman–Kolmogorov 方程 P^{s+t} = P^s·P^t。
struct Sds {
  p : Kernel
  s : Int32
  t : Int32
}

///|
pub fn Sds::Sds(p : Stoch, s~ : Int32, t~ : Int32) -> Sds raise IllFormed {
  let by = "sds"
  require(p.dom() == p.cod(), by~, "須為自態射 X ⇝ X")
  require(s >= 0 && t >= 0 && s + t >= 0, by~, "步數須非負且總和不溢位")
  { p: p.kernel(), s, t }
}

///|
pub fn Sds::run(self : Sds) -> Double {
  chapman_kolmogorov_residual(self.p, self.s, self.t)
}

///|
pub impl Notation for Sds with fn notate(d, s) {
  s <+ "P^\{d.s + d.t} = P^\{d.s}·P^\{d.t}, P : \{d.p}"
}

///|
pub impl Syntax for Sds with fn sign(_) {
  Sign("sds", cat=Ops, home="sds", theorems="T5-sds-1")
}

///|
pub impl Syntax for Sds with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 恆等系統的行為是輸入流本身。
struct Behav {
  inputs : Array[Array[Double]]
}

///|
pub fn Behav::Behav(inputs : Array[Array[Double]]) -> Behav raise IllFormed {
  require(
    inputs.length() >= 1 && inputs[0].length() >= 1,
    by="behav",
    "輸入流須非空",
  )
  let n = inputs[0].length()
  require(inputs.all(u => u.length() == n), by="behav", "每個時刻的輸入須同寬")
  { inputs: inputs.map(u => u.copy()) }
}

///|
pub fn Behav::run(self : Behav) -> Double {
  behavior_identity_residual(self.inputs[0].length(), self.inputs)
}

///|
pub impl Notation for Behav with fn notate(d, s) {
  s <+ "B(id\{d.inputs[0].length()})(u) = u, T=\{d.inputs.length()}"
}

///|
pub impl Syntax for Behav with fn sign(_) {
  Sign("behav", cat=Ops, home="behavior", theorems="T5-behav-1")
}

///|
pub impl Syntax for Behav with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 熱點駐留：把存取最頻繁的 cap 個位址留在片上。
struct Sram {
  seq : Array[Int32]
  addrs : Int32
  cap : Int32
}

///|
pub fn Sram::Sram(
  seq : Array[Int32],
  addrs~ : Int32,
  cap~ : Int32,
) -> Sram raise IllFormed {
  require(addrs >= 1 && cap >= 0, by="sram", "須有位址，且容量非負")
  require(seq.all(a => a >= 0 && a < addrs), by="sram", "位址須在範圍內")
  { seq: seq.copy(), addrs, cap }
}

///|
/// 省下的 DRAM 存取數。
pub fn Sram::run(self : Sram) -> Int32 {
  sram_saved_accesses(self.seq, self.addrs, self.cap)
}

///|
pub impl Notation for Sram with fn notate(d, s) {
  s <+ "pin\{d.cap} / \{d.addrs}, |trace|=\{d.seq.length()}"
}

///|
pub impl Syntax for Sram with fn sign(_) {
  Sign("sram", cat=Ops, tier=Low, home="perf5", theorems="T5-sram-1")
}

///|
/// 節省量等於前 cap 高頻次之和，即任何靜態駐留方案的上界。
pub impl Syntax for Sram with fn judge(d) {
  let freq = Array::make(d.addrs, 0)
  for a in d.seq {
    freq[a] += 1
  }
  freq.sort_by((a, b) => b.compare(a))
  let best = freq.iter().take(d.cap).fold(init=0, (s, x) => s + x)
  Verdict::holds(d.run() == best)
}

///|
/// 算子融合：g∘f 逐元素只掃一趟，不物化中間結果。
struct Fuse {
  f : (Double) -> Double
  g : (Double) -> Double
  probe : Array[Double]
}

///|
/// 在 `probe` 上比對兩趟與一趟；探針須落在 f、g 的定義域。
pub fn Fuse::Fuse(
  f : (Double) -> Double,
  after~ : (Double) -> Double,
  probe? : Array[Double] = [0.5, 1.0, 2.0, 3.0],
) -> Fuse raise IllFormed {
  require(probe.length() >= 1, by="fuse", "至少一個探針")
  { f, g: after, probe: probe.copy() }
}

///|
pub fn Fuse::run(self : Fuse, x : Array[Double]) -> Array[Double] {
  x.map(v => (self.g)((self.f)(v)))
}

///|
pub impl Notation for Fuse with fn notate(d, s) {
  s <+ "map(g∘f) = map g ∘ map f, |probe|=\{d.probe.length()}"
}

///|
pub impl Syntax for Fuse with fn sign(_) {
  Sign("fuse", cat=Ops, tier=Low, home="perf5", theorems="T5-fuse-1")
}

///|
/// 融合改變求值順序，故 f、g 帶共享狀態時不成立。
pub impl Syntax for Fuse with fn judge(d) {
  Verdict::within(fuse_residual(d.f, d.g, d.probe))
}

///|
/// 分塊矩陣乘。
struct Tile {
  block : Int32
}

///|
pub fn Tile::Tile(block : Int32) -> Tile raise IllFormed {
  require(block >= 1, by="tile", "塊邊長須 ≥ 1")
  { block, }
}

///|
/// n×n 平面列主序矩陣的乘積 a·b。
pub fn Tile::run(
  self : Tile,
  a : Array[Double],
  b : Array[Double],
  n~ : Int32,
) -> Array[Double] raise IllFormed {
  require(
    n >= 1 && a.length() == n * n && b.length() == n * n,
    by="tile",
    "兩矩陣須為 n×n",
  )
  matmul_tiled(a, b, n, self.block)
}

///|
pub impl Notation for Tile with fn notate(d, s) {
  s <+ "A·B / \{d.block}×\{d.block}"
}

///|
pub impl Syntax for Tile with fn sign(_) {
  Sign("tile", cat=Ops, tier=Low, home="perf5", theorems="T5-tile-1")
}

///|
/// 探針取 2·block+1 階，必有尾塊；階數上限 33，再大的塊退化為整塊乘。
pub impl Syntax for Tile with fn judge(d) {
  let n = if d.block < 16 { 2 * d.block + 1 } else { 33 }
  let a = Array::makei(n * n, i => (i % 7 - 3).to_double())
  let b = Array::makei(n * n, i => (i % 5 - 2).to_double())
  Verdict::within(tile_residual(a, b, n, d.block))
}

///|
/// 近存計算：各 bank 先就地求部分和。
struct Pim {
  banks : Int32
}

///|
pub fn Pim::Pim(banks : Int32) -> Pim raise IllFormed {
  require(banks >= 1 && banks <= 1 << 20, by="pim", "bank 數須在 1..2²⁰")
  { banks, }
}

///|
/// 各 bank 的部分和；加總即全和。
pub fn Pim::run(self : Pim, x : Array[Double]) -> Array[Double] {
  pim_partial_sums(x, self.banks)
}

///|
pub impl Notation for Pim with fn notate(d, s) {
  s <+ "Σx = Σ_{b<\{d.banks}} Σ x_b"
}

///|
pub impl Syntax for Pim with fn sign(_) {
  Sign("pim", cat=Ops, tier=Low, home="perf5", theorems="T5-pim-1")
}

///|
/// 探針比 2·banks 多一個元素，故各 bank 負載不均；值為整數，加法無捨入。
pub impl Syntax for Pim with fn judge(d) {
  let x = Array::makei(2 * d.banks + 1, i => (i % 9 - 3).to_double())
  Verdict::within(pim_sum_residual(x, d.banks))
}

///|
/// 沿分割把鏈壓成商鏈，主張缺陷不超過 tol。
struct Coarsen {
  k : Kernel
  part : Partition
  tol : Double
}

///|
pub fn Coarsen::Coarsen(
  k : Stoch,
  by~ : Partition,
  tol? : Double = 1.0e-9,
) -> Coarsen raise IllFormed {
  require(
    k.dom() == by.n && k.cod() == by.n,
    by="coarsen",
    "鏈須定義在被分割的狀態上",
  )
  require(tol >= 0.0, by="coarsen", "容差須非負")
  { k: k.kernel(), part: by, tol }
}

///|
/// 列 L¹ 缺陷 r₁ = ‖K·P − P·Ḡ‖，即任意初態推前一步的最壞誤差。
pub fn Coarsen::run(self : Coarsen) -> Double {
  coarsening_residual(self.k, self.part)
}

///|
pub impl Notation for Coarsen with fn notate(d, s) {
  s <+ "‖KP − PḠ‖ ≤ \{d.tol}, \{d.part.n} ↠ \{d.part.n_classes}"
}

///|
pub impl Syntax for Coarsen with fn sign(_) {
  Sign("coarsen", cat=Ops, home="coarsen", theorems="T5-qc-1..2")
}

///|
pub impl Syntax for Coarsen with fn judge(d) {
  Verdict::within(d.run(), tol=d.tol)
}

///|
/// 列生成求解標準形線性規劃。
struct ColGen {
  lp : Lp
  basis : Array[Int32]
  max_iter : Int32
}

///|
/// `basis` 是可行起點：欄獨立，且基本解非負。
pub fn ColGen::ColGen(
  lp : Lp,
  basis~ : Array[Int32],
  max_iter? : Int32 = 64,
) -> ColGen raise IllFormed {
  let by = "colgen"
  require(max_iter >= 1, by~, "迭代上限須 ≥ 1")
  require(basis.length() == lp.m, by~, "基的大小須等於約束數")
  require(basis.all(j => j >= 0 && j < lp.n), by~, "基須由既有的欄組成")
  require(
    @markov.rank_k(cg_basis_kernel(lp, basis)) == lp.m,
    by~,
    "基的欄須線性獨立",
  )
  let (_, xb, _) = cg_solve_basis(lp, basis)
  require(xb.all(x => x >= -1.0e-9), by~, "起始基須可行（x_B ≥ 0）")
  { lp, basis: basis.copy(), max_iter }
}

///|
pub fn ColGen::run(self : ColGen) -> CgResult {
  cg_solve(self.lp, self.basis, self.max_iter)
}

///|
pub impl Notation for ColGen with fn notate(d, s) {
  s <+ "min c·x : Ax = b, x ≥ 0, A : \{d.lp.m}×\{d.lp.n}"
}

///|
pub impl Syntax for ColGen with fn sign(_) {
  Sign("colgen", cat=Ops, home="colgen", theorems="T-cg-1")
}

///|
/// 最優性憑證：原始可行、對偶可行、對偶間隙 0。無界或迭代用盡則不成立。
pub impl Syntax for ColGen with fn judge(d) {
  let r = d.run()
  Verdict::holds(r.optimal) &
  Verdict::within(cg_primal_residual(d.lp, r), tol=1.0e-8) &
  Verdict::within(cg_dual_residual(d.lp, r), tol=1.0e-8) &
  Verdict::within(cg_duality_gap(d.lp, r), tol=1.0e-8)
}

///|
/// 融合投影 K·QᵀQ 的排程：分塊加 V128 融合乘加。
struct NtfSched {
  k : Kernel
  q : Kernel
  tile : Int32
}

///|
pub fn NtfSched::NtfSched(
  k : Kernel,
  onto~ : Kernel,
  tile? : Int32 = 4,
) -> NtfSched raise IllFormed {
  require(onto.cols == k.cols, by="ntf_sched", "基底須為 r×cols")
  require(tile >= 1, by="ntf_sched", "分塊大小須 ≥ 1")
  { k: k.snapshot(), q: onto.snapshot(), tile }
}

///|
/// （與樸素投影的最大差, V128 lane 覆蓋率）。
pub fn NtfSched::run(self : NtfSched) -> (Double, Double) {
  (
    ntf_sched_residual(self.k, self.q, self.tile),
    ntf_sched_lane_coverage(self.k.cols),
  )
}

///|
pub impl Notation for NtfSched with fn notate(d, s) {
  s <+ "V128(K·QᵀQ) / \{d.tile}, K : \{d.k}"
}

///|
pub impl Syntax for NtfSched with fn sign(_) {
  Sign(
    "ntf_sched",
    cat=Ops,
    tier=Low,
    home="ntf_sched",
    theorems="T-ntf-sch-1",
  )
}

///|
pub impl Syntax for NtfSched with fn judge(d) {
  Verdict::within(d.run().0)
}

///|
/// 主張成立的樣本，每種語法一個；`length()` 即語法種數。
pub fn gallery() -> Array[&Syntax] raise IllFormed {
  let f = TypedOp(inn=2, out=3, [1.0, 0.5, 0.0, 2.0, 1.0, 0.0])
  let g = TypedOp(inn=2, out=2, [0.0, 1.0, 1.0, 0.0])
  let f2 = TypedOp(inn=3, out=2, [1.0, 0.0, 0.0, 1.0, 2.0, 0.0])
  let g2 = TypedOp(inn=2, out=4, [1.0, 0.0, 0.0, 1.0, 0.5, 0.0, 0.0, 2.0])
  let p = markov_op([0.7, 0.2, 0.1, 0.1, 0.8, 0.1, 0.2, 0.2, 0.6], 3)
  let mat2 = xs => Kernel::flat(rows=2, cols=2, xs)
  let lag = (a, d) => {
    OpenSys(ns=1, ni=1, no=1, a=[a], b=[1.0], c=[1.0], d=[d])
  }
  // 同一類的狀態到各類的機率相同，故可精確聚併
  let lumpable = Stoch(
    Kernel::flat(rows=4, cols=4, [
      0.6, 0.2, 0.1, 0.1, 0.6, 0.2, 0.1, 0.1, 0.15, 0.15, 0.4, 0.3, 0.15, 0.15,
      0.4, 0.3,
    ]),
  )
  let k = @markov.random_kernel(4, 4, 19)
  [
    Interchange(f~, g~, f2~, g2~),
    Plan((CBox(f2) * (CWire(3) * CBox(f))) & CTrace(2, CSwap(2, 2))),
    OpClosure([p, p]),
    Yank(3),
    Poly([2, 1]),
    [1.0, 2.0, 3.0]
    |> Transport(f=[0, 1, 2], via=4, g=[0, 1, 2, 3], into=5),
    Series3(lag(0.5, 0.0), lag(0.3, 0.5), lag(0.2, 0.0)),
    mat2([0.0, -1.0, 1.0, 0.0]) |> Flow(s=0.3, t=0.5),
    DynCat(
      s1=mat2([2.0, 1.0, 0.0, 2.0]),
      s2=mat2([3.0, 1.0, 0.0, 3.0]),
      t1=mat2([3.0, 0.0, 0.0, 5.0]),
      t2=mat2([6.0, 0.0, 0.0, 7.0]),
    ),
    [1, 0, 3, 2] |> Bisim(obs=[0, 0, 1, 1]),
    Stoch(ergodic_kernel2(0.3)) |> Sds(s=2, t=3),
    Behav([[1.0, 0.0], [0.0, 1.0]]),
    [0, 1, 0, 1, 1] |> Sram(addrs=2, cap=1),
    Fuse(x => x + 1.0, after=x => x * 2.0),
    Tile(2),
    Pim(2),
    lumpable |> Coarsen(by=Partition([0, 0, 1, 1])),
    Lp(a=[1.0, 1.0, 0.0, 0.0, 1.0, 1.0], b=[1.0, 1.0], c=[2.0, 1.0, 3.0])
    |> ColGen(basis=[0, 1]),
    k |> NtfSched(onto=@markov.orth_factor(k).1, tile=2),
  ]
}
