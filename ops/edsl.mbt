///|
/// 範疇5 eDSL（決策表見 docs/edsl.md §3；底層語法在 `edsl_low/`）。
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
  res : Double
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
  { f, g, f2, g2, res: interchange_residual(f, g, f2, g2), }
}

///|
pub fn Interchange::run(self : Interchange) -> Double {
  self.res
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
  res : TypedOp
}

///|
/// 線寬推導失敗（串聯不接、偏跡寬度不整除）即拒絕建構。
pub fn Plan::Plan(c : Circuit) -> Plan raise IllFormed {
  ignore(circuit_infer(c))
  { c, res: circuit_eval(circuit_optimize(c)), }
}

///|
pub fn Plan::run(self : Plan) -> TypedOp {
  self.res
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
  res : Double
}

///|
pub fn OpClosure::OpClosure(ops : Array[TypedOp]) -> OpClosure raise IllFormed {
  let by = "opalg"
  require(ops.length() >= 1, by~, "至少一個算子")
  for i, op in ops {
    require(is_markov_op(op), by~, "每個算子須列隨機")
    require(
      i == 0 || ops[i - 1].out == op.inn,
      by~,
      "相鄰算子須首尾相接",
    )
  }
  let os = ops.copy()
  { ops: os, res: markov_closure_residual(os), }
}

///|
/// 複合（與前兩項張量）偏離列隨機的程度。
pub fn OpClosure::run(self : OpClosure) -> Double {
  self.res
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
  res : Double
}

///|
pub fn Yank::Yank(x : Int32) -> Yank raise IllFormed {
  require(x >= 1, by="trace", "線寬須 ≥ 1")
  { x, res: trace_yanking_residual(x), }
}

///|
pub fn Yank::run(self : Yank) -> Double {
  self.res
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
  self.res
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
  res : Double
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
  require(
    s.length() >= 1 && f.length() == s.length(),
    by~,
    "f 須定義在每個狀態上",
  )
  require(is_injective_map(f, via), by~, "f 須為到 via 的單射")
  require(g.length() == via, by~, "g 須定義在整個 via 上")
  require(is_injective_map(g, into), by~, "g 須為到 into 的單射")
  let d : Transport = {
    s: s.copy(),
    f: f.copy(),
    via,
    g: g.copy(),
    into,
    res: 0.0,
  }
  { ..d, res: transport_functorial_residual(d.f, d.via, d.g, d.into, d.s), }
}

///|
pub fn Transport::run(self : Transport) -> Double {
  self.res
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
  res : Double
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
  { s1, s2, s3, res: series_associative_residual(s1, s2, s3), }
}

///|
pub fn Series3::run(self : Series3) -> Double {
  self.res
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
  res : Double
}

///|
pub fn Flow::Flow(m : Kernel, s~ : Double, t~ : Double) -> Flow raise IllFormed {
  let a = square(m, by="flow")
  let d : Flow = { m: a, n: m.rows, s, t, res: 0.0, }
  { ..d, res: flow_semigroup_residual(d.m, d.n, d.s, d.t), }
}

///|
pub fn Flow::run(self : Flow) -> Double {
  self.res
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
  res : Double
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
  let d : DynCat = {
    s1: a1,
    s2: a2,
    t1: b1,
    t2: b2,
    n1: s1.rows,
    n2: t1.rows,
    res: 0.0,
  }
  {
    ..d,
    res: interchange_law_residual(d.s1, d.s2, d.t1, d.t2, d.n1, d.n2),
  }
}

///|
pub fn DynCat::run(self : DynCat) -> Double {
  self.res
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
  res : Array[Int32]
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
  let fs = f.copy()
  let os = obs.copy()
  { f: fs, obs: os, res: bisim_classes(bisim_self(fs, os, n), n), }
}

///|
/// 每個狀態所屬類的代表元（類中最小編號）。
pub fn Bisim::run(self : Bisim) -> Array[Int32] {
  self.res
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
  res : Double
}

///|
pub fn Sds::Sds(p : Stoch, s~ : Int32, t~ : Int32) -> Sds raise IllFormed {
  let by = "sds"
  require(p.dom() == p.cod(), by~, "須為自態射 X ⇝ X")
  require(
    s >= 0 && t >= 0 && s + t >= 0,
    by~,
    "步數須非負且總和不溢位",
  )
  let pk = p.kernel()
  { p: pk, s, t, res: chapman_kolmogorov_residual(pk, s, t), }
}

///|
pub fn Sds::run(self : Sds) -> Double {
  self.res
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
  res : Double
}

///|
pub fn Behav::Behav(inputs : Array[Array[Double]]) -> Behav raise IllFormed {
  require(
    inputs.length() >= 1 && inputs[0].length() >= 1,
    by="behav",
    "輸入流須非空",
  )
  let n = inputs[0].length()
  require(
    inputs.all(u => u.length() == n),
    by="behav",
    "每個時刻的輸入須同寬",
  )
  let ins = inputs.map(u => u.copy())
  { inputs: ins, res: behavior_identity_residual(ins[0].length(), ins), }
}

///|
pub fn Behav::run(self : Behav) -> Double {
  self.res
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
/// 沿分割把鏈壓成商鏈，主張缺陷不超過 tol。
struct Coarsen {
  k : Kernel
  part : Partition
  tol : Double
  res : Double
}

///|
pub fn Coarsen::Coarsen(
  k : Stoch,
  by~ : Partition,
  tol~ : Double = 1.0e-9,
) -> Coarsen raise IllFormed {
  require(
    k.dom() == by.n && k.cod() == by.n,
    by="coarsen",
    "鏈須定義在被分割的狀態上",
  )
  require(tol >= 0.0, by="coarsen", "容差須非負")
  let d : Coarsen = { k: k.kernel(), part: by, tol, res: 0.0, }
  { ..d, res: coarsening_residual(d.k, d.part), }
}

///|
/// 列 L¹ 缺陷 r₁ = ‖K·P − P·Ḡ‖，即任意初態推前一步的最壞誤差。
pub fn Coarsen::run(self : Coarsen) -> Double {
  self.res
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
  res : CgResult
}

///|
/// `basis` 是可行起點：欄獨立，且基本解非負。
pub fn ColGen::ColGen(
  lp : Lp,
  basis~ : Array[Int32],
  max_iter~ : Int32 = 64,
) -> ColGen raise IllFormed {
  let by = "colgen"
  require(max_iter >= 1, by~, "迭代上限須 ≥ 1")
  require(basis.length() == lp.m, by~, "基的大小須等於約束數")
  require(
    basis.all(j => j >= 0 && j < lp.n),
    by~,
    "基須由既有的欄組成",
  )
  require(
    @markov.rank_k(cg_basis_kernel(lp, basis)) == lp.m,
    by~,
    "基的欄須線性獨立",
  )
  let (_, xb, _) = cg_solve_basis(lp, basis)
  require(xb.all(x => x >= -1.0e-9), by~, "起始基須可行（x_B ≥ 0）")
  let d : ColGen = {
    lp,
    basis: basis.copy(),
    max_iter,
    res: CgResult::{
      x: [],
      y: [],
      obj: 0.0,
      iters: 0,
      optimal: false,
      unbounded: false,
      added: [],
    },
  }
  { ..d, res: cg_solve(d.lp, d.basis, d.max_iter), }
}

///|
pub fn ColGen::run(self : ColGen) -> CgResult {
  self.res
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
  Verdict::within(cg_certificate_gap(d.lp, r), tol=1.0e-8)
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
  let lag = (a, d) => OpenSys(ns=1, ni=1, no=1, a=[a], b=[1.0], c=[1.0], d=[d])
  // 同一類的狀態到各類的機率相同，故可精確聚併
  let lumpable = Stoch(
    Kernel::flat(rows=4, cols=4, [
      0.6, 0.2, 0.1, 0.1, 0.6, 0.2, 0.1, 0.1, 0.15, 0.15, 0.4, 0.3, 0.15, 0.15, 0.4,
      0.3,
    ]),
  )
  [
    Interchange(f~, g~, f2~, g2~),
    Plan((CBox(f2) * (CWire(3) * CBox(f))) & CTrace(2, CSwap(2, 2))),
    OpClosure([p, p]),
    Yank(3),
    Poly([2, 1]),
    [1.0, 2.0, 3.0] |> Transport(f=[0, 1, 2], via=4, g=[0, 1, 2, 3], into=5),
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
    lumpable |> Coarsen(by=Partition([0, 0, 1, 1])),
    Lp(a=[1.0, 1.0, 0.0, 0.0, 1.0, 1.0], b=[1.0, 1.0], c=[2.0, 1.0, 3.0])
    |> ColGen(basis=[0, 1]),
  ]
}
