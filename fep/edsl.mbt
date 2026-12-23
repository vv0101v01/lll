///|
/// 範疇3 eDSL：18 種語法（15 高階 + 3 底層；決策表見 docs/edsl.md §3）。
/// `BetheChain` 與 `LogTab` 本身就是領域型別，直接實作 `Syntax`。

///|
using @markov {
  type IllFormed,
  type Kernel,
  type Law,
  type Stoch,
  type Verdict,
  trait Notation,
  trait Syntax,
  require,
}

///|
/// 猜測的支撐須在 x ↦ μ(x)·o(y|x) 的支撐內，否則 F = +∞。
fn absolutely_continuous(q : Kernel, dominates : (Int32) -> Bool) -> Bool {
  for x in 0..<q.cols {
    if @markov.at(q, 0, x) > 0.0 && !dominates(x) {
      return false
    }
  }
  true
}

///|
/// 變分自由能 F = KL(q‖post) − ln ν。
struct Vfe {
  v : VarFree
  q : Kernel
  obs : Int32
}

///|
pub fn Vfe::Vfe(v : VarFree, guess~ : Law, obs~ : Int32) -> Vfe raise IllFormed {
  let by = "vfe"
  require(guess.size() == v.x, by~, "猜測須在隱狀態上")
  require(obs >= 0 && obs < v.y, by~, "觀測須在值域內")
  let q = guess.kernel()
  require(
    absolutely_continuous(q, x => {
      @markov.at(v.mu, 0, x) > 0.0 && @markov.at(v.o, x, obs) > 0.0
    }),
    by~,
    "猜測的支撐須在後驗支撐內（否則 F = +∞）",
  )
  { v, q, obs, }
}

///|
pub fn Vfe::run(self : Vfe) -> Double {
  vfe(self.v, self.q, self.obs)
}

///|
pub impl Notation for Vfe with fn notate(d, s) {
  s <+ "F[q | y=\{d.obs}], X=\{d.v.x}"
}

///|
pub impl Syntax for Vfe with fn sign(_) {
  Sign("vfe", cat=Fep, home="vfe", theorems="T3-vfe-1..2")
}

///|
pub impl Syntax for Vfe with fn judge(d) {
  Verdict::within(vfe_bound_residual(d.v, d.q, d.obs))
}

///|
/// 驚奇度 I(x) = −ln p(x)。
struct Surprise {
  p : Kernel
  at : Int32
}

///|
pub fn Surprise::Surprise(p : Law, at~ : Int32) -> Surprise raise IllFormed {
  require(at >= 0 && at < p.size(), by="surprise", "樣本點須在空間內")
  { p: p.kernel(), at, }
}

///|
pub fn Surprise::run(self : Surprise) -> Double {
  surprisal(self.p, self.at)
}

///|
pub impl Notation for Surprise with fn notate(d, s) {
  s <+ "−ln p(\{d.at})"
}

///|
pub impl Syntax for Surprise with fn sign(_) {
  Sign("surprise", cat=Fep, home="surprise", theorems="T3-sur-1")
}

///|
/// I ≥ 0 且 e^(−I) 復原機率。
pub impl Syntax for Surprise with fn judge(d) {
  let i = d.run()
  Verdict::holds(i >= 0.0) &
  Verdict::within((@math.exp(-i) - @markov.at(d.p, 0, d.at)).abs())
}

///|
/// 複雜度 KL(q‖μ)。
struct Complexity {
  v : VarFree
  q : Kernel
}

///|
pub fn Complexity::Complexity(
  v : VarFree,
  guess~ : Law,
) -> Complexity raise IllFormed {
  let by = "complex"
  require(guess.size() == v.x, by~, "猜測須在隱狀態上")
  let q = guess.kernel()
  require(
    absolutely_continuous(q, x => @markov.at(v.mu, 0, x) > 0.0),
    by~,
    "猜測的支撐須在先驗支撐內（否則 KL = +∞）",
  )
  { v, q, }
}

///|
pub fn Complexity::run(self : Complexity) -> Double {
  complexity(self.v, self.q)
}

///|
pub impl Notation for Complexity with fn notate(d, s) {
  s <+ "KL(q ‖ μ), X=\{d.v.x}"
}

///|
pub impl Syntax for Complexity with fn sign(_) {
  Sign("complex", cat=Fep, home="vfe", theorems="T3-vfe-2")
}

///|
/// 非負，且對每個可行的觀測 F = 複雜度 − 準確度。
pub impl Syntax for Complexity with fn judge(d) {
  let mut out = Verdict::holds(d.run() >= -1.0e-12)
  for y in 0..<d.v.y {
    if absolutely_continuous(d.q, x => @markov.at(d.v.o, x, y) > 0.0) {
      out = out & Verdict::within(vfe_decomp_residual(d.v, d.q, y))
    }
  }
  out
}

///|
fn require_act(b : Fep, act : Int32, by~ : String) -> Unit raise IllFormed {
  require(act >= 0 && act < b.na, by~, "動作須在 0..na")
}

///|
/// 預期自由能 G(a)。
struct Gfe {
  b : Fep
  act : Int32
}

///|
pub fn Gfe::Gfe(b : Fep, act~ : Int32) -> Gfe raise IllFormed {
  require_act(b, act, by="gfe")
  { b, act, }
}

///|
pub fn Gfe::run(self : Gfe) -> Double {
  g_expect(self.b, self.act)
}

///|
pub impl Notation for Gfe with fn notate(d, s) {
  s <+ "G(a=\{d.act}), S=\{d.b.s}, O=\{d.b.o}"
}

///|
pub impl Syntax for Gfe with fn sign(_) {
  Sign("gfe", cat=Fep, home="policy", theorems="T3-ef-1")
}

///|
/// G = E[C] − E[A]，且精確推斷下 G = E_Q[−ln ν]。
pub impl Syntax for Gfe with fn judge(d) {
  Verdict::within(g_decomp_residual(d.b, d.act)) &
  Verdict::within(g_collapse_residual(d.b, d.act))
}

///|
/// 認知價值（資訊增益）。
struct Value {
  b : Fep
  act : Int32
}

///|
pub fn Value::Value(b : Fep, act~ : Int32) -> Value raise IllFormed {
  require_act(b, act, by="value")
  { b, act, }
}

///|
pub fn Value::run(self : Value) -> Double {
  epistemic_value(self.b, self.act)
}

///|
pub impl Notation for Value with fn notate(d, s) {
  s <+ "I(S; O | a=\{d.act})"
}

///|
pub impl Syntax for Value with fn sign(_) {
  Sign("value", cat=Fep, home="policy", theorems="T3-val-1")
}

///|
pub impl Syntax for Value with fn judge(d) {
  Verdict::within(epistemic_identity_residual(d.b, d.act)) &
  Verdict::holds(d.run() >= -1.0e-12)
}

///|
/// 精度加權誤差 eᵀΓe。
struct Precision {
  gamma : Array[Double]
  err : Array[Double]
}

///|
pub fn Precision::Precision(
  gamma : Array[Double],
  err~ : Array[Double],
) -> Precision raise IllFormed {
  let by = "precision"
  require(
    gamma.length() >= 1 && gamma.length() == err.length(),
    by~,
    "Γ 與 e 須同長且非空",
  )
  require(gamma.all(g => g >= 0.0), by~, "精度須非負")
  { gamma: gamma.copy(), err: err.copy(), }
}

///|
pub fn Precision::run(self : Precision) -> Double {
  swe(self.gamma, self.err)
}

///|
pub impl Notation for Precision with fn notate(d, s) {
  s <+ "eᵀΓe, n=\{d.gamma.length()}"
}

///|
pub impl Syntax for Precision with fn sign(_) {
  Sign("precision", cat=Fep, home="precision", theorems="T3-prec-1..2")
}

///|
/// 等於白化誤差 √Γ·e 的平方長，且對精度縮放為線性。
pub impl Syntax for Precision with fn judge(d) {
  let total = d.run()
  let mut white = 0.0
  for i, g in d.gamma {
    let w = g.sqrt() * d.err[i]
    white = white + w * w
  }
  let scale = 1.0 + total.abs()
  Verdict::within((total - white).abs() / scale) &
  Verdict::within(
    (swe(d.gamma.map(g => 2.0 * g), d.err) - 2.0 * total).abs() / scale,
  )
}

///|
/// 高斯族 (m, σ²) 上的自然梯度步 F⁻¹g。
struct Fisher {
  grad : Array[Double]
  variance : Double
}

///|
pub fn Fisher::Fisher(
  grad : Array[Double],
  variance~ : Double,
) -> Fisher raise IllFormed {
  require(
    grad.length() == 2,
    by="fisher",
    "梯度須為 (∂m, ∂σ) 兩分量",
  )
  require(variance > 0.0, by="fisher", "變異數須為正")
  { grad: grad.copy(), variance, }
}

///|
pub fn Fisher::run(self : Fisher) -> Array[Double] {
  natural_step(fisher_gaussian(self.variance), self.grad)
}

///|
pub impl Notation for Fisher with fn notate(d, s) {
  s <+ "F(σ²=\{d.variance})⁻¹·g"
}

///|
pub impl Syntax for Fisher with fn sign(_) {
  Sign("fisher", cat=Fep, home="fisher", theorems="T3-fig-1")
}

///|
pub impl Syntax for Fisher with fn judge(d) {
  Verdict::within(natural_invariance_residual(d.variance, d.grad))
}

///|
/// 非平衡穩態：鏈在 at 處的熵產生率。
struct Ness {
  chain : Kernel
  at : Kernel
}

///|
pub fn Ness::Ness(chain : Stoch, at~ : Law) -> Ness raise IllFormed {
  require(chain.dom() == chain.cod(), by="ness", "鏈須為 X ⇝ X")
  require(at.size() == chain.dom(), by="ness", "分佈須在 X 上")
  { chain: chain.kernel(), at: at.kernel(), }
}

///|
pub fn Ness::run(self : Ness) -> Double {
  entropy_production_rate(self.at, self.chain)
}

///|
pub impl Notation for Ness with fn notate(d, s) {
  s <+ "EPR(π, \{d.chain})"
}

///|
pub impl Syntax for Ness with fn sign(_) {
  Sign("ness", cat=Fep, home="ness", theorems="T3-ness-1")
}

///|
/// at 確為穩態，且熵產生率非負。
pub impl Syntax for Ness with fn judge(d) {
  Verdict::within(stationary_residual(d.at, d.chain)) &
  Verdict::holds(d.run() >= 0.0)
}

///|
/// Fokker–Planck 平穩方程（漂移 −k·x、擴散 D）在等距網格上的檢驗。
struct FokkerPlanck {
  rho : Array[Double]
  step : Double
  drift : Double
  diffusion : Double
  tol : Double
}

///|
pub fn FokkerPlanck::FokkerPlanck(
  rho : Array[Double],
  step~ : Double,
  drift~ : Double = 1.0,
  diffusion~ : Double = 1.0,
  tol~ : Double = 1.0e-3,
) -> FokkerPlanck raise IllFormed {
  let by = "fp"
  require(rho.length() >= 3, by~, "網格至少 3 點")
  require(step > 0.0, by~, "網距須為正")
  require(drift > 0.0 && diffusion > 0.0, by~, "漂移與擴散係數須為正")
  require(tol > 0.0, by~, "容差須為正")
  { rho: rho.copy(), step, drift, diffusion, tol, }
}

///|
pub fn FokkerPlanck::run(self : FokkerPlanck) -> Double {
  fp_stationary_residual(self.rho, self.drift, self.diffusion, self.step)
}

///|
pub impl Notation for FokkerPlanck with fn notate(d, s) {
  s <+ "∂ₓ(\{d.drift}·x·ρ + \{d.diffusion}·∂ₓρ) = 0"
}

///|
pub impl Syntax for FokkerPlanck with fn sign(_) {
  Sign("fp", cat=Fep, home="fp", theorems="T3-fp-1..2")
}

///|
pub impl Syntax for FokkerPlanck with fn judge(d) {
  Verdict::within(d.run(), tol=d.tol)
}

///|
/// 廣義運動座標：由導數重構多項式在 t 的值。
struct GenCoord {
  coeffs : Array[Double]
  t : Double
}

///|
pub fn GenCoord::GenCoord(
  coeffs : Array[Double],
  t~ : Double,
) -> GenCoord raise IllFormed {
  require(coeffs.length() >= 1, by="gencoord", "多項式至少一項")
  { coeffs: coeffs.copy(), t, }
}

///|
pub fn GenCoord::run(self : GenCoord) -> Double {
  motion_reconstruct_residual(self.coeffs, self.t)
}

///|
pub impl Notation for GenCoord with fn notate(d, s) {
  s <+ "e^(\{d.t}·D)·x̃, 階 \{d.coeffs.length()}"
}

///|
pub impl Syntax for GenCoord with fn sign(_) {
  Sign("gencoord", cat=Fep, home="motion", theorems="T3-gm-1")
}

///|
pub impl Syntax for GenCoord with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 同步映射：以置換使兩條鏈共軛（窮舉，狀態數 ≤ 6）。
struct Sync {
  p : Kernel
  onto : Kernel
}

///|
pub fn Sync::Sync(p : Stoch, onto~ : Stoch) -> Sync raise IllFormed {
  let by = "sync"
  let n = p.dom()
  require(
    p.cod() == n && onto.dom() == n && onto.cod() == n,
    by~,
    "兩條鏈須同在 X ⇝ X",
  )
  require(n <= 6, by~, "窮舉上限 6 個狀態")
  { p: p.kernel(), onto: onto.kernel(), }
}

///|
pub fn Sync::run(self : Sync) -> Array[Int32]? {
  find_sync(self.p, self.onto)
}

///|
pub impl Notation for Sync with fn notate(d, s) {
  s <+ "∃h : h·P = Q·h, P : \{d.p}"
}

///|
pub impl Syntax for Sync with fn sign(_) {
  Sign("sync", cat=Fep, home="sync", theorems="T3-sync-1")
}

///|
pub impl Syntax for Sync with fn judge(d) {
  match d.run() {
    Some(h) => Verdict::within(sync_residual(h, d.p, d.onto))
    None => Verdict::holds(false)
  }
}

///|
/// 預測編碼：梯度下降 steps 步後與閉式後驗的差。
struct PredCoding {
  p : PCParams
  y : Double
  steps : Int32
  rate : Double
}

///|
pub fn PredCoding::PredCoding(
  p : PCParams,
  y~ : Double,
  steps~ : Int32 = 2000,
  rate~ : Double = 0.15,
) -> PredCoding raise IllFormed {
  require(
    steps >= 1 && rate > 0.0,
    by="pc",
    "步數須 ≥ 1、步長須為正",
  )
  { p, y, steps, rate, }
}

///|
pub fn PredCoding::run(self : PredCoding) -> Double {
  pc_convergence_residual(self.p, self.y, self.steps, self.rate)
}

///|
pub impl Notation for PredCoding with fn notate(d, s) {
  s <+ "x ← x − \{d.rate}·∇F ×\{d.steps}, y=\{d.y}"
}

///|
pub impl Syntax for PredCoding with fn sign(_) {
  Sign("pc", cat=Fep, home="pc", theorems="T3-pc-1")
}

///|
pub impl Syntax for PredCoding with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 樹上貝特自由能與 −ln Z 的差。
pub fn BetheChain::run(self : BetheChain) -> Double {
  bethe_exactness_residual(self)
}

///|
pub impl Notation for BetheChain with fn notate(c, s) {
  s <+ "F_Bethe(u₀—u₁—u₂), k=\{c.k}"
}

///|
pub impl Syntax for BetheChain with fn sign(_) {
  Sign("bethe", cat=Fep, home="bethe", theorems="T3-bf-1..2")
}

///|
pub impl Syntax for BetheChain with fn judge(c) {
  Verdict::within(c.run()) & Verdict::holds(bethe_variation_witness(c, 0.5))
}

///|
/// 就地 y ← a·x + y；緩衝在 `run` 才出現。
struct Scratch {
  a : Double
}

///|
pub fn Scratch::Scratch(a : Double) -> Scratch {
  { a, }
}

///|
pub fn Scratch::run(
  self : Scratch,
  x : Array[Double],
  into~ : Array[Double],
) -> Unit raise IllFormed {
  require(x.length() == into.length(), by="scratch", "x 與輸出面須同長")
  axpy_into(self.a, x, into)
}

///|
pub impl Notation for Scratch with fn notate(d, s) {
  s <+ "y += \{d.a}·x"
}

///|
pub impl Syntax for Scratch with fn sign(_) {
  Sign("scratch", cat=Fep, tier=Low, home="perf", theorems="T3-pf-1")
}

///|
/// 就地 = 參考；x 與 y 為同一陣列時亦然。
pub impl Syntax for Scratch with fn judge(d) {
  let (x, y) = ([1.0, -2.0, 0.5], [3.0, 0.25, -1.0])
  Verdict::within(axpy_scratch_residual(d.a, x, y, false)) &
  Verdict::within(axpy_scratch_residual(d.a, x, x, true))
}

///|
/// 查表求 ln x。
pub fn LogTab::run(self : LogTab, x : Double) -> Double raise IllFormed {
  require(x > 0.0, by="logtab", "對數定義域為正實數")
  logtab_eval(self, x)
}

///|
pub impl Notation for LogTab with fn notate(t, s) {
  s <+ "ln on [\{t.lo}, \{logtab_hi(t)}] / \{t.tab.length()}"
}

///|
pub impl Syntax for LogTab with fn sign(_) {
  Sign("logtab", cat=Fep, tier=Low, home="perf", theorems="T3-pf-2")
}

///|
/// 實測誤差不超過理論界 h²/(8a²)；缺口為超出量。
pub impl Syntax for LogTab with fn judge(t) {
  Verdict::within(logtab_max_error(t) - logtab_error_bound(t), tol=1.0e-12)
}

///|
/// 對稱矩陣的下三角列優先半存儲；階數由長度推得。
struct SyPack {
  packed : Array[Double]
  n : Int32
}

///|
pub fn SyPack::SyPack(packed : Array[Double]) -> SyPack raise IllFormed {
  let mut n = 1
  while sypack_len(n) < packed.length() {
    n = n + 1
  }
  require(
    sypack_len(n) == packed.length(),
    by="sypack",
    "長度須為三角數 n(n+1)/2",
  )
  { packed: packed.copy(), n, }
}

///|
pub fn SyPack::run(
  self : SyPack,
  x : Array[Double],
) -> Array[Double] raise IllFormed {
  require(x.length() == self.n, by="sypack", "向量長度須等於階數")
  sypack_matvec(self.packed, self.n, x)
}

///|
pub impl Notation for SyPack with fn notate(d, s) {
  s <+ "Sym(\{d.n})·x"
}

///|
pub impl Syntax for SyPack with fn sign(_) {
  Sign("sypack", cat=Fep, tier=Low, home="perf", theorems="T3-pf-3")
}

///|
/// 展開成稠密矩陣再打包，與稠密 matvec 等值。
pub impl Syntax for SyPack with fn judge(d) {
  let full = Array::makei(d.n * d.n, t => {
    let (i, j) = (t / d.n, t % d.n)
    let (hi, lo) = if i >= j { (i, j) } else { (j, i) }
    d.packed[sypack_len(hi) + lo]
  })
  let probe = Array::makei(d.n, i => 1.0 - 0.5 * i.to_double())
  Verdict::holds(sypack_pack(full, d.n) == d.packed) &
  Verdict::within(sypack_matvec_residual(full, d.n, probe))
}

///|
/// 融合層在對偶空間的一步：儲存 store 沿 onto 的列空間最速下降。
struct NtfFree {
  k : Kernel
  store : Kernel
  onto : Kernel
}

///|
pub fn NtfFree::NtfFree(
  k : Kernel,
  store~ : Kernel,
  onto~ : Kernel,
) -> NtfFree raise IllFormed {
  let by = "ntf_free"
  require(
    store.rows == k.rows && store.cols == k.cols,
    by~,
    "儲存須與 K 同形",
  )
  require(onto.cols == k.cols, by~, "基底須為 r×cols")
  { k, store, onto, }
}

///|
/// （更新後儲存, 更新前誤差, 更新後誤差）。
pub fn NtfFree::run(self : NtfFree) -> (Kernel, Double, Double) {
  ntf_free_step(self.k, self.store, self.onto)
}

///|
pub impl Notation for NtfFree with fn notate(d, s) {
  s <+ "T ← T + η*·(K−T)QᵀQ, K : \{d.k}"
}

///|
pub impl Syntax for NtfFree with fn sign(_) {
  Sign("ntf_free", cat=Fep, home="ntf_free", theorems="T-ntf-free-1..3")
}

///|
/// 誤差不增，且配對恆等式 ⟨PE,E⟩ = ‖PE‖² 成立（須 onto 為正交基底）。
pub impl Syntax for NtfFree with fn judge(d) {
  let (_, before, after) = d.run()
  let e = Kernel(rows=d.k.rows, cols=d.k.cols, (i, j) => {
    @markov.at(d.k, i, j) - @markov.at(d.store, i, j)
  })
  Verdict::within(after - before) &
  Verdict::within(ntf_free_pairing_residual(e, d.onto))
}

///|
/// 快慢奴役：序參數（慢，前 rank 個模態）役使快變量。
struct Slave {
  a : Array[Double]
  rank : Int32
  fast : Double
  slow : Double
  dt : Double
  steps : Int32
}

///|
pub fn Slave::Slave(
  a : Array[Double],
  rank~ : Int32,
  fast~ : Double = 50.0,
  slow~ : Double = 0.5,
  dt~ : Double = 1.0e-3,
  steps~ : Int32 = 3000,
) -> Slave raise IllFormed {
  let by = "ntf_slave"
  require(rank >= 0 && rank <= a.length(), by~, "序參數個數須在 0..|a|")
  require(slow >= 0.0 && fast >= slow, by~, "速率須 fast ≥ slow ≥ 0")
  require(dt > 0.0 && steps >= 0, by~, "步長須為正、步數須非負")
  { a: a.copy(), rank, fast, slow, dt, steps, }
}

///|
/// （役使誤差, 絕熱界, 自由能上升量）。
pub fn Slave::run(self : Slave) -> (Double, Double, Double) {
  let { a, rank, fast, slow, dt, steps, } = self
  let st = @optics.slave_run(
    @optics.SlaveSys(a, rank~, fast~, slow~, dt~),
    steps,
  )
  (
    @optics.slave_error(st),
    @optics.slave_adiabatic_bound(st),
    @optics.slave_lyapunov_violation(st),
  )
}

///|
pub impl Notation for Slave with fn notate(d, s) {
  s <+ "ḟ=\{d.fast}(a−f), ṡ=\{d.slow}(a−s), r=\{d.rank}/\{d.a.length()}"
}

///|
pub impl Syntax for Slave with fn sign(_) {
  Sign("ntf_slave", cat=Fep, home="optics/ntf_slave", theorems="T-ntf-2ts-1..5")
}

///|
/// 自由能單調下降，且役使誤差不超過絕熱界。
pub impl Syntax for Slave with fn judge(d) {
  let (err, bound, rise) = d.run()
  Verdict::within(rise, tol=1.0e-12) & Verdict::within(err - bound, tol=1.0e-12)
}

///|
/// 主張成立的樣本，每種語法一個；`length()` 即語法種數。
pub fn gallery() -> Array[&Syntax] raise IllFormed {
  let mu = Law::of([0.3, 0.4, 0.3])
  let q = Law::of([0.5, 0.2, 0.3])
  let o = @markov.random_kernel(3, 3, 777)
  let v = VarFree(prior=mu.kernel(), likelihood=o)
  let b = Fep(prior=mu.kernel(), likes=[o], pref=@markov.uniform(3))
  let cycle = Stoch(
    Kernel::flat(rows=3, cols=3, [0.7, 0.2, 0.1, 0.1, 0.7, 0.2, 0.2, 0.1, 0.7]),
  )
  let k = @markov.random_kernel(4, 4, 611)
  let (_, basis) = @optics.ntf_project_store(k, 2)
  let flat = [1.0, 0.5, 0.5, 1.0]
  [
    v |> Vfe(guess=q, obs=0),
    mu |> Surprise(at=1),
    v |> Complexity(guess=q),
    b |> Gfe(act=0),
    b |> Value(act=0),
    [1.0, 2.0] |> Precision(err=[0.5, -0.5]),
    [1.0, 0.4] |> Fisher(variance=2.0),
    cycle |> Ness(at=Law(stationary(cycle.kernel()))),
    ou_stationary_grid(1.0, 1.0, 401, 4.0) |> FokkerPlanck(step=0.02),
    [1.0, 2.0, 3.0] |> GenCoord(t=0.5),
    cycle |> Sync(onto=Stoch(conjugate(cycle.kernel(), [1, 2, 0]))),
    PCParams(m0=1.0, p0=2.0, a=0.8, q=1.5, r=0.5) |> PredCoding(y=2.5),
    BetheChain(u0=[1.0, 2.0], u1=[1.0, 1.0], u2=[0.5, 1.0], p01=flat, p12=flat),
    Scratch(0.5),
    LogTab(lo=1.0, hi=2.0, n=64),
    SyPack([1.0, 0.5, 2.0]),
    k |> NtfFree(store=Kernel(rows=4, cols=4, (_, _) => 0.0), onto=basis),
    [2.0, 1.0, 0.5, 0.25] |> Slave(rank=2),
  ]
}
