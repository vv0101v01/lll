///|
/// 底層語法（20 種）：零拷貝視圖、佈局、快取、分塊、稀疏與 V128 融合乘加。
/// 只依賴 `markov/`；五範疇的高階語法建在它之上。`Sign::cat` 仍記錄各語法所屬範疇。
/// `Envelope`、`LogTab` 本身就是領域型別，直接實作 `Syntax`。

///|
using @markov {
  type Cat,
  type IllFormed,
  type Kernel,
  type Verdict,
  trait Notation,
  trait Syntax,
  at,
  compose,
  contiguous_buf,
  copy,
  discard,
  idn,
  is_contiguous,
  matmul,
  max_diff,
  max_err,
  pair,
  probe,
  probed,
  require,
  subkernel,
  tensor,
  transpose,
}

///|
/// 圖重寫：對已通過型別推導的表達式套用保義規則至不動點。
struct Rewrite {
  e : Expr
  res : Expr
}

///|
/// 型別推導失敗（合成不接、配對輸入不同）即拒絕建構。
pub fn Rewrite::Rewrite(e : Expr) -> Rewrite raise IllFormed {
  ignore(infer(e))
  { e, res: optimize(e), }
}

///|
pub fn Rewrite::run(self : Rewrite) -> Expr {
  self.res
}

///|
pub impl Notation for Rewrite with fn notate(d, s) {
  s <+ "⟦\{d.e}⟧"
}

///|
pub impl Syntax for Rewrite with fn sign(_) {
  @markov.Sign(
    "rewrite",
    cat=Markov,
    tier=Low,
    home="rewrite",
    theorems="T-rw-1..3",
  )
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
  @markov.Sign(
    "view",
    cat=Markov,
    tier=Low,
    home="zerocopy",
    theorems="T-zc-1..3",
  )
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
  @markov.Sign(
    "reinterpret",
    cat=Markov,
    tier=Low,
    home="zerocopy",
    theorems="T-zc-4",
  )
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
  self.res
}

///|
pub impl Notation for Envelope with fn notate(e, s) {
  s <+ "\{e.port.name()} ⇄ [\{e.off}:]"
}

///|
pub impl Syntax for Envelope with fn sign(_) {
  @markov.Sign(
    "zshare",
    cat=Markov,
    tier=Low,
    home="envelope",
    theorems="T-zc-5",
  )
}

///|
pub impl Syntax for Envelope with fn judge(e) {
  Verdict::holds(e.run())
}

///|
/// 快取行走訪：位址序列、每行元素數、LRU 窗口。
struct CacheLine {
  trace : Array[Double]
  lines : Int32
  window : Int32
  res : (Double, Double)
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
  let ts = trace.copy()
  { trace: ts, lines, window, res: cl_stats(ts, lines, window), }
}

///|
/// （命中率, 未命中率）。
pub fn CacheLine::run(self : CacheLine) -> (Double, Double) {
  self.res
}

///|
pub impl Notation for CacheLine with fn notate(d, s) {
  s <+ "walk(\{d.trace.length()}) / line \{d.lines} × LRU \{d.window}"
}

///|
pub impl Syntax for CacheLine with fn sign(_) {
  @markov.Sign("cl", cat=Optics, tier=Low, home="cache", theorems="T2-pf-1")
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
  @markov.Sign("dma", cat=Optics, tier=Low, home="cache", theorems="T2-pf-2")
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
  @markov.Sign("db", cat=Optics, tier=Low, home="cache", theorems="T2-pf-3")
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
/// 分塊融合投影（tile×tile）。
struct NtfPack {
  k : Kernel
  q : Kernel
  tile : Int32
  res : Double
}

///|
pub fn NtfPack::NtfPack(
  k : Kernel,
  onto~ : Kernel,
  tile~ : Int32 = 4,
) -> NtfPack raise IllFormed {
  require(onto.cols == k.cols, by="ntf_pack", "基底須為 r×cols")
  require(tile >= 1, by="ntf_pack", "分塊大小須 ≥ 1")
  let d : NtfPack = { k: k.snapshot(), q: onto.snapshot(), tile, res: 0.0, }
  { ..d, res: block_project_residual(d.k, d.q, d.tile), }
}

///|
/// 分塊與樸素投影的最大差。
pub fn NtfPack::run(self : NtfPack) -> Double {
  self.res
}

///|
pub impl Notation for NtfPack with fn notate(d, s) {
  s <+ "K·QᵀQ / \{d.tile}×\{d.tile}, K : \{d.k}"
}

///|
pub impl Syntax for NtfPack with fn sign(_) {
  @markov.Sign("ntf_pack", cat=Optics, tier=Low, home="fma", theorems="T-ntf-9")
}

///|
pub impl Syntax for NtfPack with fn judge(d) {
  Verdict::within(d.run())
}

///|
/// 不物化張量，直接在因式層算 xᵀ·(U·Σ·Q)·y。
struct NtfTcore {
  core : TCore
  x : Array[Double]
  y : Array[Double]
  res : (Double, Double)
}

///|
pub fn NtfTcore::NtfTcore(
  core : TCore,
  x~ : Array[Double],
  y~ : Array[Double],
) -> NtfTcore raise IllFormed {
  require(
    x.length() == core.rows && y.length() == core.cols,
    by="ntf_tcore",
    "x、y 長度須為 rows、cols",
  )
  let d : NtfTcore = { core, x: x.copy(), y: y.copy(), res: (0.0, 0.0), }
  let dense = tcore_materialize(d.core)
  {
    ..d,
    res: (
      tcore_quad_residual(d.core, dense, d.x, d.y),
      tcore_traffic_ratio(d.core),
    ),
  }
}

///|
/// （與物化參考的相對差, 搬運量比）。
pub fn NtfTcore::run(self : NtfTcore) -> (Double, Double) {
  self.res
}

///|
pub impl Notation for NtfTcore with fn notate(d, s) {
  s <+ "xᵀ(U·Σ·Q)y, \{d.core.rows}×\{d.core.cols}, bond \{d.core.n}"
}

///|
pub impl Syntax for NtfTcore with fn sign(_) {
  @markov.Sign(
    "ntf_tcore",
    cat=Optics,
    tier=Low,
    home="tcore",
    theorems="T-ntf-tcore-1..4",
  )
}

///|
pub impl Syntax for NtfTcore with fn judge(d) {
  Verdict::within(d.run().0)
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
  @markov.Sign("scratch", cat=Fep, tier=Low, home="table", theorems="T3-pf-1")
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
  @markov.Sign("logtab", cat=Fep, tier=Low, home="table", theorems="T3-pf-2")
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
  @markov.Sign("sypack", cat=Fep, tier=Low, home="table", theorems="T3-pf-3")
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
/// 分塊稀疏 matvec：保留稠密來源，因此能驗證壓縮沒有漏塊。
struct BlockSparse {
  full : Array[Double]
  n : Int32
  block : Int32
  bsr : Bsr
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
  let fs = full.copy()
  { full: fs, n, block, bsr: Bsr(fs, n~, block~), }
}

///|
pub fn BlockSparse::run(
  self : BlockSparse,
  x : Array[Double],
) -> Array[Double] raise IllFormed {
  require(x.length() == self.n, by="bsr", "向量長度須等於 n")
  bsr_matvec(self.bsr, x)
}

///|
pub impl Notation for BlockSparse with fn notate(d, s) {
  s <+ "BSR(\{d.n}×\{d.n} / \{d.block})·x"
}

///|
pub impl Syntax for BlockSparse with fn sign(_) {
  @markov.Sign("bsr", cat=Sheaf, tier=Low, home="sparse", theorems="T4-pf-1")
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
  res : Array[Double]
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
  let ds = dag.map(xs => xs.copy())
  let ws = weight.map(xs => xs.copy())
  let bs = bias.copy()
  let vs = value.copy()
  let updated = vs.copy()
  updated[set.0] = set.1
  let res = dirty_recompute(ds, ws, bs, updated, set.0)
  { dag: ds, weight: ws, bias: bs, value: vs, set, res, }
}

///|
/// 更新後的全部節點值。
pub fn Dirty::run(self : Dirty) -> Array[Double] {
  self.res
}

///|
pub impl Notation for Dirty with fn notate(d, s) {
  s <+ "v\{d.set.0} ← \{d.set.1}, |V|=\{d.dag.length()}"
}

///|
pub impl Syntax for Dirty with fn sign(_) {
  @markov.Sign("dirty", cat=Sheaf, tier=Low, home="sparse", theorems="T4-pf-2")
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
  zsub(v, self.at, self.len, 1)
}

///|
pub impl Notation for ZSlice with fn notate(d, s) {
  s <+ "v[\{d.at}:+\{d.len}]"
}

///|
pub impl Syntax for ZSlice with fn sign(_) {
  @markov.Sign("zview", cat=Sheaf, tier=Low, home="sparse", theorems="T4-pf-3")
}

///|
/// 在探針視圖上：讀值對位、偏移相加，且改底層即時可見。
pub impl Syntax for ZSlice with fn judge(d) {
  let base = Array::makei(d.at + d.len + 1, i => i.to_double())
  let v = ZView(base, off=1, len=d.at + d.len)
  let sub = zsub(v, d.at, d.len, 1)
  // base[k] = k，故第 i 格應為 1 + at + i
  let mut read = 0.0
  for i in 0..<d.len {
    let want = (1 + d.at + i).to_double()
    read = @markov.max_err(read, (zget(sub, i) - want).abs())
  }
  let hop = zview_compose_residual(v, d.at, d.len)
  let out = Verdict::within(read) & Verdict::within(hop)
  if d.len == 0 {
    return out
  }
  out &
  Verdict::holds(zview_alias_witness(sub, 0, -7.0) && base[d.at + 1] < 0.0)
}

///|
/// 熱點駐留：把存取最頻繁的 cap 個位址留在片上。
struct Sram {
  seq : Array[Int32]
  addrs : Int32
  cap : Int32
  res : Int32
}

///|
pub fn Sram::Sram(
  seq : Array[Int32],
  addrs~ : Int32,
  cap~ : Int32,
) -> Sram raise IllFormed {
  require(addrs >= 1 && cap >= 0, by="sram", "須有位址，且容量非負")
  require(seq.all(a => a >= 0 && a < addrs), by="sram", "位址須在範圍內")
  let ss = seq.copy()
  { seq: ss, addrs, cap, res: sram_saved_accesses(ss, addrs, cap), }
}

///|
/// 省下的 DRAM 存取數。
pub fn Sram::run(self : Sram) -> Int32 {
  self.res
}

///|
pub impl Notation for Sram with fn notate(d, s) {
  s <+ "pin\{d.cap} / \{d.addrs}, |trace|=\{d.seq.length()}"
}

///|
pub impl Syntax for Sram with fn sign(_) {
  @markov.Sign("sram", cat=Ops, tier=Low, home="tile", theorems="T5-sram-1")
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
  h : (Double) -> Double // 建構時組好的融和函式；run 只套用
}

///|
/// 在 `probe` 上比對兩趟與一趟；探針須落在 f、g 的定義域。
pub fn Fuse::Fuse(
  f : (Double) -> Double,
  after~ : (Double) -> Double,
  probe~ : Array[Double] = [0.5, 1.0, 2.0, 3.0],
) -> Fuse raise IllFormed {
  require(probe.length() >= 1, by="fuse", "至少一個探針")
  { f, g: after, probe: probe.copy(), h: v => after(f(v)), }
}

///|
pub fn Fuse::run(self : Fuse, x : Array[Double]) -> Array[Double] {
  x.map(self.h)
}

///|
pub impl Notation for Fuse with fn notate(d, s) {
  s <+ "map(g∘f) = map g ∘ map f, |probe|=\{d.probe.length()}"
}

///|
pub impl Syntax for Fuse with fn sign(_) {
  @markov.Sign("fuse", cat=Ops, tier=Low, home="tile", theorems="T5-fuse-1")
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
  @markov.Sign("tile", cat=Ops, tier=Low, home="tile", theorems="T5-tile-1")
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
  @markov.Sign("pim", cat=Ops, tier=Low, home="tile", theorems="T5-pim-1")
}

///|
/// 探針比 2·banks 多一個元素，故各 bank 負載不均；值為整數，加法無捨入。
pub impl Syntax for Pim with fn judge(d) {
  let x = Array::makei(2 * d.banks + 1, i => (i % 9 - 3).to_double())
  Verdict::within(pim_sum_residual(x, d.banks))
}

///|
/// 融合投影 K·QᵀQ 的排程：分塊加 V128 融合乘加。
struct NtfSched {
  k : Kernel
  q : Kernel
  tile : Int32
  res : (Double, Double)
}

///|
pub fn NtfSched::NtfSched(
  k : Kernel,
  onto~ : Kernel,
  tile~ : Int32 = 4,
) -> NtfSched raise IllFormed {
  require(onto.cols == k.cols, by="ntf_sched", "基底須為 r×cols")
  require(tile >= 1, by="ntf_sched", "分塊大小須 ≥ 1")
  let d : NtfSched = {
    k: k.snapshot(),
    q: onto.snapshot(),
    tile,
    res: (0.0, 0.0),
  }
  {
    ..d,
    res: (
      ntf_sched_residual(d.k, d.q, d.tile),
      ntf_sched_lane_coverage(d.k.cols),
    ),
  }
}

///|
/// （與樸素投影的最大差, V128 lane 覆蓋率）。
pub fn NtfSched::run(self : NtfSched) -> (Double, Double) {
  self.res
}

///|
pub impl Notation for NtfSched with fn notate(d, s) {
  s <+ "V128(K·QᵀQ) / \{d.tile}, K : \{d.k}"
}

///|
pub impl Syntax for NtfSched with fn sign(_) {
  @markov.Sign(
    "ntf_sched",
    cat=Ops,
    tier=Low,
    home="fma",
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
  let f = @markov.random_kernel(3, 4, 101)
  let k = @markov.random_kernel(4, 4, 611)
  let q = @markov.orth_factor(k).1
  let core = TCore(
    [2.0, 0.5],
    u=subkernel(transpose(q), 0, 0, 4, 2),
    q=subkernel(q, 0, 0, 2, 4),
  )
  [
    Rewrite(EId(4) * EAtom(f)),
    View(row=1),
    Reinterpret(rows=3, cols=4),
    iface_release(@markov.random_kernel(2, 3, 189)),
    [0.0, 8.0, 16.0, 24.0] |> CacheLine(lines=2, window=2),
    Dma(off=1, len=6, stage=4),
    DoubleBuffer(3),
    k |> NtfPack(onto=q),
    core |> NtfTcore(x=[1.0, 0.0, 0.0, 0.0], y=[0.0, 1.0, 0.0, 0.0]),
    Scratch(0.5),
    LogTab(lo=1.0, hi=2.0, n=64),
    SyPack([1.0, 0.5, 2.0]),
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
    [0, 1, 0, 1, 1] |> Sram(addrs=2, cap=1),
    Fuse(x => x + 1.0, after=x => x * 2.0),
    Tile(2),
    Pim(2),
    k |> NtfSched(onto=q, tile=2),
  ]
}
