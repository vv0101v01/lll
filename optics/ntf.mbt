///|
using @markov {
  type Kernel,
  at,
  fro2,
  inner_m,
  matmul,
  max_diff,
  orth_factor,
  subkernel,
  transpose,
}

///|
/// ================================================================
/// 神經張量融合層（Neural Tensor Fusion Layer, NTF）
/// ---------------------------------------------------------------
/// 定位：本層屬於**範疇2（雙向光學）**，不另開新範疇。
/// 它新增的是一條「學習 → 儲存」通道：
///     自由能最小化在低維譜上快速高效學習（收縮、補全）
///       → 奇異值自動補全後正交投影（orthogonal projection）
///       → 落到 bond 受限張量網絡（neural tensor）作為長期儲存。
/// 動機：自由能單獨學習必然容量不足（譜收縮，Σσ* ≤ Σa）；而張量儲存容量
/// 受 bond 維度限制。兩者互補：以自由能縮短學習時間與算力，以正交投影
/// 保住容量（投影後模態能量精確守恆），並以 δ-截斷給出「恰當的張量網絡
/// 維度」。
///
/// 計算機抽象導出的定理（證明與討論見 docs/theory.md §30e）：
///   T-ntf-1【強凸自由能譜】
///     F(σ) = ½(σ − a)² + λ ln(σ + w)，σ ≥ 0，寬度 w = max(ε, √(2λ))。
///     F″ = 1 − λ/(σ+w)² ≥ ½，故極小唯一且為全域極小：
///         σ* = ½[(a − w) + √((a + w)² − 4λ)]（a > λ/w），否則 0。
///     σ* 對 a 為 2-Lipschitz、對 √λ 為 2√2-Lipschitz，湮滅門檻 a = λ/w 處連續；
///     判別式 ≥ w²/4 恆成立，導數 1/√disc 不會發散。λ = 0 ⇒ σ* = a。
///     （w 固定為 ε 時，λ > ε² 即失去凸性：駐點在 λ_c = (a+ε)²/4 消失，解由
///     (a−ε)/2 跳到 0，且跳變前它已不是全域極小。）
///   T-ntf-2【等變補全】
///     群 O(m)×O(n) 以 K ↦ AKBᵀ 作用。K 的穩定子含所有只轉動未觀測補空間的
///     (A, B)；取 A = −1 於補空間即知：任何等變映射 Φ 必有 P_L⊥Φ(K) = 0 =
///     Φ(K)P_R⊥。所以**沒有**非零的等變確定性補全——標準基補方向不行，
///     α(I − UUᵀ) 也不行（它只對同時共軛 K ↦ AKAᵀ 等變）。
///     能補的是二階矩：未觀測能量 E 記為補空間區塊上的各向同性變異數
///         Var⟨x, Δy⟩ = E/((m−r)(n−r)) · ‖P_L⊥x‖²‖P_R⊥y‖²，
///     期望值不動、E‖K̂ + Δ‖² = ‖K̂‖² + E，且整個分佈等變。
///   T-ntf-3【正交投影儲存】
///     P = QᵀQ（Q 行正交）滿足 P² = P、Pᵀ = P 與 ⟨K − PK, PK⟩ = 0；
///     rank(K) ≤ Q.rows ⇒ ‖PK − K‖ = 0（無損儲存）。
///   T-ntf-4【容量恢復】自由能階段（λ > 0）容量比 ρ_F < 1（缺口 > 0）；
///     經投影儲存後 ρ_P = ‖PK‖²/‖K‖² = 1（缺口歸零）。
///   T-ntf-5【張量網絡維度】展開秩引理：d 模態張量之第 k 展開秩即 bond
///     下界；δ-截斷取最小 r 使尾譜能量 ≤ δ·總能量。參數量
///     Σ_k r_{k−1} n_k r_k < Π_k n_k（嚴格節省）。
///   T-ntf-6【對偶空間伴隨步】正交投影自伴：⟨PE, E⟩ = ‖PE‖²；
///     最優步長 η* = ⟨PE, E⟩/‖PE‖² 使殘差嚴格下降，
///     且 E ∈ range(P) ⇔ 一步歸零。
///   T-ntf-7【商空間壓縮】rank-r 截斷滿足 Eckart–Young 精確式
///     ‖K − K_r‖²_F = Σ_{i>r} σ_i²；K ↦ K_r 即商映射 X ↠ X/ker 之代表。
///   T-ntf-8【三演算法同構】正交 A1／對偶 A2／商 A3 三路徑對同一 rank-r
///     目標之重建殘差一致（差 < 1e-12）。
///   T-ntf-9【底層等值】V128 f64x2 FMA 內積與純量參考實作殘差 < 1e-12
///     （相對），且分塊融合投影與 naive 投影等值。
///
/// 三種空間 → 三種演算法（計算機抽象：定理的正交／對偶／商特化）：
///   A1 正交空間 orth_store —— 修正 Gram–Schmidt + 投影儲存（ntf_project_store）
///   A2 對偶空間 dual_step  —— 伴隨回投 + 最優步長（ntf_dual_step）
///   A3 商空間   quot_compress —— 譜截斷 = 商化（ntf_quot_compress）

///|
/// ---------- 1. 譜分解（單側 Jacobi） ----------
/// 緊緻奇異值分解 K = U·diag(s)·Vᵀ，s 降冪、長度 min(rows, cols)。
/// 只有非零模態（σ > 1e-12·σ_max）才有方向：u 為 rows×r、vt 為 r×cols，r = 數值秩。
/// 零模態的方向沒有定義，故不給。
pub struct Spectrum {
  s : Array[Double]
  u : Kernel
  vt : Kernel
}

///|
/// 數值秩（零矩陣記 1：保留一個 σ = 0 的占位方向，不影響任何量）。
pub fn Spectrum::rank(self : Spectrum) -> Int32 {
  self.vt.rows
}

///|
fn dot_rows(w : Array[Double], n : Int32, p : Int32, q : Int32) -> Double {
  @edsl_low.dot_range_v128(w, p * n, w, q * n, n)
}

///|
/// 兩列旋轉 (w_p, w_q) ← (c·w_p − s·w_q, s·w_p + c·w_q)。
fn rotate_rows(
  w : Array[Double],
  n : Int32,
  p : Int32,
  q : Int32,
  c : Double,
  s : Double,
) -> Unit {
  for k in 0..<n {
    let (x, y) = (w[p * n + k], w[q * n + k])
    w[p * n + k] = c * x - s * y
    w[q * n + k] = s * x + c * y
  }
}

///|
/// 單側 Jacobi（Hestenes）SVD：直接旋轉 K 較短一側的列使其兩兩正交，
/// 不形成 KKᵀ，故小奇異值不因平方而失去精度（條件數 10¹⁰ 仍可分辨）。
pub fn svd_small(k : Kernel) -> Spectrum {
  // 令 X 為較短側在列的矩陣（K 或 Kᵀ）；旋轉累積於 r，恆有 w = r·X
  let wide = k.rows <= k.cols
  let x = if wide { k } else { transpose(k) }
  let (m, n) = (x.rows, x.cols)
  let scale = @edsl_low.zc_max_abs(x)
  if scale == 0.0 {
    let u = Kernel(rows=k.rows, cols=1, (i, _) => if i == 0 { 1.0 } else { 0.0 })
    let vt = Kernel(rows=1, cols=k.cols, (_, c) => {
      if c == 0 {
        1.0
      } else {
        0.0
      }
    })
    return { s: Array::make(m, 0.0), u, vt, }
  }
  let w = Array::makei(m * n, t => at(x, t / n, t % n) / scale)
  let r = Array::makei(m * m, t => if t / m == t % m { 1.0 } else { 0.0 })
  let tol = 4.0e-16 * n.to_double() // 內積本身的捨入量級
  let mut moved = true
  let mut sweep = 0
  while moved {
    if sweep >= 64 {
      abort("svd_small: Jacobi sweeps did not converge")
    }
    sweep += 1
    moved = false
    for p in 0..<(m - 1) {
      for q in (p + 1)..<m {
        let (a, b) = (dot_rows(w, n, p, p), dot_rows(w, n, q, q))
        let g = dot_rows(w, n, p, q)
        // 範數低於 1e-30 的列遠在秩門檻之下，視為已收斂
        if a > 1.0e-60 && b > 1.0e-60 && g.abs() > tol * (a * b).sqrt() {
          let z = (b - a) / (2.0 * g)
          let t = (if z >= 0.0 { 1.0 } else { -1.0 }) /
            (z.abs() + (1.0 + z * z).sqrt())
          let c = 1.0 / (1.0 + t * t).sqrt()
          rotate_rows(w, n, p, q, c, c * t)
          rotate_rows(r, m, p, q, c, c * t)
          moved = true
        }
      }
    }
  }
  let norms = Array::makei(m, i => dot_rows(w, n, i, i).sqrt())
  let order = Array::makei(m, i => i)
  order.sort_by((i, j) => norms[j].total_compare(norms[i]))
  let s = order.map(i => norms[i])
  let mut rank = 1
  while rank < m && !(s[rank] <= 1.0e-12 * s[0]) {
    rank += 1
  }
  // X = Σ_i r_iᵀ·w_i，故長側向量 = w_i/σ_i、短側向量 = r_i
  let long = Kernel(rows=rank, cols=n, (i, c) => w[order[i] * n + c] / s[i])
  let short = Kernel(rows=rank, cols=m, (i, c) => r[order[i] * m + c])
  let s = s.map(x => x * scale)
  if wide {
    { s, u: transpose(short), vt: long, }
  } else {
    { s, u: transpose(long), vt: short, }
  }
}

///|
/// 譜重建：Σ_i s_i·u_i v_iᵀ（僅取前 r 個模態；超過數值秩者為零，不必算）。
pub fn spectrum_rebuild(
  sp : Spectrum,
  r : Int32,
  rows : Int32,
  cols : Int32,
) -> Kernel {
  let rr = if r < 0 { 0 } else if r > sp.rank() { sp.rank() } else { r }
  @markov.Kernel(rows~, cols~, fn(i, c) {
    let mut acc = 0.0
    for t in 0..<rr {
      acc = acc + sp.s[t] * at(sp.u, i, t) * at(sp.vt, t, c)
    }
    acc
  })
}

///|
/// ---------- 2. 自由能譜學習（T-ntf-1） ----------
/// 有效寬度 w = max(ε, √(2λ))：使 F″ ≥ ½ 對所有 σ ≥ 0 成立的最小寬度。
/// λ ≤ ε²/2 時 w = ε，與固定寬度的公式相同。
pub fn fe_width(lambda : Double, eps : Double) -> Double {
  if !(eps > 0.0) {
    abort("fe_width: eps must be > 0")
  }
  if !(lambda >= 0.0) {
    abort("fe_width: lambda must be >= 0")
  }
  @markov.max_err(eps, (2.0 * lambda).sqrt())
}

///|
/// T-ntf-1 唯一全域極小 σ*（a ≤ λ/w 時為 0）。
pub fn fe_stationary(a : Double, lambda : Double, eps : Double) -> Double {
  let w = fe_width(lambda, eps)
  let gain = a * w - lambda // −(兩根之積)；≤ 0 即 F′(0) ≥ 0
  if gain <= 0.0 {
    return 0.0
  }
  let b = a - w
  let root = ((a + w) * (a + w) - 4.0 * lambda).sqrt()
  // b < 0 時 b + root 會相消，改由兩根之積求正根
  if b >= 0.0 {
    0.5 * (b + root)
  } else {
    2.0 * gain / (root - b)
  }
}

///|
/// T-ntf-1 KKT 殘差：σ* > 0 時為駐點方程 |(σ−a)(σ+w) + λ|；σ* = 0 時為
/// F′(0)·w 的負部（邊界極小須 F′(0) ≥ 0）。
pub fn fe_stationary_residual(
  a : Double,
  lambda : Double,
  eps : Double,
) -> Double {
  let w = fe_width(lambda, eps)
  let s = fe_stationary(a, lambda, eps)
  if s > 0.0 {
    ((s - a) * (s + w) + lambda).abs()
  } else {
    @markov.max_err(0.0, a * w - lambda)
  }
}

///|
/// 譜泛函值 F(σ) = ½ Σ (σ_i − a_i)² + λ Σ ln(σ_i + w)。
pub fn fe_value(
  sigma : Array[Double],
  a : Array[Double],
  lambda : Double,
  eps : Double,
) -> Double {
  if sigma.length() != a.length() {
    abort("fe_value: length mismatch")
  }
  let w = fe_width(lambda, eps)
  let mut s = 0.0
  for i in 0..<sigma.length() {
    let d = sigma[i] - a[i]
    s = s + 0.5 * d * d + lambda * @math.ln(sigma[i] + w)
  }
  s
}

///|
/// ---------- 3. 神經張量融合層（儲存與讀出） ----------
/// 融合層句柄：張量維度 dims、TT bond 維度 bonds、左／右正交基、
/// 融合譜 sigma、自由能溫度 lambda，以及補空間上的變異數預算 slack（T-ntf-2）。
/// 儲存量 = Σ_i (rows + cols + 1)·r。
pub struct NtfLayer {
  dims : Array[Int32] // 模態維度（2 模態：(rows, cols)）
  bonds : Array[Int32] // TT bond 維度（長度 = dims.length − 1）
  u : Kernel // rows×r 左正交基（T-ntf-3：行正交）
  q : Kernel // r×cols 右正交基（行正交，P = qᵀq）
  sigma : Array[Double] // 融合譜（長度 r）
  lambda : Double // 自由能溫度
  slack : Double // 未落在 u、q 張成空間內的能量（各向同性變異數；無方向）
}

///|
/// 期望能量 E‖K̂ + Δ‖² = Σσ² + slack。
pub fn NtfLayer::energy(self : NtfLayer) -> Double {
  self.sigma.fold(init=self.slack, (acc, x) => acc + x * x)
}

///|
/// 因式打包為連續緩衝；量測不物化 rows×cols 張量。
pub fn NtfLayer::core(self : NtfLayer) -> @edsl_low.TCore {
  @edsl_low.TCore(self.sigma, u=self.u, q=self.q, slack=self.slack)
}

///|
/// 張量網絡參數量（TT 計數）：Σ_k r_{k−1}·n_k·r_k（邊界 r_0 = r_d = 1）。
pub fn tt_param_count(dims : Array[Int32], bonds : Array[Int32]) -> Int32 {
  let d = dims.length()
  if bonds.length() != d - 1 {
    abort("tt_param_count: bonds length must be dims length - 1")
  }
  let mut total = 0
  for k in 0..<d {
    let rl = if k == 0 { 1 } else { bonds[k - 1] }
    let rr = if k == d - 1 { 1 } else { bonds[k] }
    total = total + rl * dims[k] * rr
  }
  total
}

///|
/// 稠密張量參數量 Π_k n_k。
pub fn dense_param_count(dims : Array[Int32]) -> Int32 {
  let mut p = 1
  for d in dims {
    p = p * d
  }
  p
}

///|
/// T-ntf-5 恰當維度選擇：δ-截斷——取最小 r 使尾譜能量 Σ_{i≥r} σ_i² ≤ δ·Σσ²。
/// r ≥ 1（至少保留主模態）；δ = 0 ⇒ r = 數值秩。
pub fn bond_choose(sigma : Array[Double], delta : Double) -> Int32 {
  if delta < 0.0 {
    abort("bond_choose: delta must be >= 0")
  }
  let n = sigma.length()
  // 尾能量以後綴和直接累加：不由總能量逐項扣減，否則消去誤差使零尾不歸零
  let tail = Array::make(n + 1, 0.0)
  for i in 0..<n {
    let j = n - 1 - i
    tail[j] = tail[j + 1] + sigma[j] * sigma[j]
  }
  let total = tail[0]
  if total <= 0.0 {
    return 1
  }
  // 相對能量 1e-24（即 σ ≤ 1e-12·σ_max）以下屬捨入雜訊，δ = 0 時仍視為零
  let bound = (if delta > 1.0e-24 { delta } else { 1.0e-24 }) * total
  let mut r = 1
  while r < n && !(tail[r] <= bound) {
    r = r + 1
  }
  r
}

///|
/// T-ntf-5 δ-截斷之尾譜能量比（殘差語意：(Σ_{i≥r} σ_i²)/Σσ² ≤ δ）。
pub fn bond_tail_ratio(sigma : Array[Double], r : Int32) -> Double {
  let mut total = 0.0
  let mut tail = 0.0
  for i in 0..<sigma.length() {
    let e = sigma[i] * sigma[i]
    total = total + e
    if i >= r {
      tail = tail + e
    }
  }
  if total <= 0.0 {
    0.0
  } else {
    tail / total
  }
}

///|
/// 截斷點不切開重根：把 r 延到與 σ_{r−1} 相等（相對 1e-9）的最後一個模態。
/// 重根子空間內的基底是任意的，只取其中一部分就會破壞等變性。
pub fn bond_close(sigma : Array[Double], r : Int32) -> Int32 {
  let mut r = r
  while r >= 1 &&
        r < sigma.length() &&
        sigma[r] > 0.0 &&
        sigma[r] >= sigma[r - 1] * (1.0 - 1.0e-9) {
    r += 1
  }
  r
}

///|
/// 譜前處理（單一真實來源）：觀測判定 → 自由能收縮 → 未觀測能量。
/// tau：觀測門檻。σ_i ≤ tau 視為未觀測，融合譜記 0，其能量以容量先驗（已觀測譜
/// 均值 σ̄ 的收縮值）估計；tau < 0 停用補全。回傳 (融合譜 σ*, 未觀測能量)。
pub fn ntf_spectrum_prime(
  sp : Spectrum,
  lambda : Double,
  eps : Double,
  tau : Double,
) -> (Array[Double], Double) {
  let seen = x => tau < 0.0 || x > tau
  let live = sp.s.filter(seen)
  let vacant = (sp.s.length() - live.length()).to_double()
  let prior = if live.is_empty() {
    1.0
  } else {
    live.fold(init=0.0, (a, b) => a + b) / live.length().to_double()
  }
  let fill = fe_stationary(prior, lambda, eps)
  let star = sp.s.map(x => {
    if seen(x) {
      fe_stationary(x, lambda, eps)
    } else {
      0.0
    }
  })
  (star, vacant * fill * fill)
}

///|
/// 融合（fuse）：譜分解 → 自由能收縮（T-ntf-1）→ δ-截斷定 bond（T-ntf-5）→
/// 正交基儲存（T-ntf-3）；被截斷與未觀測的能量一併記入變異數預算（T-ntf-2）。
/// 整個過程對 K ↦ AKBᵀ（A、B 正交）等變。
pub fn ntf_fuse(
  k : Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
  delta : Double,
) -> NtfLayer {
  let sp = svd_small(k)
  let (star, vacant) = ntf_spectrum_prime(sp, lambda, eps, tau)
  let want = bond_close(star, bond_choose(star, delta))
  let r = if want < sp.rank() { want } else { sp.rank() }
  let mut slack = vacant
  for i in r..<star.length() {
    slack = slack + star[i] * star[i]
  }
  {
    dims: [k.rows, k.cols],
    bonds: [r],
    u: subkernel(sp.u, 0, 0, k.rows, r),
    q: subkernel(sp.vt, 0, 0, r, k.cols),
    sigma: Array::makei(r, i => star[i]),
    lambda,
    slack,
  }
}

///|
/// 讀出（read）：期望張量 K̂ = Σ_{t<r} σ*_t u_t v_tᵀ；`modes` 限制到前幾個模態。
pub fn ntf_read(
  layer : NtfLayer,
  modes~ : Int32 = layer.sigma.length(),
) -> Kernel {
  let n = layer.sigma.length()
  let r = if modes < 0 { 0 } else if modes > n { n } else { modes }
  @markov.Kernel(rows=layer.dims[0], cols=layer.dims[1], (i, c) => {
    let mut acc = 0.0
    for t in 0..<r {
      acc = acc + layer.sigma[t] * at(layer.u, i, t) * at(layer.q, t, c)
    }
    acc
  })
}

///|
/// 融合層參數量（TT 計數：rows·r + r·cols + r 個譜值）。
pub fn ntf_layer_params(layer : NtfLayer) -> Int32 {
  tt_param_count(layer.dims, layer.bonds) + layer.bonds[0]
}

///|
/// T-ntf-3 正交投影儲存：P = QᵀQ，儲存值 store = K·P。
/// 回傳 (store, q)；q 為 r×cols 行正交基。
pub fn ntf_project_store(k : Kernel, r : Int32) -> (Kernel, Kernel) {
  let (_, q) = orth_factor(k)
  let rr = if r < q.rows { r } else { q.rows }
  let qs = subkernel(q, 0, 0, rr, q.cols)
  (matmul(matmul(k, transpose(qs)), qs), qs)
}

///|
/// T-ntf-3 投影子殘差 max(‖P² − P‖, ‖Pᵀ − P‖)，P = qᵀq。
pub fn projector_residual(q : Kernel) -> Double {
  let p = matmul(transpose(q), q)
  let a = max_diff(matmul(p, p), p)
  let b = max_diff(transpose(p), p)
  @markov.max_err(a, b)
}

///|
/// T-ntf-3 殘差正交性：|⟨K − PK, PK⟩| / max(1, ‖K‖²)（0 ⇔ 殘差 ⊥ 投影）。
pub fn orthogonality_residual(k : Kernel, q : Kernel) -> Double {
  let p = matmul(transpose(q), q)
  let pk = matmul(k, p)
  let resid = @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    at(k, i, j) - at(pk, i, j)
  })
  let ip = inner_m(resid, pk).abs()
  let den = if fro2(k) > 1.0 { fro2(k) } else { 1.0 }
  ip / den
}

///|
/// T-ntf-3 無損儲存殘差：rank(K) ≤ q.rows 時 ‖PK − K‖ = 0。
pub fn storage_residual(k : Kernel, q : Kernel) -> Double {
  let p = matmul(transpose(q), q)
  max_diff(matmul(k, p), k)
}

///|
/// 自由能收縮儲存（學習階段之唯一實作）：以駐點譜 σ*(λ) 重建張量，
/// 回傳 (收縮張量、能量比 ρ = Σσ*²/Σσ²)。λ = 0 時 ρ = 1（無損）。
/// 範疇2 之透鏡 put、範疇3 之容量對照皆委派此函式（避免多份實作漂移）。
pub fn ntf_fe_store(
  k : Kernel,
  lambda : Double,
  eps : Double,
) -> (Kernel, Double) {
  let sp = svd_small(k)
  let n = sp.s.length()
  let star = Array::makei(n, fn(i) { fe_stationary(sp.s[i], lambda, eps) })
  let shrunk = Spectrum::{ s: star, u: sp.u, vt: sp.vt, }
  let out = spectrum_rebuild(shrunk, n, k.rows, k.cols)
  let mut num = 0.0
  for x in star {
    num = num + x * x
  }
  let den = fro2(k)
  (out, if den <= 0.0 { 1.0 } else { num / den })
}

///|
/// ---------- 4. 容量（T-ntf-4） ----------
/// 容量比 ρ(X) = ‖X‖²/‖K‖²：自由能階段 ρ_F < 1（缺口 > 0），
/// 投影儲存後 ρ_P = 1（缺口歸零）。
pub fn capacity_ratio(k : Kernel, approx : Kernel) -> Double {
  let d = fro2(k)
  if d <= 0.0 {
    1.0
  } else {
    fro2(approx) / d
  }
}

///|
/// T-ntf-4 容量缺口 κ = max(0, 1 − ρ)。自由能單獨學習 κ > 0；投影儲存 κ = 0。
pub fn capacity_deficit(k : Kernel, approx : Kernel) -> Double {
  let kappa = 1.0 - capacity_ratio(k, approx)
  if kappa > 0.0 {
    kappa
  } else {
    0.0
  }
}

///|
/// ---------- 5. 三演算法 ----------
/// A1【正交空間】即 `ntf_project_store`（第 4 節）；以下為 A2 對偶與 A3 商。
/// A2【對偶空間】伴隨回投與最優步長：
///   E = K − T（對偶空間中的誤差泛函梯度）、PE = P·E、
///   η* = ⟨PE, E⟩/‖PE‖²（Cauchy–Schwarz 最小化 ‖E − ηPE‖²），T' = T + η*·PE。
/// 回傳 (更新後 T、更新前誤差範數、更新後誤差範數)。
pub fn ntf_dual_step(
  k : Kernel,
  t : Kernel,
  q : Kernel,
) -> (Kernel, Double, Double) {
  if k.rows != t.rows || k.cols != t.cols {
    abort("ntf_dual_step: shape mismatch")
  }
  let p = matmul(transpose(q), q)
  let e = @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    at(k, i, j) - at(t, i, j)
  })
  let pe = matmul(e, p)
  let num = inner_m(pe, e)
  let den = fro2(pe)
  let eta = if den <= 1.0e-300 { 0.0 } else { num / den }
  let t2 = @markov.Kernel(rows=t.rows, cols=t.cols, fn(i, j) {
    at(t, i, j) + eta * at(pe, i, j)
  })
  let e2 = @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    at(k, i, j) - at(t2, i, j)
  })
  (t2, fro2(e).sqrt(), fro2(e2).sqrt())
}

///|
/// T-ntf-6 伴隨配對恆等式殘差 |⟨PE, E⟩ − ‖PE‖²| / max(1, ‖PE‖²)。
pub fn dual_pairing_residual_n(e : Kernel, q : Kernel) -> Double {
  if e.cols != q.cols {
    abort("dual_pairing_residual_n: E must be rows×cols with q: r×cols")
  }
  let p = matmul(transpose(q), q)
  let pe = matmul(e, p)
  let a = inner_m(pe, e)
  let b = fro2(pe)
  let den = if b > 1.0 { b } else { 1.0 }
  (a - b).abs() / den
}

///|
/// T-ntf-6 最優步長：η* = ⟨PE, E⟩/‖PE‖²（‖PE‖ = 0 時定義為 0）。
pub fn dual_optimal_eta(e : Kernel, q : Kernel) -> Double {
  let p = matmul(transpose(q), q)
  let pe = matmul(e, p)
  let den = fro2(pe)
  if den <= 1.0e-300 {
    0.0
  } else {
    inner_m(pe, e) / den
  }
}

///|
/// A3【商空間】譜截斷 = 商化：K ↦ K_r（丟棄核之補空間），
/// 回傳 (K_r、丟棄能量 ‖K − K_r‖²)。
pub fn ntf_quot_compress(k : Kernel, r : Int32) -> (Kernel, Double) {
  let sp = svd_small(k)
  let kr = spectrum_rebuild(sp, r, k.rows, k.cols)
  let d = @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    at(k, i, j) - at(kr, i, j)
  })
  (kr, fro2(d))
}

///|
/// T-ntf-7 Eckart–Young 殘差：|‖K − K_r‖² − Σ_{i≥r} σ_i²| / max(1, ‖K‖²)。
pub fn eckart_young_residual(k : Kernel, r : Int32) -> Double {
  let sp = svd_small(k)
  let (_, discarded) = ntf_quot_compress(k, r)
  let mut tail = 0.0
  for i in 0..<sp.s.length() {
    if i >= r {
      tail = tail + sp.s[i] * sp.s[i]
    }
  }
  let den = if fro2(k) > 1.0 { fro2(k) } else { 1.0 }
  (discarded - tail).abs() / den
}

///|
/// T-ntf-8 三演算法同構殘差：正交儲存、對偶一步、譜前綴（svd_small 重建）
/// 三條路徑對同一 rank-r 目標的最大差。
pub fn ntf_algo_agreement_residual(k : Kernel, r : Int32) -> Double {
  let target = spectrum_rebuild(svd_small(k), r, k.rows, k.cols)
  let (stored, _) = ntf_project_store(k, r)
  let zero = @markov.Kernel(rows=k.rows, cols=k.cols, (_, _) => 0.0)
  let (dual, _, _) = ntf_dual_step(target, zero, orth_factor(k).1)
  @markov.max_err(max_diff(stored, target), max_diff(dual, target))
}
