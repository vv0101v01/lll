///|
/// ================================================================
/// 張量核心打包（TCore）· 雙緩衝 · 不物化 V128 FMA
/// ---------------------------------------------------------------
/// 融合層的真正成本不在算術，而在**搬運**：把 rows×cols 的張量物化一次，
/// 就要 rows·cols·8 bytes 的寫入 + 讀回。本模組把融合層的**因式**
/// （σ、u、q）打包成單一連續緩衝（tcore），此後所有量測——能量、二次型、
/// 投影殘差——都在**因式層**以 V128 f64x2 融合乘加直接算出，
/// **永不構造 rows×cols 的張量**。
///
/// 佈局（mode-major，使每個模態之 u_t、q_t 連續，適合 lane 化）：
///     [ σ : n ][ u : n×rows ][ q : n×cols ]
/// 雙緩衝：`buf` 與 `buf2` 乒乓；寫入一律寫「非作用中」緩衝，`swap` 才發布
/// （避免讀者看到半寫入狀態）。
///
/// 定理：
///   T-ntf-tcore-1【不物化等值】tcore_quad(t, x, y) = ⟨x, K̂ y⟩（殘差 < 1e-12），
///     其中 K̂ = Σ_t σ_t u_t q_tᵀ 從未被物化。
///   T-ntf-tcore-2【雙緩衝一致】staged 寫入未 swap 前不影響作用中緩衝之量測；
///     多次寫入累積、swap 後量測反映全部新值；swap 兩次回到原狀態（對合）。
///   T-ntf-tcore-3【搬運節省】打包長度 n(1 + rows + cols) < rows·cols
///     （當 n 小於調和量級時嚴格節省），且不物化路徑之寫入流量 = 0。
///   T-ntf-tcore-4【下溢截斷】打包譜中 σ < uf 之項沖為 0，能量變化 ≤ uf²·n。
///   T-ntf-tcore-6【補空間】未觀測能量只以一個純量存放；變異數與各向同性代表
///     都由 ‖x‖² − Σ⟨u_t,x⟩² 一類的投影殘餘算出，無需任何補方向。σ_t = 0 的模態
///     沒有內容，其方向屬於補空間（零矩陣沒有任何方向，各向同性即為整個空間）。
/// 對應 eDSL：NtfTcore。

///|
/// 張量核心（因式打包 + 雙緩衝）。
pub struct TCore {
  rows : Int32
  cols : Int32
  n : Int32 // 模態數
  slack : Double // 補空間上的各向同性能量（無方向，不佔緩衝）
  buf : Array[Double] // 作用中緩衝（佈局見檔頭）
  buf2 : Array[Double] // 備用緩衝（乒乓）
  active : Int32 // 0 = buf，1 = buf2
  pending : Ref[Int32] // 持有暫存寫入的緩衝（0/1；-1 = 尚無），各視圖共享
}

///|
/// 核心打包：因式 (u, σ, q) → 連續緩衝（n(1+rows+cols) 個 Double）。
/// `u` 為 rows×n（欄為左模態）、`q` 為 n×cols（列為右模態）。
pub fn TCore::TCore(
  sigma : Array[Double],
  u~ : Kernel,
  q~ : Kernel,
  slack~ : Double = 0.0,
) -> TCore {
  let (rows, cols, n) = (u.rows, q.cols, sigma.length())
  if u.cols != n || q.rows != n {
    abort("TCore: factor shape mismatch")
  }
  let used = sigma.filter(x => x.abs() > 0.0).length()
  if !(slack >= 0.0) || (slack > 0.0 && (used >= rows || used >= cols)) {
    abort("TCore: slack needs a non-empty complement")
  }
  let len = n + n * rows + n * cols
  let buf = Array::make(len, 0.0)
  for t in 0..<n {
    buf[t] = sigma[t]
  }
  for t in 0..<n {
    for i in 0..<rows {
      buf[n + t * rows + i] = at(u, i, t)
    }
    for c in 0..<cols {
      buf[n + n * rows + t * cols + c] = at(q, t, c)
    }
  }
  let buf2 = Array::make(len, 0.0)
  for k in 0..<len {
    buf2[k] = buf[k]
  }
  { rows, cols, n, slack, buf, buf2, active: 0, pending: Ref(-1), }
}

///|
/// 作用中緩衝。
pub fn tcore_active(t : TCore) -> Array[Double] {
  if t.active == 0 {
    t.buf
  } else {
    t.buf2
  }
}

///|
/// 本視圖的暫存緩衝（非作用中；staging 前必經，單一實作）。
/// 僅在該緩衝尚未持有暫存寫入時整塊複製作用中內容；否則直接累積，
/// 以免重抄抹掉先前的寫入。
fn tcore_staging(t : TCore) -> Array[Double] {
  let target = 1 - t.active
  let dst = if target == 0 { t.buf } else { t.buf2 }
  if t.pending.val != target {
    let src = tcore_active(t)
    for k in 0..<dst.length() {
      dst[k] = src[k]
    }
    t.pending.val = target
  }
  dst
}

///|
/// T-ntf-tcore-2 乒乓交換（對合：swap 兩次回到原狀態）。
pub fn tcore_swap(t : TCore) -> TCore {
  { ..t, active: 1 - t.active, }
}

///|
/// 暫存寫入（寫非作用中緩衝；須 swap 才生效——半寫入不可見）。
/// 同一輪的多次寫入會累積，一次 swap 全部發布。
/// 發布後請在 tcore_swap 回傳的視圖上繼續暫存；舊視圖的非作用中緩衝
/// 就是已發布的那一塊，寫它會立即可見。
pub fn tcore_stage_sigma(t : TCore, i : Int32, v : Double) -> TCore {
  if i < 0 || i >= t.n {
    abort("tcore_stage_sigma: index out of range")
  }
  let dst = tcore_staging(t)
  dst[i] = v
  t
}

///|
/// 緩衝偏移：u_t（長度 rows）與 q_t（長度 cols）之起始位置。
fn tcore_u_off(t : TCore, mode : Int32) -> Int32 {
  t.n + mode * t.rows
}

///|
/// 緩衝偏移：q_t 之起始位置。
fn tcore_q_off(t : TCore, mode : Int32) -> Int32 {
  t.n + t.n * t.rows + mode * t.cols
}

///|
/// T-ntf-tcore-1 不物化二次型 ⟨x, K̂ y⟩ = Σ_t σ_t (u_t·x)(q_t·y)。
/// 全程只讀打包緩衝與 x、y；K̂ 從未物化。
#warnings("-alert_experimental")
pub fn tcore_quad(t : TCore, x : Array[Double], y : Array[Double]) -> Double {
  if x.length() != t.rows || y.length() != t.cols {
    abort("tcore_quad: operand shape mismatch")
  }
  let buf = tcore_active(t)
  // x、y 需為連續緩衝；向外呼叫者保證（x、y 本身即 Array）
  let mut acc = @simd.f64x2_splat(0.0)
  let mut k = 0
  while k + 1 < t.n {
    let d0 = dot_range_v128(buf, tcore_u_off(t, k), x, 0, t.rows) *
      dot_range_v128(buf, tcore_q_off(t, k), y, 0, t.cols)
    let d1 = dot_range_v128(buf, tcore_u_off(t, k + 1), x, 0, t.rows) *
      dot_range_v128(buf, tcore_q_off(t, k + 1), y, 0, t.cols)
    let v = @simd.f64x2_replace_lane(@simd.f64x2_splat(buf[k]), buf[k + 1], 1)
    let d = @simd.f64x2_replace_lane(@simd.f64x2_splat(d0), d1, 1)
    acc = @simd.f64x2_relaxed_madd(v, d, acc)
    k = k + 2
  }
  let mut s = @simd.f64x2_extract_lane(acc, 0) +
    @simd.f64x2_extract_lane(acc, 1)
  while k < t.n {
    s = s +
      buf[k] *
      dot_range_v128(buf, tcore_u_off(t, k), x, 0, t.rows) *
      dot_range_v128(buf, tcore_q_off(t, k), y, 0, t.cols)
    k = k + 1
  }
  s
}

///|
/// 有內容的模態（σ_t ≠ 0）。
fn tcore_live(t : TCore) -> Array[Int32] {
  let buf = tcore_active(t)
  Array::makei(t.n, k => k).filter(k => buf[k].abs() > 0.0)
}

///|
/// 向量扣除因式張成部分後的殘餘：x − Σ_{t∈live} ⟨f_t, x⟩ f_t，f_t 為起點 `from(t)`
/// 的連續列。
fn tcore_off_span(
  t : TCore,
  live : Array[Int32],
  from : (Int32) -> Int32,
  x : Array[Double],
) -> Array[Double] {
  let buf = tcore_active(t)
  let rest = x.copy()
  for k in live {
    let at = from(k)
    let c = dot_range_v128(buf, at, x, 0, x.length())
    for i in 0..<rest.length() {
      rest[i] = rest[i] - c * buf[at + i]
    }
  }
  rest
}

///|
/// T-ntf-tcore-6 未觀測補空間對二次型的貢獻，仍在因式層計算：
///   `var`：⟨x, Δy⟩ 的變異數 = E/((m−r)(k−r))·‖P_L⊥x‖²‖P_R⊥y‖²，r = 非零模態數。
///     對 K ↦ AKBᵀ 等變，任意形狀皆可用。
///   `floor`：同空間（方陣）時的確定性代表 α⟨P_L⊥x, P_R⊥y⟩，α = √(E/(m−r))。
///     左右張成空間相同（對稱 K）時即 α⟨x, (I − UUᵀ)y⟩，且 ‖α(I−UUᵀ)‖² = E。
///     只對同時共軛 K ↦ AKAᵀ 等變；非方陣沒有這樣的算子，回 `None`。
pub fn tcore_residual(
  t : TCore,
  x : Array[Double],
  y : Array[Double],
) -> (Double, Double?) {
  if x.length() != t.rows || y.length() != t.cols {
    abort("tcore_residual: operand shape mismatch")
  }
  if t.slack == 0.0 {
    return (0.0, if t.rows == t.cols { Some(0.0) } else { None })
  }
  let live = tcore_live(t)
  let (free_l, free_r) = (t.rows - live.length(), t.cols - live.length())
  guard free_l > 0 && free_r > 0 else {
    abort("tcore_residual: staged modes left no complement for the slack")
  }
  let px = tcore_off_span(t, live, k => tcore_u_off(t, k), x)
  let py = tcore_off_span(t, live, k => tcore_q_off(t, k), y)
  let (dl, dr) = (free_l.to_double(), free_r.to_double())
  let variance = t.slack / (dl * dr) * dot_v128(px, px) * dot_v128(py, py)
  let floor = if t.rows == t.cols {
    Some((t.slack / dl).sqrt() * dot_v128(px, py))
  } else {
    None
  }
  (variance, floor)
}

///|
/// 不物化能量 ‖K̂‖²_F = Σ_t σ_t²（V128 內積，range 版）。
#warnings("-alert_experimental")
pub fn tcore_energy(t : TCore) -> Double {
  let buf = tcore_active(t)
  let v = dot_range_v128(buf, 0, buf, 0, t.n)
  v
}

///|
/// 物化參考 K̂ = Σ_t σ_t u_t q_tᵀ（僅測試／稽核用；量測路徑不呼叫）。
pub fn tcore_materialize(t : TCore) -> Kernel {
  let buf = tcore_active(t)
  @markov.Kernel(rows=t.rows, cols=t.cols, (i, j) => {
    let mut s = 0.0
    for k in 0..<t.n {
      s = s + buf[k] * buf[tcore_u_off(t, k) + i] * buf[tcore_q_off(t, k) + j]
    }
    s
  })
}

///|
/// T-ntf-tcore-1 等值殘差：|tcore_quad − xᵀ·K̂·y| / max(1, |參考|)，K̂ 為外部給定的物化參考。
pub fn tcore_quad_residual(
  t : TCore,
  dense : Kernel,
  x : Array[Double],
  y : Array[Double],
) -> Double {
  let mut refv = 0.0
  for i in 0..<dense.rows {
    for j in 0..<dense.cols {
      refv = refv + x[i] * at(dense, i, j) * y[j]
    }
  }
  (tcore_quad(t, x, y) - refv).abs() / @markov.max_err(refv.abs(), 1.0)
}

///|
/// T-ntf-tcore-1 能量等值殘差：|tcore_energy − ‖K̂‖²_F| / max(1, ‖K̂‖²_F)。
pub fn tcore_energy_residual(t : TCore, dense : Kernel) -> Double {
  let refv = @markov.fro2(dense)
  (tcore_energy(t) - refv).abs() / @markov.max_err(refv, 1.0)
}

///|
/// T-ntf-tcore-3 搬運量：打包長度（Double 個數）。
pub fn tcore_traffic(t : TCore) -> Int32 {
  t.buf.length()
}

///|
/// T-ntf-tcore-3 稠密張量寫入量（rows·cols）。
pub fn tcore_dense_traffic(t : TCore) -> Int32 {
  t.rows * t.cols
}

///|
/// T-ntf-tcore-3 流量比 = 打包長度 / 稠密張量長度（< 1 表嚴格節省）。
pub fn tcore_traffic_ratio(t : TCore) -> Double {
  tcore_traffic(t).to_double() / tcore_dense_traffic(t).to_double()
}

///|
/// T-ntf-tcore-4 下溢截斷：σ < uf 之項沖為 0（在暫存緩衝上沖，再發布；
/// 尚未發布的 staging 寫入一併發布，不丟棄）。回傳 (新核心、被沖項數)。
pub fn tcore_flush_underflow(t : TCore, uf : Double) -> (TCore, Int32) {
  let dst = tcore_staging(t)
  let mut cnt = 0
  for i in 0..<t.n {
    if dst[i].abs() < uf {
      dst[i] = 0.0
      cnt = cnt + 1
    }
  }
  (tcore_swap(t), cnt)
}
