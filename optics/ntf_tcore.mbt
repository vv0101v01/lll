///|
/// ================================================================
/// 張量核心打包（tcore_pack）· 雙緩衝 · 不物化 V128 FMA
/// ---------------------------------------------------------------
/// 融合層的真正成本不在算術，而在**搬運**：把 rows×cols 的張量物化一次，
/// 就要 rows·cols·8 bytes 的寫入 + 讀回。本模組把 NtfLayer 的**因式**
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
/// 對應 eDSL：e_ntf_tcore（edsl.mbt 語法二十六，底層）。

///|
/// 張量核心（因式打包 + 雙緩衝）。
pub(all) struct TCore {
  rows : Int32
  cols : Int32
  n : Int32 // 模態數
  buf : Array[Double] // 作用中緩衝（佈局見檔頭）
  buf2 : Array[Double] // 備用緩衝（乒乓）
  active : Int32 // 0 = buf，1 = buf2
  pending : Ref[Int32] // 持有暫存寫入的緩衝（0/1；-1 = 尚無），各視圖共享
}

///|
/// 核心打包：NtfLayer → 連續因式緩衝（n(1+rows+cols) 個 Double）。
pub fn tcore_pack(layer : NtfLayer) -> TCore {
  let rows = layer.dims[0]
  let cols = layer.dims[1]
  let n = layer.sigma.length()
  let len = n + n * rows + n * cols
  let buf = Array::make(len, 0.0)
  for t in 0..<n {
    buf[t] = layer.sigma[t]
  }
  for t in 0..<n {
    for i in 0..<rows {
      buf[n + t * rows + i] = at(layer.u, i, t)
    }
    for c in 0..<cols {
      buf[n + n * rows + t * cols + c] = at(layer.q, t, c)
    }
  }
  let buf2 = Array::make(len, 0.0)
  for k in 0..<len {
    buf2[k] = buf[k]
  }
  TCore::{ rows, cols, n, buf, buf2, active: 0, pending: Ref(-1), }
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
  TCore::{
    rows: t.rows,
    cols: t.cols,
    n: t.n,
    buf: t.buf,
    buf2: t.buf2,
    active: if t.active == 0 {
      1
    } else {
      0
    },
    pending: t.pending,
  }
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
/// T-ntf-tcore-1 帶偏移之 V128 f64x2 融合乘加內積（**不複製、不物化**）：
/// Σ_{k<n} x[xo+k]·y[yo+k]，雙 lane FMA 累加 + 純量尾段。
#warnings("-alert_experimental")
pub fn dot_range_v128(
  x : Array[Double],
  xo : Int32,
  y : Array[Double],
  yo : Int32,
  n : Int32,
) -> Double {
  if xo < 0 || yo < 0 || xo + n > x.length() || yo + n > y.length() {
    abort("dot_range_v128: range out of bounds")
  }
  let mut acc = @simd.f64x2_splat(0.0)
  let mut i = 0
  while i + 1 < n {
    let vx = @simd.f64x2_replace_lane(
      @simd.f64x2_splat(x[xo + i]),
      x[xo + i + 1],
      1,
    )
    let vy = @simd.f64x2_replace_lane(
      @simd.f64x2_splat(y[yo + i]),
      y[yo + i + 1],
      1,
    )
    acc = @simd.f64x2_relaxed_madd(vx, vy, acc)
    i = i + 2
  }
  let mut s = @simd.f64x2_extract_lane(acc, 0) +
    @simd.f64x2_extract_lane(acc, 1)
  while i < n {
    s = s + x[xo + i] * y[yo + i]
    i = i + 1
  }
  s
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
/// 不物化能量 ‖K̂‖²_F = Σ_t σ_t²（V128 內積，range 版）。
#warnings("-alert_experimental")
pub fn tcore_energy(t : TCore) -> Double {
  let buf = tcore_active(t)
  let v = dot_range_v128(buf, 0, buf, 0, t.n)
  v
}

///|
/// T-ntf-tcore-1 等值殘差：|tcore_quad − 物化參考| / max(1, |參考|)。
/// 物化參考以 ntf_read 造出 rows×cols 張量後直算（僅測試/稽核用）。
pub fn tcore_quad_residual(
  t : TCore,
  layer : NtfLayer,
  x : Array[Double],
  y : Array[Double],
) -> Double {
  let d = ntf_read(layer)
  let mut refv = 0.0
  for i in 0..<d.rows {
    let xi = x[i]
    for j in 0..<d.cols {
      refv = refv + xi * at(d, i, j) * y[j]
    }
  }
  let a = tcore_quad(t, x, y)
  let den = if refv.abs() > 1.0 { refv.abs() } else { 1.0 }
  (a - refv).abs() / den
}

///|
/// T-ntf-tcore-1 能量等值殘差：|tcore_energy − ‖K̂‖²_F| / max(1, ‖K̂‖²_F)。
pub fn tcore_energy_residual(t : TCore, layer : NtfLayer) -> Double {
  let refv = fro2(ntf_read(layer))
  let den = if refv > 1.0 { refv } else { 1.0 }
  (tcore_energy(t) - refv).abs() / den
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
