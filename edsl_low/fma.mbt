///|
/// ---------------- 範疇5 · 融合投影之排程與硬體加速（V128 f64x2 FMA） ----------------
/// 底層優化語意：融合層之投影儲存 store = K·Qᵀ·Q 以
///   ① Tile 分塊（列塊 bs）控制工作集大小，
///   ② V128（f64x2）融合乘加計算內積（每迭代 2 個 lane），
/// 三層記憶體（L1/Tile/DRAM）流量因此下降。
/// 定理：
///   T-ntf-sch-1【等值】分塊＋V128 投影 = naive 投影（殘差 < 1e-12）。
///   T-ntf-sch-2【lane 覆蓋】n 維向量之 V128 覆蓋率 = 2·⌊n/2⌋/n ≤ 1，
///               尾段以純量補齊（故恆等值）。
///   T-ntf-sch-3【工作集】分塊後單次活動列數 = bs ≤ rows（Tile 上界）。
///
/// 對應 eDSL 語法：`NtfSched`。

///|
/// T-ntf-sch-1 等值殘差：max |block_project − naive_project|。
pub fn ntf_sched_residual(
  k : @markov.Kernel,
  q : @markov.Kernel,
  bs : Int32,
) -> Double {
  block_project_residual(k, q, bs)
}

///|
/// T-ntf-sch-2 V128 lane 覆蓋率 = 2·⌊n/2⌋/n（n = 0 時定義為 0）。
pub fn ntf_sched_lane_coverage(n : Int32) -> Double {
  if n < 1 {
    0.0
  } else {
    (2 * (n / 2)).to_double() / n.to_double()
  }
}

///|
/// T-ntf-sch-3 分塊工作集列數（Tile 上界）：min(bs, rows)。
pub fn ntf_sched_working_set(rows : Int32, bs : Int32) -> Int32 {
  let b = if bs < 1 { 1 } else { bs }
  if b < rows {
    b
  } else {
    rows
  }
}

///|
/// 歐氏內積 ⟨x, y⟩ = Σ_i x_i·y_i（等長前提；測試與定理殘差用）。
pub fn dot_v(x : Array[Double], y : Array[Double]) -> Double {
  if x.length() != y.length() {
    abort("dot_v: length mismatch")
  }
  let mut s = 0.0
  for i in 0..<x.length() {
    s = s + x[i] * y[i]
  }
  s
}

///|
/// ---------- 6. 底層：V128 f64x2 FMA 加速與分塊融合（T-ntf-9） ----------
/// 內積之 V128（f64x2）實作：委派 `dot_range_v128`（單一真實來源，含
/// 雙通道 FMA 累加與純量尾段）。硬體加速語意：每迭代 2 個 lane 之乘加，
/// 映射到 wasm/native 之 `f64x2.relaxed_madd`（融合乘加）。
#warnings("-alert_experimental")
pub fn dot_v128(x : Array[Double], y : Array[Double]) -> Double {
  if x.length() != y.length() {
    abort("dot_v128: length mismatch")
  }
  dot_range_v128(x, 0, y, 0, x.length())
}

///|
/// 軸加 y ← y + a·x 之 V128 實作（就地；回傳 y 之指標語意以零複製視圖體現）。
#warnings("-alert_experimental")
pub fn axpy_v128(a : Double, x : Array[Double], y : Array[Double]) -> Unit {
  let n = x.length()
  if n != y.length() {
    abort("axpy_v128: length mismatch")
  }
  let va = @simd.f64x2_splat(a)
  let mut i = 0
  while i + 1 < n {
    let vx = @simd.f64x2_replace_lane(@simd.f64x2_splat(x[i]), x[i + 1], 1)
    let vy = @simd.f64x2_replace_lane(@simd.f64x2_splat(y[i]), y[i + 1], 1)
    let acc = @simd.f64x2_relaxed_madd(va, vx, vy)
    y[i] = @simd.f64x2_extract_lane(acc, 0)
    y[i + 1] = @simd.f64x2_extract_lane(acc, 1)
    i = i + 2
  }
  while i < n {
    y[i] = y[i] + a * x[i]
    i = i + 1
  }
}

///|
/// 分塊融合投影（底層優化）：store = K·Qᵀ·Q 以 Tile 分塊 + V128 內積計算，
/// 與 naive 投影語意等值。bs 為列分塊大小。
pub fn ntf_block_project(k : Kernel, q : Kernel, bs : Int32) -> Kernel {
  let r = q.rows
  let cols = k.cols
  let block = if bs < 1 { 1 } else { bs }
  // 先算座標 C = K·Qᵀ（rows×r）
  let coords = Array::make(k.rows * r, 0.0)
  let mut i0 = 0
  while i0 < k.rows {
    let i1 = if i0 + block < k.rows { i0 + block } else { k.rows }
    for i in i0..<i1 {
      let row = Array::makei(cols, fn(c) { at(k, i, c) })
      for t in 0..<r {
        let qrow = Array::makei(cols, fn(c) { at(q, t, c) })
        coords[i * r + t] = dot_v128(row, qrow)
      }
    }
    i0 = i1
  }
  @markov.Kernel(rows=k.rows, cols~, fn(i, c) {
    let mut acc = 0.0
    for t in 0..<r {
      acc = acc + coords[i * r + t] * at(q, t, c)
    }
    acc
  })
}

///|
/// T-ntf-9 V128 內積等值殘差：|dot_v128 − 純量 dot_v| / max(1, |dot_v|)。
pub fn v128_dot_residual(x : Array[Double], y : Array[Double]) -> Double {
  let a = dot_v128(x, y)
  let b = dot_v(x, y)
  let den = if b.abs() > 1.0 { b.abs() } else { 1.0 }
  (a - b).abs() / den
}

///|
/// T-ntf-9 分塊融合投影等值殘差：max |block_project − naive_project|。
pub fn block_project_residual(k : Kernel, q : Kernel, bs : Int32) -> Double {
  let naive = matmul(matmul(k, transpose(q)), q)
  max_diff(ntf_block_project(k, q, bs), naive)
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
