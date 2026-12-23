///|
/// ---------------- 範疇5 共享底層線性代數原語與操作元介面 ----------------
/// 本檔為範疇5 唯一矩陣／向量／分佈底層計算源頭（消除各模組重複迴圈）：
///   - 平坦 row-major 矩陣乘法、轉置、加減、純量縮放、塊對角直和、最大差、單位矩陣；
///   - `dist_step` 直接委派範疇1 `@markov.pushforward`（零拷貝包裝輸入緩衝）；
///   - `OperadMorphism` trait 統一 `TypedOp` 與 `Circuit` 之域／餘域／核語意介面。

///|
/// 操作元態射介面（MoonBit 1.0 `trait` + `fn` 方法宣告）：
/// 凡能給出輸入維度、輸出維度與 `@markov.Kernel` 表示者皆可作為操作元態射。
pub(open) trait OperadMorphism {
  fn dom(Self) -> Int32
  fn cod(Self) -> Int32
  fn to_kernel(Self) -> @markov.Kernel
}

///|
/// 泛型操作元態射形狀查詢 `(dom, cod)`（MoonBit 1.0 trait 約束泛型）。
pub fn[M : OperadMorphism] operad_shape(m : M) -> (Int32, Int32) {
  (OperadMorphism::dom(m), OperadMorphism::cod(m))
}

///|
/// 兩殘差取最大（嚴格 NaN 傳播：任一為 NaN 則回傳 NaN）。
fn max_err(a : Double, b : Double) -> Double {
  if a.is_nan() {
    a
  } else if b.is_nan() || b > a {
    b
  } else {
    a
  }
}

///|
/// 平面列主序矩陣乘法：(ra × ca) · (rb × cb) -> (ra × cb)，要求 ca == rb。
fn mat_mul_flat(
  a : Array[Double],
  ra : Int32,
  ca : Int32,
  b : Array[Double],
  rb : Int32,
  cb : Int32,
) -> Array[Double] {
  guard ra >= 1 && ca >= 1 && rb >= 1 && cb >= 1 else {
    abort("mat_mul_flat: dimensions must be >= 1")
  }
  guard ca == rb else { abort("mat_mul_flat: ca must equal rb") }
  guard a.length() == ra * ca && b.length() == rb * cb else {
    abort("mat_mul_flat: length mismatch")
  }
  let out = Array::make(ra * cb, 0.0)
  for i in 0..<ra {
    let i_off = i * ca
    let o_off = i * cb
    for k in 0..<ca {
      let aik = a[i_off + k]
      let k_off = k * cb
      for j in 0..<cb {
        out[o_off + j] = out[o_off + j] + aik * b[k_off + j]
      }
    }
  }
  out
}

///|
/// 平面列主序矩陣乘向量：(r × c) · v(c) -> out(r)。
fn mat_vec_flat(
  a : Array[Double],
  r : Int32,
  c : Int32,
  v : Array[Double],
) -> Array[Double] {
  guard r >= 1 && c >= 1 && a.length() == r * c && v.length() == c else {
    abort("mat_vec_flat: shape mismatch")
  }
  [
    for i in 0..<r => {
      let mut s = 0.0
      for j in 0..<c {
        s = s + a[i * c + j] * v[j]
      }
      s
    }
  ]
}

///|
/// 平面列主序矩陣轉置：(r × c) -> (c × r)。
fn mat_transpose_flat(a : Array[Double], r : Int32, c : Int32) -> Array[Double] {
  guard r >= 1 && c >= 1 && a.length() == r * c else {
    abort("mat_transpose_flat: shape mismatch")
  }
  [
    for t in 0..<(c * r) => a[t % r * c + t / r]
  ]
}

///|
/// 平面矩陣逐項相加。
fn mat_add_flat(a : Array[Double], b : Array[Double]) -> Array[Double] {
  guard a.length() == b.length() else { abort("mat_add_flat: length mismatch") }
  [
    for i in 0..<a.length() => a[i] + b[i]
  ]
}

///|
/// 平面矩陣逐項相減。
fn mat_sub_flat(a : Array[Double], b : Array[Double]) -> Array[Double] {
  guard a.length() == b.length() else { abort("mat_sub_flat: length mismatch") }
  [
    for i in 0..<a.length() => a[i] - b[i]
  ]
}

///|
/// 平面矩陣純量縮放。
fn mat_scale_flat(a : Array[Double], s : Double) -> Array[Double] {
  [
    for x in a => x * s
  ]
}

///|
/// 塊對角直和 diag(A, B)：(ra × ca) ⊕ (rb × cb) -> ((ra+rb) × (ca+cb))。
fn mat_block_diag(
  a : Array[Double],
  ra : Int32,
  ca : Int32,
  b : Array[Double],
  rb : Int32,
  cb : Int32,
) -> Array[Double] {
  guard ra >= 1 && ca >= 1 && rb >= 1 && cb >= 1 else {
    abort("mat_block_diag: dimensions must be >= 1")
  }
  guard a.length() == ra * ca && b.length() == rb * cb else {
    abort("mat_block_diag: length mismatch")
  }
  let r = ra + rb
  let c = ca + cb
  let out = Array::make(r * c, 0.0)
  for i in 0..<ra {
    for j in 0..<ca {
      out[i * c + j] = a[i * ca + j]
    }
  }
  for i in 0..<rb {
    for j in 0..<cb {
      out[(ra + i) * c + (ca + j)] = b[i * cb + j]
    }
  }
  out
}

///|
/// 平面矩陣最大絕對差（含 NaN 傳播）。
fn mat_max_diff(a : Array[Double], b : Array[Double]) -> Double {
  guard a.length() == b.length() else { abort("mat_max_diff: length mismatch") }
  let mut d = 0.0
  for i in 0..<a.length() {
    d = max_err(d, (a[i] - b[i]).abs())
  }
  d
}

///|
/// 向量最大絕對差（含 NaN 傳播）。
fn vec_max_diff(a : Array[Double], b : Array[Double]) -> Double {
  mat_max_diff(a, b)
}

///|
/// n×n 單位矩陣（平面列主序）。
fn mat_identity_flat(n : Int32) -> Array[Double] {
  guard n >= 1 else { abort("mat_identity_flat: n must be >= 1") }
  [
    for t in 0..<(n * n) => if t / n == t % n { 1.0 } else { 0.0 }
  ]
}

///|
/// 兩分佈最大絕對差（公開別名，委派 `vec_max_diff`）。
pub fn dist_max_diff(a : Array[Double], b : Array[Double]) -> Double {
  vec_max_diff(a, b)
}

///|
/// 單步分佈推前 μ' = μ · P（直接委派範疇1 `@markov.pushforward`）。
pub fn dist_step(mu : Array[Double], p : @markov.Kernel) -> Array[Double] {
  guard p.rows == p.cols && mu.length() == p.rows else {
    abort("dist_step: shape mismatch")
  }
  let dist = @markov.Kernel::flat(rows=1, cols=p.rows, mu)
  @markov.contiguous_buf(@markov.pushforward(dist, p))
}

///|
/// k 步分佈演化 μ · P^k（使用 O(log k) 二進位冪次核 `kernel_pow`）。
pub fn dist_iterate(
  mu : Array[Double],
  p : @markov.Kernel,
  k : Int32,
) -> Array[Double] {
  guard k >= 0 else { abort("dist_iterate: k must be >= 0") }
  guard p.rows == p.cols && mu.length() == p.rows else {
    abort("dist_iterate: shape mismatch")
  }
  if k == 0 {
    return [ for x in mu => x ]
  }
  dist_step(mu, kernel_pow(p, k))
}
