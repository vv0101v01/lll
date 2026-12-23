///|
/// ---------------- 平面列主序矩陣／向量原語 ----------------
/// 全專案唯一的平面緩衝線性代數：乘、乘向量、轉置、加減、縮放、塊對角、最大差。

///|
/// 平面列主序矩陣乘法：(ra × ca) · (rb × cb) -> (ra × cb)，要求 ca == rb。
pub fn mat_mul_flat(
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
pub fn mat_vec_flat(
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
pub fn mat_transpose_flat(
  a : Array[Double],
  r : Int32,
  c : Int32,
) -> Array[Double] {
  guard r >= 1 && c >= 1 && a.length() == r * c else {
    abort("mat_transpose_flat: shape mismatch")
  }
  [
    for t in 0..<(c * r) => a[t % r * c + t / r]
  ]
}

///|
/// 平面矩陣逐項相加。
pub fn mat_add_flat(a : Array[Double], b : Array[Double]) -> Array[Double] {
  guard a.length() == b.length() else { abort("mat_add_flat: length mismatch") }
  [
    for i in 0..<a.length() => a[i] + b[i]
  ]
}

///|
/// 平面矩陣逐項相減。
pub fn mat_sub_flat(a : Array[Double], b : Array[Double]) -> Array[Double] {
  guard a.length() == b.length() else { abort("mat_sub_flat: length mismatch") }
  [
    for i in 0..<a.length() => a[i] - b[i]
  ]
}

///|
/// 平面矩陣純量縮放。
pub fn mat_scale_flat(a : Array[Double], s : Double) -> Array[Double] {
  [
    for x in a => x * s
  ]
}

///|
/// 塊對角直和 diag(A, B)：(ra × ca) ⊕ (rb × cb) -> ((ra+rb) × (ca+cb))。
pub fn mat_block_diag(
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
/// 兩向量（或平面矩陣、分佈）的最大絕對差，NaN 會傳播。
pub fn vec_max_diff(a : Array[Double], b : Array[Double]) -> Double {
  guard a.length() == b.length() else { abort("vec_max_diff: length mismatch") }
  let mut d = 0.0
  for i in 0..<a.length() {
    d = @markov.max_err(d, (a[i] - b[i]).abs())
  }
  d
}

///|
/// n×n 單位矩陣（平面列主序）。
pub fn mat_identity_flat(n : Int32) -> Array[Double] {
  guard n >= 1 else { abort("mat_identity_flat: n must be >= 1") }
  [
    for t in 0..<(n * n) => if t / n == t % n { 1.0 } else { 0.0 }
  ]
}
