///|
/// ---------------- 範疇5：共享計算原語 ----------------
/// 分佈迭代（π·P、k 步、最大差）與平鋪矩陣乘——原分散於 sds/traced，
/// 統一置於此供 behavior／dyncat／tangent／sds 共用（包內私有重構、API 不變）。

///|
/// 通用矩陣乘：C(m×n) = A(m×k)·B(k×n)。
fn mat_mul_flat(
  a : Array[Double],
  m : Int32,
  k : Int32,
  b : Array[Double],
  k2 : Int32,
  n : Int32,
) -> Array[Double] {
  if k != k2 || a.length() != m * k || b.length() != k * n {
    abort("mat_mul_flat: shape mismatch")
  }
  Array::makei(m * n, fn(t) {
    let i = t / n
    let j = t % n
    let mut s = 0.0
    let mut p = 0
    while p < k {
      s = s + a[i * k + p] * b[p * n + j]
      p = p + 1
    }
    s
  })
}

///|
/// 列向量 × 核：π' = π·P（π 長 n）。
pub fn dist_step(pi : Array[Double], p : @markov.Kernel) -> Array[Double] {
  let n = p.rows
  if pi.length() != n {
    abort("dist_step: dim mismatch")
  }
  Array::makei(n, fn(j) {
    let mut s = 0.0
    for i in 0..<n {
      s = s + pi[i] * @markov.at(p, i, j)
    }
    s
  })
}

///|
/// 迭代 k 步後之分佈。
pub fn dist_iterate(
  pi : Array[Double],
  p : @markov.Kernel,
  k : Int32,
) -> Array[Double] {
  let mut cur = Array::makei(pi.length(), fn(i) { pi[i] })
  let mut t = 0
  while t < k {
    cur = dist_step(cur, p)
    t = t + 1
  }
  cur
}

///|
/// 兩分佈最大差。
pub fn dist_max_diff(a : Array[Double], b : Array[Double]) -> Double {
  if a.length() != b.length() {
    return 1.0e300
  }
  let mut mx = 0.0
  for i in 0..<a.length() {
    let d = (a[i] - b[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}
