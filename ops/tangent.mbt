///|
/// ---------------- 範疇5：切叢與廣義座標流 ----------------
/// 線性動力系統 x' = M·x 之流 φ_t = exp(M·t)（冪級數）；
/// 切叢映射：對光滑映射 f : Rⁿ→Rⁿ，切 lift 為 (q, v) ↦ (f(q), J_f(q)·v)。
/// 定理：
///   T5-flow-1 流半群：φ_s∘φ_t = φ_{s+t}（矩陣殘差 < eps）。
///   T5-flow-2 切映射函子性：J(g∘f) = J(g)(f(q))·J(f)(q)（解析 Jacobi，殘差 0）。

///|
/// 矩陣指數 exp(M·t)：縮放平方法——取 s 使 ‖M t / 2^s‖∞ ≤ 1/2，
/// 冪級數後再平方 s 次（直接累加大範數冪級數會災難性相消）。
pub fn expm(m : Array[Double], n : Int32, t : Double) -> Array[Double] {
  if m.length() != n * n {
    abort("expm: shape mismatch")
  }
  let mut norm = 0.0
  for i in 0..<n {
    let mut row = 0.0
    for j in 0..<n {
      row = row + (m[i * n + j] * t).abs()
    }
    if row > norm || row.is_nan() {
      norm = row
    }
  }
  let mut squarings = 0
  let mut scale = 1.0
  while norm * scale > 0.5 && squarings < 1100 {
    scale = scale * 0.5
    squarings = squarings + 1
  }
  let h = t * scale
  // term_k = (M h)^k / k!；累加
  let mut term = Array::makei(n * n, fn(u) {
    if u / n == u % n {
      1.0
    } else {
      0.0
    }
  })
  let out = Array::makei(n * n, fn(u) { if u / n == u % n { 1.0 } else { 0.0 } })
  let mut k = 1
  while k <= 30 {
    // term = term · (M t) / k
    let nxt = Array::make(n * n, 0.0)
    for i in 0..<n {
      for j in 0..<n {
        let mut s = 0.0
        for p in 0..<n {
          s = s + term[i * n + p] * m[p * n + j]
        }
        nxt[i * n + j] = s * h / k.to_double()
      }
    }
    term = nxt
    for u in 0..<(n * n) {
      out[u] = out[u] + term[u]
    }
    k = k + 1
  }
  let mut acc = out
  for _ in 0..<squarings {
    acc = mat_mul_flat(acc, n, n, acc, n, n)
  }
  acc
}

///|
/// T5-flow-1 流半群殘差：exp(Ms)·exp(Mt) vs exp(M(s+t))。
pub fn flow_semigroup_residual(
  m : Array[Double],
  n : Int32,
  s : Double,
  t : Double,
) -> Double {
  let ps = expm(m, n, s)
  let pt = expm(m, n, t)
  let lhs = mat_mul_flat(ps, n, n, pt, n, n)
  let rhs = expm(m, n, s + t)
  let mut mx = 0.0
  for i in 0..<(n * n) {
    let d = (lhs[i] - rhs[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// 線性映射 f(x) = L·x 之解析 Jacobi = L（常數）。
pub fn linear_jacobi(l : Array[Double]) -> Array[Double] {
  l
}

///|
/// 非線性映射 f(x) = [x₀², sin(x₁)] 之解析 Jacobi：
/// [[2x₀, 0], [0, cos(x₁)]]（2×2）。
pub fn quad_sin_jacobi(x : Array[Double]) -> Array[Double] {
  [2.0 * x[0], 0.0, 0.0, math_cos(x[1])]
}

///|
/// 非線性映射 f(x) = [x₀², sin(x₁)]。
pub fn quad_sin(x : Array[Double]) -> Array[Double] {
  [x[0] * x[0], math_sin(x[1])]
}

///|
fn math_sin(v : Double) -> Double {
  @math.sin(v)
}

///|
fn math_cos(v : Double) -> Double {
  @math.cos(v)
}

///|
/// T5-flow-2 切映射函子性：J(g∘f)(q) = J(g)(f(q))·J(f)(q)。
/// f 線性（L）、g = quad_sin：左側解析直算、右側鏈式法則。
pub fn tangent_functorial_residual(
  l : Array[Double],
  q : Array[Double],
) -> Double {
  // J(f) = L；J(g) 在 f(q)
  let fq = mat_vec(l, q, 2)
  let jg = quad_sin_jacobi(fq)
  let jf = linear_jacobi(l)
  // 鏈式：J(g)·J(f)（2×2 矩陣乘）
  let chained = [
    jg[0] * jf[0] + jg[1] * jf[2],
    jg[0] * jf[1] + jg[1] * jf[3],
    jg[2] * jf[0] + jg[3] * jf[2],
    jg[2] * jf[1] + jg[3] * jf[3],
  ]
  // 左側：J(g∘f) 解析——(g∘f)(x) = [(Lx)₀², sin((Lx)₁)]：
  //   行0 = 2(Lx)₀·L₀、行1 = cos((Lx)₁)·L₁
  let direct = [
    2.0 * fq[0] * l[0],
    2.0 * fq[0] * l[1],
    math_cos(fq[1]) * l[2],
    math_cos(fq[1]) * l[3],
  ]
  let mut mx = 0.0
  for i in 0..<4 {
    let d = (direct[i] - chained[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// 切 lift：(q, v) ↦ (f(q), J_f(q)·v)。
pub fn tangent_lift(
  f : Array[Double],
  jq : Array[Double],
  q : Array[Double],
  v : Array[Double],
) -> Array[Double] {
  let fq = mat_vec(f, q, 2)
  let jv = mat_vec(jq, v, 2)
  [fq[0], fq[1], jv[0], jv[1]]
}

///|
/// 2×2 矩陣 × 長2向量。
fn mat_vec(m : Array[Double], v : Array[Double], n : Int32) -> Array[Double] {
  Array::makei(n, fn(i) {
    let mut s = 0.0
    for j in 0..<n {
      s = s + m[i * n + j] * v[j]
    }
    s
  })
}
