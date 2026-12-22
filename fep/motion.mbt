///|
/// ---------------- 範疇3：廣義運動座標 ----------------
/// 廣義運動座標 = 各階導數顯式入態：d = (f(0), f'(0), f''(0), …)，
/// 微分算子 D 為移位（D^k d 取第 k 階導數），D^{n} = 0（冪零）。
/// 演化算子 exp(tD) = Σ_{k<n} t^k/k!·D^k（級數終止）。
/// 定理：
///   T3-gm-1 冪零性 D^n = 0（D^{n−1} ≠ 0）；exp(tD) 兩條計算路徑一致；
///           首分量 Σ_k t^k/k!·d_k = f(t)（由導數樣本重構/外插多项式）。

///|
/// 移位微分算子 D（n×n，row-major）：D[i][i+1] = 1（冪零）。
pub fn motion_shift(n : Int32) -> Array[Double] {
  if n < 1 {
    abort("motion_shift: n ≥ 1")
  }
  let m = Array::make(n * n, 0.0)
  for i in 0..<(n - 1) {
    m[i * n + i + 1] = 1.0
  }
  m
}

///|
/// row-major n×n 矩陣乘。
pub fn mmul(a : Array[Double], b : Array[Double], n : Int32) -> Array[Double] {
  let out = Array::make(n * n, 0.0)
  for i in 0..<n {
    for k in 0..<n {
      let aik = a[i * n + k]
      if aik != 0.0 {
        for j in 0..<n {
          out[i * n + j] = out[i * n + j] + aik * b[k * n + j]
        }
      }
    }
  }
  out
}

///|
/// 矩陣冪（m^p，p ≥ 0）。
pub fn mpow(m : Array[Double], n : Int32, p : Int32) -> Array[Double] {
  let mut out = Array::make(n * n, 0.0)
  for i in 0..<n {
    out[i * n + i] = 1.0
  }
  let mut k = 0
  while k < p {
    out = mmul(out, m, n)
    k = k + 1
  }
  out
}

///|
/// exp(tD)·v 的兩種算法之一：級數 Σ t^k/k!·D^k v（直接作用於向量）。
pub fn motion_expmv_series(
  dv : Array[Double],
  t : Double,
  n : Int32,
) -> Array[Double] {
  let d = motion_shift(n)
  let mut term = dv // k=0
  let out = Array::make(n, 0.0)
  for i in 0..<n {
    out[i] = dv[i]
  }
  let mut fact = 1.0
  let mut k = 1
  while k < n {
    fact = fact * k.to_double()
    term = mv_row(d, term, n)
    let c = @math.pow(t, k.to_double()) / fact
    for i in 0..<n {
      out[i] = out[i] + c * term[i]
    }
    k = k + 1
  }
  out
}

///|
/// 矩陣 × 向量。
pub fn mv_row(m : Array[Double], v : Array[Double], n : Int32) -> Array[Double] {
  Array::makei(n, fn(i) {
    let mut s = 0.0
    for j in 0..<n {
      s = s + m[i * n + j] * v[j]
    }
    s
  })
}

///|
/// exp(tD)·v 的算法二：先算 E = Σ t^k/k!·D^k（矩陣級數），再乘 v。
pub fn motion_expmv_matrix(
  v : Array[Double],
  t : Double,
  n : Int32,
) -> Array[Double] {
  let d = motion_shift(n)
  let out = Array::make(n * n, 0.0)
  for i in 0..<n {
    out[i * n + i] = 1.0
  }
  let mut pk = motion_shift(n) // D^1
  let mut fact = 1.0
  let mut k = 1
  while k < n {
    fact = fact * k.to_double()
    let c = @math.pow(t, k.to_double()) / fact
    for i in 0..<(n * n) {
      out[i] = out[i] + c * pk[i]
    }
    if k + 1 < n {
      pk = mmul(pk, d, n)
    }
    k = k + 1
  }
  mv_row(out, v, n)
}

///|
/// T3-gm-1a 冪零殘差：‖D^n‖_max（應 = 0）與 ‖D^{n−1}‖（應 > 0）。
pub fn motion_nilpotent_residual(n : Int32) -> Double {
  let d = motion_shift(n)
  let dn = mpow(d, n, n)
  let mut m = 0.0
  for v in dn {
    let a = v.abs()
    if a > m || a.is_nan() {
      m = a
    }
  }
  m
}

///|
/// T3-gm-1b 兩算法一致性：‖exp(tD)v（級數） − exp(tD)v（矩陣）‖。
pub fn motion_expmv_agreement(
  v : Array[Double],
  t : Double,
  n : Int32,
) -> Double {
  let a = motion_expmv_series(v, t, n)
  let b = motion_expmv_matrix(v, t, n)
  let mut m = 0.0
  for i in 0..<n {
    let dr = (a[i] - b[i]).abs()
    if dr > m || dr.is_nan() {
      m = dr
    }
  }
  m
}

///|
/// T3-gm-1c 重構：首分量 exp(tD)d|₀ = Σ t^k/k! d_k 應等於 f(t)。
/// f(t) = c₀ + c₁t + c₂t² + …（導數向量 d = (c₀, 1!c₁, 2!c₂, …)）。
pub fn motion_reconstruct_residual(
  coeffs : Array[Double],
  t : Double,
) -> Double {
  let n = coeffs.length()
  if n < 1 {
    abort("motion_reconstruct_residual: empty")
  }
  // d_k = k!·c_k
  let d = Array::makei(n, fn(k) {
    let mut f = 1.0
    for i in 2..<(k + 1) {
      f = f * i.to_double()
    }
    f * coeffs[k]
  })
  let x = motion_expmv_series(d, t, n)
  // f(t) 直接多項式求值
  let mut expect = 0.0
  let mut tp = 1.0
  for k in 0..<n {
    expect = expect + coeffs[k] * tp
    tp = tp * t
  }
  (x[0] - expect).abs()
}
