///|
/// ---------------- 範疇3：非平衡穩態（NESS） ----------------
/// 有限狀態馬可夫鏈的穩態 πP = π 與熵產生率（EPR）：
///     EPR = Σ_{i,j} (π_iP_ij − π_jP_ji)·ln(π_iP_ij / (π_jP_ji))（0ln0 ≔ 0）。
/// 定理：
///   T3-ness-1 可逆（細緻平衡）⇔ EPR = 0；非可逆循環鏈 EPR > 0（見證）。
///           穩態殘差 ‖πP − π‖ ≈ 0（線性方程組精確求解）。

///|
/// 線性方程組 Ax = b（n×n，高斯消去 + 部分主元）。
pub fn solve_linear(
  a : Array[Array[Double]],
  b : Array[Double],
) -> Array[Double] {
  let n = b.length()
  if a.length() != n || n < 1 {
    abort("solve_linear: shape mismatch")
  }
  // 增廣拷貝
  let m = Array::makei(n, fn(i) {
    Array::makei(n + 1, fn(j) { if j < n { a[i][j] } else { b[i] } })
  })
  for col in 0..<n {
    // 部分主元
    let mut piv = col
    for r in col..<n {
      if m[r][col].abs() > m[piv][col].abs() {
        piv = r
      }
    }
    if m[piv][col].abs() < 1.0e-300 {
      abort("solve_linear: singular")
    }
    if piv != col {
      let tmp = m[col]
      m[col] = m[piv]
      m[piv] = tmp
    }
    for r in (col + 1)..<n {
      let f = m[r][col] / m[col][col]
      if f != 0.0 {
        for c in col..<(n + 1) {
          m[r][c] = m[r][c] - f * m[col][c]
        }
      }
    }
  }
  let x = Array::make(n, 0.0)
  for idx in 0..<n {
    let i = n - 1 - idx
    let mut s = m[i][n]
    for j in (i + 1)..<n {
      s = s - m[i][j] * x[j]
    }
    x[i] = s / m[i][i]
  }
  x
}

///|
/// 穩態分佈：解 π(P − I) = 0，即 (Pᵀ − I)π = 0，且 Σπ = 1（末列換成歸一化）。
pub fn stationary(p : @markov.Kernel) -> @markov.Kernel {
  let n = p.rows
  if p.cols != n || n < 2 {
    abort("stationary: need square kernel n≥2")
  }
  let a = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      @markov.at(p, j, i) - (if i == j { 1.0 } else { 0.0 })
    })
  })
  let b = Array::make(n, 0.0)
  // 替換末列為 Σπ = 1
  for j in 0..<n {
    a[n - 1][j] = 1.0
  }
  b[n - 1] = 1.0
  // 只求解一次（原實作在 Kernel::dist 閉包內重解 n 次，O(n⁴) 浪費）
  let pi = solve_linear(a, b)
  // 暫態之零質量可能帶 −1e-17 級捨入誤差
  @markov.Kernel::dist(n, fn(i) {
    if pi[i] < 0.0 && pi[i] > -1.0e-12 {
      0.0
    } else {
      pi[i]
    }
  })
}

///|
/// 熵產生率 EPR（0·ln0 ≔ 0；單向流（分母 0）→ +1e300）。
pub fn entropy_production_rate(
  pi : @markov.Kernel,
  p : @markov.Kernel,
) -> Double {
  let n = p.rows
  if pi.rows != 1 || pi.cols != n {
    abort("entropy_production_rate: shape mismatch")
  }
  let mut acc = 0.0
  for i in 0..<n {
    for j in 0..<n {
      if i != j {
        let a = @markov.at(pi, 0, i) * @markov.at(p, i, j)
        let b = @markov.at(pi, 0, j) * @markov.at(p, j, i)
        if a > 0.0 {
          if b <= 0.0 {
            return 1.0e300
          }
          acc = acc + (a - b) * @math.ln(a / b)
        }
      }
    }
  }
  acc
}

///|
/// 細緻平衡（可逆）殘差：max_{i,j} |π_iP_ij − π_jP_ji|。
pub fn reversibility_residual(
  pi : @markov.Kernel,
  p : @markov.Kernel,
) -> Double {
  let n = p.rows
  let mut m = 0.0
  for i in 0..<n {
    for j in 0..<n {
      let d = (@markov.at(pi, 0, i) * @markov.at(p, i, j) -
      @markov.at(pi, 0, j) * @markov.at(p, j, i)).abs()
      if d > m || d.is_nan() {
        m = d
      }
    }
  }
  m
}

///|
/// 穩態殘差 ‖πP − π‖_max。
pub fn stationary_residual(pi : @markov.Kernel, p : @markov.Kernel) -> Double {
  let np = @markov.pushforward(pi, p)
  @markov.max_diff(np, pi)
}
