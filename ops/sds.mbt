///|
/// ---------------- 範疇5：隨機動力系統 ----------------
/// 時間-1 馬可夫核 P（列隨機矩陣，@markov.Kernel 編碼）驅動之隨機動力
/// 系統 x_{t+1} ~ P(x_t, ·)；冪 P^k 為 k 步轉移。
/// 定理：
///   T5-sds-1 Chapman–Kolmogorov：P^{k+m} = P^k·P^m（殘差 < eps）。
///   T5-sds-2 不動分佈：ergodic P 之迭代 π_{t+1} = π_t·P 收斂
///           （邊緣殘差 → 0）且兩初值趨同一極限（殘差 < eps）。

///|
/// 核冪：P^k（列隨機保持）。
pub fn kernel_pow(p : @markov.Kernel, k : Int32) -> @markov.Kernel {
  let n = p.rows
  if p.cols != n || k < 1 {
    abort("kernel_pow: need square kernel, k ≥ 1")
  }
  let mut acc = @markov.mk_kernel(n, n, fn(i, j) { @markov.at(p, i, j) })
  let mut t = 1
  while t < k {
    let next = @markov.mk_kernel(n, n, fn(i, j) {
      let mut s = 0.0
      let mut r = 0
      while r < n {
        s = s + @markov.at(acc, i, r) * @markov.at(p, r, j)
        r = r + 1
      }
      s
    })
    acc = next
    t = t + 1
  }
  acc
}

///|
/// 核矩陣乘 C = A·B（n×n）。
pub fn kernel_mul(a : @markov.Kernel, b : @markov.Kernel) -> @markov.Kernel {
  let n = a.rows
  if a.cols != n || b.rows != n || b.cols != n {
    abort("kernel_mul: shape mismatch")
  }
  @markov.mk_kernel(n, n, fn(i, j) {
    let mut s = 0.0
    let mut r = 0
    while r < n {
      s = s + @markov.at(a, i, r) * @markov.at(b, r, j)
      r = r + 1
    }
    s
  })
}

///|
/// 兩核最大差。
pub fn kernel_max_diff(a : @markov.Kernel, b : @markov.Kernel) -> Double {
  @markov.max_diff(a, b)
}

///|
/// T5-sds-1 Chapman–Kolmogorov 殘差：P^k·P^m vs P^{k+m}。
pub fn chapman_kolmogorov_residual(
  p : @markov.Kernel,
  k : Int32,
  m : Int32,
) -> Double {
  let lhs = kernel_mul(kernel_pow(p, k), kernel_pow(p, m))
  let rhs = kernel_pow(p, k + m)
  kernel_max_diff(lhs, rhs)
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
    if d > mx {
      mx = d
    }
  }
  mx
}

///|
/// T5-sds-2(1) 不動邊緣殘差：‖π_k·P − π_k‖（收斂後 → 0）。
pub fn stationary_residual(
  pi0 : Array[Double],
  p : @markov.Kernel,
  k : Int32,
) -> Double {
  let pk = dist_iterate(pi0, p, k)
  let nxt = dist_step(pk, p)
  dist_max_diff(pk, nxt)
}

///|
/// T5-sds-2(2) 兩初值收斂一致：‖π_k^{(1)} − π_k^{(2)}‖。
pub fn ergodic_convergence_residual(
  pi1 : Array[Double],
  pi2 : Array[Double],
  p : @markov.Kernel,
  k : Int32,
) -> Double {
  dist_max_diff(dist_iterate(pi1, p, k), dist_iterate(pi2, p, k))
}

///|
/// 測試用 ergodic 核：兩狀態雙向鏈（自環保非周期）。
pub fn ergodic_kernel2(r : Double) -> @markov.Kernel {
  // P = [[1−r, r], [r, 1−r]]，0 < r < 1（非周期遍歷）
  if r <= 0.0 || r >= 1.0 {
    abort("ergodic_kernel2: need 0 < r < 1")
  }
  @markov.mk_kernel(2, 2, fn(i, j) { if i == j { 1.0 - r } else { r } })
}
