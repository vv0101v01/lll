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
/// 核矩陣乘 C = A·B（n×n）：委派公理層 compose（A 在左 ⟹ compose(b, a)）。
pub fn kernel_mul(a : @markov.Kernel, b : @markov.Kernel) -> @markov.Kernel {
  if a.cols != b.rows {
    abort("kernel_mul: shape mismatch")
  }
  @markov.compose(b, a)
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
/// T5-sds-2(1) 不動邊緣殘差：‖π_k·P − π_k‖（收斂後 → 0）。
/// 實作委託 @fep.stationary_residual（pushforward 形式）：先迭代 k 步，
/// 再以列核表示 π_k——與 fep 同一數學，消除跨範疇重複。
pub fn stationary_residual(
  pi0 : Array[Double],
  p : @markov.Kernel,
  k : Int32,
) -> Double {
  let pk = dist_iterate(pi0, p, k)
  let pi = @markov.mk_kernel(1, pk.length(), fn(_i, j) { pk[j] })
  @fep.stationary_residual(pi, p)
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
