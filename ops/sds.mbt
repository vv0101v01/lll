///|
/// ---------------- 範疇5.11：隨機動態系統與遍歷收斂（SDS）----------------
/// 實作結構（與範疇1 `@markov`、範疇3 `@fep.ness`、範疇5.8 `tangent` 統一）：
///   - `kernel_mul` 直接委派範疇1 `@markov.compose(b, a)`（消除重複迴圈）；
///   - `kernel_pow` 採 O(log k) 二進位快速冪；
///   - `kernel_max_diff` 直接委派 `@markov.max_diff`；
///   - **範疇3 橋接** `sds_exact_stationary` & `sds_ness_bridge_residual`：
///     交叉驗證冪次疊代 `dist_iterate` 與範疇3 線性精確解 `@fep.stationary(p)`；
///   - **連續↔離散橋接** `sds_generator_ck_residual`：
///     驗證連續生成元流 `P_t = markov_generator_flow(Q, n, t)` 為列隨機核並滿足 Chapman–Kolmogorov！
///
/// 定理：
///   T5-sds-1 Chapman–Kolmogorov 方程：P^{s+t} = P^s · P^t。
///   T5-sds-2 不可約非週期鏈遍歷收斂：不同初態收斂至唯一平穩分佈 π（π·P = π）。
///   T5-sds-3 範疇3↔5 NESS 橋接：冪次收斂極限 ≡ `@fep.stationary(P)` 且平穩殘差 = 0。
///   T5-sds-4 連續生成元橋接：`markov_generator_flow(Q, s) · markov_generator_flow(Q, t) = markov_generator_flow(Q, s+t)`。

///|
/// 兩馬可夫核矩陣乘積 a · b（直接委派範疇1 `@markov.compose(b, a)`）。
pub fn kernel_mul(a : @markov.Kernel, b : @markov.Kernel) -> @markov.Kernel {
  @markov.compose(b, a)
}

///|
/// 馬可夫核 k 次冪 P^k（O(log k) 二進位快速冪；k = 0 為單位核 I_n）。
pub fn kernel_pow(p : @markov.Kernel, k : Int32) -> @markov.Kernel {
  guard p.rows == p.cols && k >= 0 else {
    abort("kernel_pow: need square kernel and k >= 0")
  }
  if k == 0 {
    return @markov.idn(p.rows)
  }
  let mut base = p
  let mut exp = k
  let mut acc = @markov.idn(p.rows)
  while exp > 0 {
    if exp % 2 == 1 {
      acc = kernel_mul(acc, base)
    }
    exp = exp / 2
    if exp > 0 {
      base = kernel_mul(base, base)
    }
  }
  acc
}

///|
/// 兩核最大元素絕對差（直接委派範疇1 `@markov.max_diff`）。
pub fn kernel_max_diff(a : @markov.Kernel, b : @markov.Kernel) -> Double {
  @markov.max_diff(a, b)
}

///|
/// T5-sds-1 Chapman–Kolmogorov 殘差：‖P^{s+t} − P^s · P^t‖。
pub fn chapman_kolmogorov_residual(
  p : @markov.Kernel,
  s : Int32,
  t : Int32,
) -> Double {
  let lhs = kernel_pow(p, s + t)
  let rhs = kernel_mul(kernel_pow(p, s), kernel_pow(p, t))
  kernel_max_diff(lhs, rhs)
}

///|
/// T5-sds-2(a) 平穩殘差：自初態 pi0 走 k 步得 π_k，計算 ‖π_k · P − π_k‖。
pub fn stationary_residual(
  pi0 : Array[Double],
  p : @markov.Kernel,
  k : Int32,
) -> Double {
  let pk = dist_iterate(pi0, p, k)
  let next = dist_step(pk, p)
  dist_max_diff(next, pk)
}

///|
/// T5-sds-2(b) 遍歷唯一性殘差：兩不同初態 pi1, pi2 走 k 步後之分佈差。
pub fn ergodic_convergence_residual(
  pi1 : Array[Double],
  pi2 : Array[Double],
  p : @markov.Kernel,
  k : Int32,
) -> Double {
  dist_max_diff(dist_iterate(pi1, p, k), dist_iterate(pi2, p, k))
}

///|
/// 兩態不可約非週期馬可夫鏈 [[1-α, α], [α, 1-α]]（0 < α < 1）。
pub fn ergodic_kernel2(alpha : Double) -> @markov.Kernel {
  guard alpha > 0.0 && alpha < 1.0 else {
    abort("ergodic_kernel2: alpha must be in (0, 1)")
  }
  @markov.Kernel::flat(rows=2, cols=2, [1.0 - alpha, alpha, alpha, 1.0 - alpha])
}

///|
/// 範疇3 精確平穩分佈（委派 `@fep.stationary(p)`）。
pub fn sds_exact_stationary(p : @markov.Kernel) -> @markov.Kernel {
  @fep.stationary(p)
}

///|
/// T5-sds-3 範疇3↔5 NESS 橋接殘差：
/// 比較冪次收斂 `dist_iterate(δ_0, p, steps)` 與範疇3 線性精確解 `@fep.stationary(p)`，
/// 並驗證 `@fep.stationary_residual`。
pub fn sds_ness_bridge_residual(p : @markov.Kernel, steps : Int32) -> Double {
  guard p.rows == p.cols && steps >= 1 else {
    abort("sds_ness_bridge_residual: invalid kernel or steps")
  }
  let exact = @fep.stationary(p)
  let init = [ for i in 0..<p.rows => if i == 0 { 1.0 } else { 0.0 } ]
  let approx = dist_iterate(init, p, steps)
  let d1 = dist_max_diff(approx, @markov.contiguous_buf(exact))
  let d2 = @fep.stationary_residual(exact, p)
  max_err(d1, d2)
}

///|
/// T5-sds-4 連續生成元↔離散 Chapman–Kolmogorov 橋接殘差：
/// 對 Q-矩陣生成 `P_s, P_t, P_{s+t}`，驗證三者皆列隨機且 `P_s · P_t = P_{s+t}`。
pub fn sds_generator_ck_residual(
  q : Array[Double],
  n : Int32,
  s : Double,
  t : Double,
) -> Double {
  let ps = markov_generator_flow(q, n, s)
  let pt = markov_generator_flow(q, n, t)
  let pst = markov_generator_flow(q, n, s + t)
  if !@markov.is_stochastic(ps) ||
    !@markov.is_stochastic(pt) ||
    !@markov.is_stochastic(pst) {
    return 1.0
  }
  kernel_max_diff(kernel_mul(ps, pt), pst)
}
