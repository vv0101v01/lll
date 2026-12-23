///|
/// ---------------- 範疇5 共享操作元介面與分佈演化 ----------------
/// 平面矩陣／向量原語在 `edsl_low/flat.mbt`；本檔只留：
///   - `dist_step` 直接委派範疇1 `@markov.pushforward`（零拷貝包裝輸入緩衝）；
///   - `OperadMorphism` trait 統一 `TypedOp` 與 `Circuit` 之域／餘域／核語意介面。

///|
using @edsl_low {
  mat_add_flat,
  mat_block_diag,
  mat_identity_flat,
  mat_mul_flat,
  mat_scale_flat,
  mat_sub_flat,
  mat_transpose_flat,
  mat_vec_flat,
  vec_max_diff,
}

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
