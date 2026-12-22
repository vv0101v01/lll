///|
/// ---------------- 範疇4：時間區間行為層 ----------------
/// 時間軸 T = {0..T_max−1}；開集 = 區間 [a,b]（以遮罩位元表示）；
/// 行為層 F([a,b]) = 軌跡（長 n 向量、區間外 0）；限制 = 截斷。
/// 定理：
///   T4-behav-1(1) 限制函子性：trunc∘trunc = trunc、trunc = id。
///   T4-behav-1(2) 下降：覆蓋 [a,c] = [a,b] ∪ [b,c]（交 = {b}），
///           相容軌跡（在 b 一致）唯一黏合；不相容 → 無黏合。

///|
/// 區間遮罩 [a,b]（含端點）。
pub fn interval_mask(a : Int32, b : Int32) -> Int32 {
  if a < 0 || b < a {
    abort("interval_mask: need 0 ≤ a ≤ b")
  }
  // (2^{b+1} − 1) XOR (2^a − 1)
  (1 << (b + 1)) - 1 - ((1 << a) - 1)
}

///|
/// T4-behav-1(1) 殘差：對 [a,b] ⊇ [c,d] ⊇ [e,f]：限制結合。
pub fn behaviour_functorial_residual(n : Int32) -> Double {
  if n < 6 {
    return 1.0 // 區間遮罩 [1,5] 需長度 ≥ 6
  }
  let m1 = interval_mask(1, 5)
  let m2 = interval_mask(2, 4)
  let m3 = interval_mask(3, 3)
  let s = Array::makei(n, fn(x) {
    if ((m1 >> x) & 1) == 1 {
      x.to_double() * 0.5
    } else {
      0.0
    }
  })
  let left = fn_restrict(fn_restrict(s, m1, m2), m2, m3)
  let right = fn_restrict(s, m1, m3)
  let mut mx = 0.0
  for i in 0..<n {
    let d = (left[i] - right[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  // 恆等限制
  let idr = fn_restrict(s, m1, m1)
  for i in 0..<n {
    let d = (idr[i] - s[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-behav-1b：區間覆蓋黏合——[0,3] = [0,1] ∪ [1,3]（交 {1}）。
/// 相容（t(1) 一致）→ 黏合存在唯一；不相容 → 無黏合。
pub fn behaviour_glue(
  left : Array[Double],
  right : Array[Double],
  n : Int32,
) -> (Array[Double], Bool) {
  if n < 4 {
    return (Array::make(4, 0.0), false)
  }
  let ml = interval_mask(0, 1)
  let mr = interval_mask(1, 3)
  fn_glue(left, ml, right, mr)
}

///|
/// 相容性判定（交點 t=1）。
pub fn behaviour_compatible(
  left : Array[Double],
  right : Array[Double],
) -> Bool {
  (left[1] - right[1]).abs() <= 1.0e-12
}
