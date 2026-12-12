///|
/// ---------------- 範疇4：層化函子 ----------------
/// 常數預層 C：C(U) = R（全體實數）、限制恆等。
/// 定理：
///   T4-sheaf-1a 常數預層【不是層】：X = {0,1} 被 {0}、{1} 覆蓋，
///           任意 s_0 ≠ s_1 相容（交集空、相容性空真）但無黏合（限制恆等迫使 s = s_0 = s_1）。
///   T4-sheaf-1b 層化 C⁺(U) = R^U（逐點函式層）為層；單位 η(c) = 常數函式
///           自然（與限制交換）；η 單射；F⁺ 修復存在與唯一。

///|
/// 常數預層的層化：η : C(U) → R^U，c ↦ 常數向量（支撐於 U）。
pub fn sheafify_const(c : Double, mask_u : Int32, n : Int32) -> Array[Double] {
  Array::makei(n, fn(x) { if ((mask_u >> x) & 1) == 1 { c } else { 0.0 } })
}

///|
/// T4-sheaf-1a 失敗見證：s_0 ≠ s_1 相容但不可黏合。
/// 回傳 true 表見證成立（預層非層）。
pub fn const_presheaf_failure() -> Bool {
  let mask_u = 0b11 // X = {0,1}
  let s0 = 0.0
  let s1 = 1.0
  // 相容性：交集 {0}∩{1} = ∅ —— 空真
  let compatible = true
  // 黏合要求：t ∈ C(U) = R 且 res_{ {0},U}(t) = t = s0、res_{ {1},U}(t) = t = s1
  let glue_exists = s0 == s1
  let _ = mask_u // 常數預層之限制與遮罩無關（值恆同）
  compatible && !glue_exists
}

///|
/// T4-sheaf-1b(1)：層化結果通過層條件——對任意覆蓋 {U,V} 與相容
/// 常數芽（η 像），黏合存在唯一（= fn_glue 對常數像）。
pub fn sheafify_glue_ok(
  c : Double,
  mask_u : Int32,
  mask_v : Int32,
  n : Int32,
) -> Bool {
  let su = sheafify_const(c, mask_u, n)
  let sv = sheafify_const(c, mask_v, n)
  let (g, ok) = fn_glue(su, mask_u, sv, mask_v)
  if !ok {
    return false
  }
  // 黏合 = 常數 c（在 U∪V 上）且唯一
  let w = mask_u | mask_v
  for x in 0..<n {
    if ((w >> x) & 1) == 1 {
      if (g[x] - c).abs() > 1.0e-12 {
        return false
      }
    } else if g[x].abs() > 1.0e-12 {
      return false
    }
  }
  fn_glue_unique(su, mask_u, sv, mask_v)
}

///|
/// T4-sheaf-1b(2)：單位自然——η(res s) = res(η s)（常數預層限制恆等）。
pub fn sheafify_unit_natural(
  c : Double,
  mask_u : Int32,
  mask_v : Int32,
  n : Int32,
) -> Double {
  // 左：先取限制（常數預層：c 不變）再 η
  let left = sheafify_const(c, mask_v, n)
  // 右：先 η 再函式限制
  let right = fn_restrict(sheafify_const(c, mask_u, n), mask_u, mask_v)
  let mut mx = 0.0
  for i in 0..<n {
    let d = (left[i] - right[i]).abs()
    if d > mx {
      mx = d
    }
  }
  mx
}
