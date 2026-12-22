///|
/// ---------------- 範疇4：截面、莖與芽 ----------------
/// 芽：s ∈ F(U)（x ∈ U）在 x 之芽 = 等價類 [s]_x（某鄰域上相等）。
/// 莖： stalk_x = 全體芽；限制誘導 germ_x : F(U) → stalk_x。
/// 層公理 ⟺ 各點之芽決定截面（函式層：逐點值相等 ⇒ 截面相等）。
/// 定理：
///   T4-germ-1a 限制保芽：germ(res_{V→U} s, x) = germ(s, x)（x ∈ V）。
///   T4-germ-1b 芽決定截面（函式層單射）；分佈預層反例：全點芽相同
///           （單變數邊緣全同）而聯合相異（奇偶見證）→ 非層。

///|
/// 芽值（函式層：截面在 x 之值；x ∉ 支撐則 0）。
pub fn germ_value(v : Array[Double], mask_u : Int32, x : Int32) -> Double {
  if x < 0 || x >= v.length() {
    abort("germ_value: out of range")
  }
  if ((mask_u >> x) & 1) == 0 {
    0.0
  } else {
    v[x]
  }
}

///|
/// T4-germ-1a 殘差：對所有 x ∈ V：|germ(trunc s, x) − germ(s, x)|。
pub fn germ_restrict_residual(
  v : Array[Double],
  mask_u : Int32,
  mask_v : Int32,
) -> Double {
  let w = fn_restrict(v, mask_u, mask_v)
  let mut mx = 0.0
  for x in 0..<v.length() {
    if ((mask_v >> x) & 1) == 1 {
      let d = (germ_value(w, mask_v, x) - germ_value(v, mask_u, x)).abs()
      if d > mx || d.is_nan() {
        mx = d
      }
    }
  }
  mx
}

///|
/// T4-germ-1b（單射）：兩截面在 U 全點芽相同 ⟹ 截面相等。
pub fn germs_determine(
  v1 : Array[Double],
  v2 : Array[Double],
  mask_u : Int32,
) -> Bool {
  if !fn_valid(v1, mask_u) || !fn_valid(v2, mask_u) {
    return false
  }
  for x in 0..<v1.length() {
    if ((mask_u >> x) & 1) == 1 {
      if !((germ_value(v1, mask_u, x) - germ_value(v2, mask_u, x)).abs() <=
        1.0e-12) {
        return false
      }
    }
  }
  fn_eq(v1, v2)
}

///|
/// T4-germ-1b 反例（分佈預層非層）：奇偶聯合的所有單點芽（單變數邊緣）
/// 全同而聯合相異。
pub fn germ_presheaf_failure() -> Bool {
  let e = parity_joint(true)
  let o = parity_joint(false)
  for v in 0..<3 {
    let m = 1 << v
    let me = @markov.restrict(e, 0b111, m)
    let mo = @markov.restrict(o, 0b111, m)
    if !(@markov.max_diff(me, mo) <= 1.0e-12) {
      return false
    }
  }
  // 聯合相異（單點芽 = 單變數邊緣已全同）
  let mut diff = 0.0
  for c in 0..<8 {
    let d = (@markov.at(e, 0, c) - @markov.at(o, 0, c)).abs()
    if d > diff {
      diff = d
    }
  }
  diff > 1.0e-9
}
