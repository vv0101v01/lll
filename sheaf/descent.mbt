///|
/// ---------------- 範疇4：層條件 / 下降條件 ----------------
/// 下降原理（有限點世界 X = {0..n−1}，開集 = 遮罩）：
///   給定覆蓋 W = U ∪ V 之截面 s_U、s_V 且於 U∩V 一致（相容下降數據），
///   存在【唯一】全域截面 s ∈ F(W) 使其限制為 s_U、s_V —— 此即層條件。
/// 反例（預層非層）：邊緣化預層（cat1：聯合 → 邊緣）滿足存在性但【不唯一】
///   （奇偶校驗聯合：相同成對邊緣、相異聯合）。
/// 定理：
///   T4-descent-1a 函式層：相容截面可唯一黏合（存在 + 唯一）。
///   T4-descent-1b 分佈預層：存在（glue2）但不唯一（奇偶見證）→ 非層。

///|
/// T4-descent-1a：給定 U、V（U ∪ V = W）、相容截面 s_u、s_v（交集一致），
/// 黏合 = 逐點放置；回傳 (黏合結果, 是否相容)。
pub fn fn_glue(
  su : Array[Double],
  mask_u : Int32,
  sv : Array[Double],
  mask_v : Int32,
) -> (Array[Double], Bool) {
  if su.length() != sv.length() {
    abort("fn_glue: section length mismatch")
  }
  if su.length() < 32 &&
    (mask_u >= 1 << su.length() || mask_v >= 1 << sv.length()) {
    abort("fn_glue: mask exceeds section length")
  }
  // 相容性：交集上一致
  let mut ok = true
  for x in 0..<su.length() {
    if ((mask_u >> x) & 1) == 1 && ((mask_v >> x) & 1) == 1 {
      if (su[x] - sv[x]).abs() > 1.0e-12 {
        ok = false
      }
    }
  }
  // 放置：U 內取 s_u（交集上相容故與 s_v 一致），否則 V 內取 s_v
  let g = Array::makei(su.length(), fn(x) {
    let inu = ((mask_u >> x) & 1) == 1
    if inu {
      su[x]
    } else if ((mask_v >> x) & 1) == 1 {
      sv[x]
    } else {
      0.0
    }
  })
  (g, ok)
}

///|
/// 唯一性見證：任意兩黏合結果相等（給定相容數據，黏合被限制唯一決定）。
pub fn fn_glue_unique(
  su : Array[Double],
  mask_u : Int32,
  sv : Array[Double],
  mask_v : Int32,
) -> Bool {
  let (g1, ok) = fn_glue(su, mask_u, sv, mask_v)
  if !ok {
    return false
  }
  // 第二黏合 = 交換 U/V 順序
  let (g2, _) = fn_glue(sv, mask_v, su, mask_u)
  fn_eq(g1, g2)
}

///|
/// 奇偶校驗聯合（3 變數全域位元編碼，遮罩 0b111）：
/// even：質量在偶校驗位元組合；odd：奇校驗。兩者成對邊緣全同。
pub fn parity_joint(even : Bool) -> @markov.Kernel {
  @markov.mk_kernel(1, 8, fn(_, col) {
    let b0 = col & 1
    let b1 = (col >> 1) & 1
    let b2 = (col >> 2) & 1
    let par = (b0 + b1 + b2) % 2
    let want = if even { 0 } else { 1 }
    if par == want {
      0.25
    } else {
      0.0
    }
  })
}

///|
/// T4-descent-1b：奇偶兩聯合之成對邊緣全同（max_diff < eps）、聯合相異。
/// （邊緣化用 cat1 restrict：遮罩 0b011、0b110、0b101。）
pub fn parity_witness() -> Bool {
  let e = parity_joint(true)
  let o = parity_joint(false)
  // 聯合相異
  let mut diff = 0.0
  for c in 0..<8 {
    let d = (@markov.at(e, 0, c) - @markov.at(o, 0, c)).abs()
    if d > diff {
      diff = d
    }
  }
  if diff < 1.0e-9 {
    return false
  }
  // 三個成對邊緣全同
  let masks = [0b011, 0b110, 0b101]
  for m in masks {
    let me = @markov.restrict(e, 0b111, m)
    let mo = @markov.restrict(o, 0b111, m)
    if @markov.max_diff(me, mo) > 1.0e-12 {
      return false
    }
  }
  true
}

///|
/// 分佈預層存在性：給定相容成對邊緣（由奇偶例取 μ_{01}），glue2 產生聯合
/// 且其邊緣復原（= cat1 黏合公式沿用）。
pub fn joint_from_pair_marginals() -> Bool {
  let e = parity_joint(true)
  let mu01 = @markov.restrict(e, 0b111, 0b011)
  let mu12 = @markov.restrict(e, 0b111, 0b110)
  let j = @markov.glue2(mu01, 0b011, mu12, 0b110)
  let r01 = @markov.restrict(j, 0b111, 0b011)
  let r12 = @markov.restrict(j, 0b111, 0b110)
  @markov.max_diff(r01, mu01) < 1.0e-9 && @markov.max_diff(r12, mu12) < 1.0e-9
}
