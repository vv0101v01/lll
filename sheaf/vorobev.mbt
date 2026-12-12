///|
/// ---------------- 範疇4：沃羅比約夫定理與語境性 ----------------
/// 測量情境：變數集（遮罩位元）+ 語境族（超邊）。
/// 沃羅比約夫條件 ⟺ 語境超圖具【連結樹】（running intersection：
/// 存在語境序 C_1..C_m 使 ∀k>1: C_k ∩ (∪_{j<k} C_j) ⊆ C_j 對某 j<k）。
/// 定理：
///   T4-vorobev-1a 連結樹情境：任意相容邊緣族沿樹黏合存在（glue2 鏈）。
///   T4-vorobev-1b 非連結樹（三角環）：存在相容邊緣無聯合
///           （cat1 不相容證書 certify_inconsistent = true）⟹ 語境性。

///|
/// 連結樹判定（running intersection）：嘗試所有語境排列。
pub fn has_join_tree(contexts : Array[Int32]) -> Bool {
  let m = contexts.length()
  if m < 2 {
    return true
  }
  // 窮舉排列（m ≤ 6）；起點遍歷所有語境（連結樹未必以 index 0 起）
  if m > 6 {
    abort("has_join_tree: m must be ≤ 6")
  }
  let perm = Array::make(m, 0)
  for start in 0..<m {
    perm[0] = start
    if has_join_tree_perm(contexts, perm, 1) {
      return true
    }
  }
  false
}

///|
fn has_join_tree_perm(
  contexts : Array[Int32],
  order : Array[Int32],
  k : Int32,
) -> Bool {
  let m = contexts.length()
  if k >= m {
    return true
  }
  // 嘗試把每個未用語境放到第 k 位
  let used = Array::make(m, false)
  let mut i = 0
  while i < k {
    used[order[i]] = true
    i = i + 1
  }
  let mut c = 0
  while c < m {
    if !used[c] {
      // 檢查 running intersection：C_c ∩ (已置語境聯集) ⊆ 某已置語境
      let mut union_prev = 0
      let mut idx = 0
      while idx < k {
        union_prev = union_prev | contexts[order[idx]]
        idx = idx + 1
      }
      let inter = contexts[c] & union_prev
      let mut ok = false
      let mut j = 0
      while j < k {
        if (inter & contexts[order[j]]) == inter {
          ok = true
        }
        j = j + 1
      }
      if ok {
        order[k] = c
        if has_join_tree_perm(contexts, order, k + 1) {
          return true
        }
      }
    }
    c = c + 1
  }
  false
}

///|
/// 沿連結樹順序黏合邊緣（compat → 聯合）：
/// 迭代 glue2：joint_{t} = glue2(joint_{t−1}, marg_t)。
/// 要求各邊緣與當前累積聯集之交集一致（相容性由呼叫端保證）。
pub fn glue_along_tree(
  margs : Array[@markov.Kernel],
  masks : Array[Int32],
  order : Array[Int32],
) -> @markov.Kernel {
  let m = margs.length()
  if masks.length() != m || order.length() != m {
    abort("glue_along_tree: shape mismatch")
  }
  let mut joint = margs[order[0]]
  let mut mask_u = masks[order[0]]
  let mut t = 1
  while t < m {
    let oi = order[t]
    joint = @markov.glue2(joint, mask_u, margs[oi], masks[oi])
    mask_u = mask_u | masks[oi]
    t = t + 1
  }
  joint
}

///|
/// 邊緣復原檢驗：聯合在各語境遮罩上之邊緣 = 原邊緣。
pub fn marginals_restored(
  joint : @markov.Kernel,
  margs : Array[@markov.Kernel],
  masks : Array[Int32],
) -> Bool {
  let mut union = 0
  for m in masks {
    union = union | m
  }
  for i in 0..<masks.length() {
    let got = @markov.restrict(joint, union, masks[i])
    if @markov.max_diff(got, margs[i]) > 1.0e-9 {
      return false
    }
  }
  true
}

///|
/// 三角情境（非連結樹）語境性見證：
/// μ_{AB}：A=B（函式）、μ_{BC}：B=C（函式）、μ_{CA}：C≠A（函式）；
/// 三者單變數邊緣全同（uniform）故兩兩相容，但無聯合。
/// 回傳 (has_join_tree=false, 證書=true)。
pub fn triangle_contextuality() -> (Bool, Bool) {
  let contexts = [0b011, 0b110, 0b101] // AB, BC, CA
  let jt = has_join_tree(contexts)
  // μ_BA（B 為公共變數之函式 A=B）：遮罩 0b011（A=bit0,B=bit1）
  // 用 certify_inconsistent(μ_AB, mask_AB, μ_AC??)——公共變數取 B：
  // mu_ab := μ_{B A}（遮罩 0b011，B=bit1：A = B）
  // mu_ac := μ_{B C}（遮罩 0b110：C = B）
  // mu_bc := μ_{A C}（遮罩 0b101：A ≠ C）
  let mu_ba = @markov.mk_kernel(1, 4, fn(_, col) {
    // col 索引（全局位元）：bit0=A、bit1=B；A=B ⟹ col ∈ {0b00, 0b11}
    if (col & 0b11) == 0b00 || (col & 0b11) == 0b11 {
      if (col | 0b011) == 0b011 {
        0.5
      } else {
        0.0
      }
    } else {
      0.0
    }
  })
  let mu_bc = @markov.mk_kernel(1, 8, fn(_, col) {
    // 遮罩 0b110：bit1=B、bit2=C；C = B ⟹ (B,C) ∈ {00,11} → col ∈ {0b000,0b110}
    let bc = (col >> 1) & 0b11
    if bc == 0b00 || bc == 0b11 {
      if (col | 0b110) == 0b110 {
        0.5
      } else {
        0.0
      }
    } else {
      0.0
    }
  })
  let mu_ac = @markov.mk_kernel(1, 8, fn(_, col) {
    // 遮罩 0b101：bit0=A、bit2=C；C ≠ A
    let a = col & 1
    let c = (col >> 2) & 1
    if a != c {
      if (col | 0b101) == 0b101 {
        0.5
      } else {
        0.0
      }
    } else {
      0.0
    }
  })
  let cert = @markov.certify_inconsistent(
    mu_ba, 0b011, mu_bc, 0b110, mu_ac, 0b101,
  )
  (jt, cert)
}
