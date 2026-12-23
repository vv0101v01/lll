///|
/// ---------------- 範疇4：預層與限制映射、截面共享件 ----------------
/// 預層 F : Pᵒᵖ → Set 的可執行模型（兩層）：
///   (1) 限制系統：每個 i ≤ j 配線性限制 M_{ij}（m×m），函子性
///       M_{ii} = I、M_{ik} = M_{ij}∘M_{jk}（i ≤ j ≤ k）。
///   (2) 函式層（點世界）：X = {0..n−1}、開集 = 遮罩 U ⊆ X；
///       F(U) = 支撐於 U 的向量（長 n、洞位 0），限制 = 外點清零。
/// 定理：
///   T4-res-1 限制函子性殘差 = 0（恆等 + 結合）。
///   T4-fn-1 函式層限制：trunc∘trunc = trunc（限制結合）、trunc = id（同開集）。

///|
pub struct RestrictionSystem {
  poset : Poset
  m : Int32 // 纖維維度
  res : Array[Array[Double]] // 稠密 n×n 槽：res[i*n+j] = m×m（row-major），i>j 者為空
}

///|
/// 構造限制系統：稠密 n×n 槽位表——i ≤ j 為 m×m 矩陣、i > j 必須為空 Array。
pub fn RestrictionSystem::RestrictionSystem(
  poset : Poset,
  m~ : Int32,
  res_full : Array[Array[Double]],
) -> RestrictionSystem {
  if m < 1 || res_full.length() != poset.n * poset.n {
    abort("RestrictionSystem: shape mismatch")
  }
  for i in 0..<poset.n {
    for j in 0..<poset.n {
      let slot = res_full[i * poset.n + j]
      if poset_le(poset, i, j) {
        if slot.length() != m * m {
          abort("RestrictionSystem: i≤j slot must be m×m")
        }
      } else if slot.length() != 0 {
        abort("RestrictionSystem: i>j slot must be empty")
      }
    }
  }
  RestrictionSystem::{ poset, m, res: res_full, }
}

///|
fn mat_mul(a : Array[Double], b : Array[Double], m : Int32) -> Array[Double] {
  Array::makei(m * m, fn(t) {
    let r = t / m
    let c = t % m
    let mut s = 0.0
    for k in 0..<m {
      s = s + a[r * m + k] * b[k * m + c]
    }
    s
  })
}

///|
/// 施加限制 M_{ij}·s（要求 i ≤ j；j 的截面降到 i）。
pub fn restrict_sec(
  f : RestrictionSystem,
  i : Int32,
  j : Int32,
  s : Array[Double],
) -> Array[Double] {
  if !poset_le(f.poset, i, j) {
    abort("restrict_sec: need i ≤ j")
  }
  if s.length() != f.m {
    abort("restrict_sec: section dim mismatch")
  }
  let m = f.res[i * f.poset.n + j]
  Array::makei(f.m, fn(r) {
    let mut acc = 0.0
    for c in 0..<f.m {
      acc = acc + m[r * f.m + c] * s[c]
    }
    acc
  })
}

///|
/// T4-res-1 殘差：max(‖M_{ii} − I‖, ‖M_{ik} − M_{ij}M_{jk}‖)（i ≤ j ≤ k）。
pub fn functorial_residual(f : RestrictionSystem) -> Double {
  let n = f.poset.n
  let m = f.m
  let mut mx = 0.0
  for i in 0..<n {
    // M_{ii} = I
    let id = Array::makei(m * m, fn(t) {
      if t / m == t % m {
        1.0
      } else {
        0.0
      }
    })
    let d = @markov.max_diff(
      @markov.Kernel::flat(rows=m, cols=m, f.res[i * n + i]),
      @markov.Kernel::flat(rows=m, cols=m, id),
    )
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  for i in 0..<n {
    for j in 0..<n {
      if poset_le(f.poset, i, j) {
        for k in 0..<n {
          if poset_le(f.poset, j, k) {
            // M_{ik} vs M_{ij}∘M_{jk}
            let lhs = f.res[i * n + k]
            let rhs = mat_mul(f.res[i * n + j], f.res[j * n + k], m)
            let d = @markov.max_diff(
              @markov.Kernel::flat(rows=m, cols=m, lhs),
              @markov.Kernel::flat(rows=m, cols=m, rhs),
            )
            if d > mx || d.is_nan() {
              mx = d
            }
          }
        }
      }
    }
  }
  mx
}

// ————— 函式層（點世界：開集 = 位元遮罩，截面 = 支撐於開集的長 n 向量）—————

///|
/// 限制：把 U 上截面降到 V ⊆ U（V 外清零）。洞位/非 V 位一律 0。
pub fn fn_restrict(
  v : Array[Double],
  mask_u : Int32,
  mask_v : Int32,
) -> Array[Double] {
  if (mask_u | mask_v) != mask_u {
    abort("fn_restrict: need V ⊆ U")
  }
  if v.length() < 32 && mask_u >> v.length() != 0 {
    abort("fn_restrict: mask exceeds section length")
  }
  Array::makei(v.length(), fn(x) {
    if ((mask_v >> x) & 1) == 1 {
      v[x]
    } else {
      0.0
    }
  })
}

///|
/// 截面相等（全等；考慮洞位）。
pub fn fn_eq(a : Array[Double], b : Array[Double]) -> Bool {
  if a.length() != b.length() {
    return false
  }
  for i in 0..<a.length() {
    if !((a[i] - b[i]).abs() <= 1.0e-12) {
      return false
    }
  }
  true
}

///|
/// 合法截面判定：洞位（mask 外）必須為 0。
pub fn fn_valid(v : Array[Double], mask : Int32) -> Bool {
  for x in 0..<v.length() {
    if ((mask >> x) & 1) == 0 && !(v[x].abs() <= 1.0e-12) {
      return false
    }
  }
  true
}
