///|
/// ---------------- 範疇4：有限序與單調映射（景的底層） ----------------
/// 有限偏序集 P = (n, ≤)：le 矩陣（row-major n×n）。
/// 定理：
///   T4-poset-1 子集格（X 的冪集按 ⊆）為合法偏序（自反、傳遞、反對稱）；
///           單調映射保序（f(i)≤f(j) ⟸ i≤j）可執行判定。

///|
pub(all) struct Poset {
  n : Int32
  le : Array[Bool] // le[i*n+j] = (i ≤ j)
}

///|
/// 構造並校驗偏序（自反、傳遞、反對稱）。
pub fn mk_poset(n : Int32, le : Array[Bool]) -> Poset {
  if n < 1 || le.length() != n * n {
    abort("mk_poset: shape mismatch")
  }
  for i in 0..<n {
    if !le[i * n + i] {
      abort("mk_poset: not reflexive")
    }
  }
  for i in 0..<n {
    for j in 0..<n {
      if le[i * n + j] && le[j * n + i] && i != j {
        abort("mk_poset: not antisymmetric")
      }
      if le[i * n + j] {
        for k in 0..<n {
          if le[j * n + k] && !le[i * n + k] {
            abort("mk_poset: not transitive")
          }
        }
      }
    }
  }
  Poset::{ n, le, }
}

///|
pub fn poset_le(p : Poset, i : Int32, j : Int32) -> Bool {
  if i < 0 || j < 0 || i >= p.n || j >= p.n {
    abort("poset_le: out of range")
  }
  p.le[i * p.n + j]
}

///|
/// 子集格：物件 = {0,1}^n 的位元遮罩（0..2^n−1），序 = ⊆。
pub fn subset_poset(n : Int32) -> Poset {
  if n < 1 || n > 10 {
    abort("subset_poset: n must be in 1..10")
  }
  let m = 1 << n
  mk_poset(
    m,
    Array::makei(m * m, fn(t) {
      let i = t / m
      let j = t % m
      (i & j) == i // i ⊆ j
    }),
  )
}

///|
/// 單調判定：f : P → Q（f 為 0-based 物件映射）。
pub fn is_monotone(p : Poset, q : Poset, f : Array[Int32]) -> Bool {
  if f.length() != p.n {
    return false
  }
  for i in 0..<p.n {
    let fi = f[i]
    if fi < 0 || fi >= q.n {
      return false
    }
    for j in 0..<p.n {
      if poset_le(p, i, j) && !poset_le(q, f[i], f[j]) {
        return false
      }
    }
  }
  true
}
