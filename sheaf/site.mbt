///|
/// ---------------- 範疇4：景與格羅滕迪克拓撲 ----------------
/// 景 = (C, J)：小範疇（此處有限偏序）+ 覆蓋拓撲 J。
/// 偏序上的 J：對每個物件 j，J(j) = 篩（sieve，向下封閉且 ⊆ ↓j）之族，
/// 由覆蓋族 {u_k ≤ j} 生成（∪↓u_k ⊇ ↓j 為覆蓋）。
/// 格羅滕迪克拓撲公理（局部性）：
///   (J1) 極大篩 ↓j ∈ J(j)；
///   (J2) 穩定性：S ∈ J(j)、g ≤ j ⟹ 下拉 g*S ∈ J(g)；
///   (J3) 局部性：S ∈ J(j) 且 ∀u ∈ S: u*S ∈ J(u) ⟹ S ∈ J(j)。
/// 定理：
///   T4-site-1 子集格 + 聯集覆蓋拓撲滿足 (J1)(J2)(J3)（殘差 0）；
///           非覆蓋族生成的篩違反 J3 見證。

///|
pub(all) struct Site {
  poset : Poset
  // 覆蓋族：covers[j] = 物件 j 之覆蓋族列表；每族 = 若干 u（u ≤ j）
  covers : Array[Array[Array[Int32]]]
}

///|
pub fn mk_site(poset : Poset, covers : Array[Array[Array[Int32]]]) -> Site {
  if covers.length() != poset.n {
    abort("mk_site: covers indexed by objects")
  }
  for j in 0..<poset.n {
    for fam in covers[j] {
      for u in fam {
        if u < 0 || u >= poset.n || !poset_le(poset, u, j) {
          abort("mk_site: cover element must be ≤ covered object")
        }
      }
    }
  }
  Site::{ poset, covers, }
}

///|
/// 由覆蓋族生成的篩：↓(∪↓u)（向下封閉包）。
pub fn sieve_from_family(s : Site, fam : Array[Int32]) -> Array[Bool] {
  let n = s.poset.n
  let out = Array::make(n * n, false)
  for u in fam {
    for x in 0..<n {
      if poset_le(s.poset, x, u) {
        out[x * n + u] = true // 篩元素：箭頭 x → j（x ≤ u ≤ j）
      }
    }
  }
  // 向下封閉已由 ↑?——篩在偏序：x ∈ S 且 y ≤ x ⟹ y ∈ S：對列 j 封閉
  for j in 0..<n {
    for x in 0..<n {
      if out[x * n + j] {
        for y in 0..<n {
          if poset_le(s.poset, y, x) {
            out[y * n + j] = true
          }
        }
      }
    }
  }
  out
}

///|
/// 同一覆蓋族列表之聯集（判定用）。

///|
/// 極大篩（= ↓j 全箭頭）。
fn max_sieve(s : Site, j : Int32) -> Array[Bool] {
  let n = s.poset.n
  Array::makei(n * n, fn(t) {
    let x = t / n
    poset_le(s.poset, x, j)
  })
}

///|

///|
fn is_sieve(s : Site, j : Int32, sv : Array[Bool]) -> Bool {
  let n = s.poset.n
  if sv.length() != n * n {
    return false
  }
  for x in 0..<n {
    if sv[x * n + j] && !poset_le(s.poset, x, j) {
      return false // 元素須 ≤ j
    }
    if sv[x * n + j] {
      for y in 0..<n {
        if poset_le(s.poset, y, x) && !sv[y * n + j] {
          return false // 非向下封閉
        }
      }
    }
  }
  true
}

///|
/// 覆蓋判定（子集格：物件 = 位元遮罩）：OR(族) ⊇ j（位元聯集）。
pub fn family_covers(j : Int32, fam : Array[Int32]) -> Bool {
  let mut u = 0
  for x in fam {
    u = u | x
  }
  (u & j) == j
}

///|
/// J1：每物件之極大篩為合法篩（且由覆蓋族生成之篩皆向下封閉）。
pub fn j1_maximal(s : Site) -> Bool {
  for j in 0..<s.poset.n {
    if !is_sieve(s, j, max_sieve(s, j)) {
      return false
    }
    for fam in s.covers[j] {
      if !family_covers(j, fam) {
        return false // 生成元必為真覆蓋
      }
      if !is_sieve(s, j, sieve_from_family(s, fam)) {
        return false
      }
    }
  }
  true
}

///|
/// J2 穩定性：fam 覆蓋 j ⟹ {u ∧ g} 覆蓋每個 g ≤ j（位元：u & g 聯集 ⊇ g）。
pub fn j2_stability(s : Site) -> Bool {
  let n = s.poset.n
  for j in 0..<n {
    for fam in s.covers[j] {
      for g in 0..<n {
        if poset_le(s.poset, g, j) {
          let mut u = 0
          for x in fam {
            u = u | (x & g)
          }
          if (u & g) != g {
            return false
          }
        }
      }
    }
  }
  true
}

///|
/// J3 局部性：對每個向下封閉篩 S ⊆ ↓j（列舉）：
///   [存在族 fam ∈ covers[j] 覆蓋 j，使每個 u ∈ fam 之下拉篩
///    {x ∈ S : x ⊆ u} 覆蓋 u] ⟹ [S 覆蓋 j（OR S ⊇ j）]。
pub fn j3_locality(s : Site) -> Bool {
  let n = s.poset.n
  for j in 0..<n {
    // ↓j 元素清單
    let below = Array::make(0, 0)
    for x in 0..<n {
      if poset_le(s.poset, x, j) {
        below.push(x)
      }
    }
    let b = below.length()
    if b > 12 {
      abort("j3_locality: too many elements")
    }
    // 列舉 S ⊆ ↓j（位元掩碼 over below 索引）
    let total = 1 << b
    for code in 0..<total {
      let in_s = Array::makei(n, fn(_x) { false })
      let mut k = 0
      while k < b {
        if ((code >> k) & 1) == 1 {
          in_s[below[k]] = true
        }
        k = k + 1
      }
      // 向下封閉？
      let mut down = true
      for x in 0..<n {
        if in_s[x] {
          for y in 0..<n {
            if poset_le(s.poset, y, x) && !in_s[y] {
              down = false
            }
          }
        }
      }
      if !down {
        continue
      }
      // 假設：∃ fam 覆蓋 j，使 ∀u ∈ fam：{x ∈ S : x ⊆ u} 覆蓋 u
      let mut hyp = false
      for fam in s.covers[j] {
        if !family_covers(j, fam) {
          continue
        }
        let mut all = true
        for u in fam {
          let mut uu = 0
          for x in 0..<n {
            if in_s[x] && poset_le(s.poset, x, u) {
              uu = uu | x
            }
          }
          if (uu & u) != u {
            all = false
          }
        }
        if all {
          hyp = true
        }
      }
      if hyp {
        // 結論：S 覆蓋 j
        let mut u = 0
        for x in 0..<n {
          if in_s[x] {
            u = u | x
          }
        }
        if (u & j) != j {
          return false
        }
      }
    }
  }
  true
}

///|
/// T4-site-1：J1 ∧ J2 ∧ J3。
pub fn j_axioms(s : Site) -> Bool {
  j1_maximal(s) && j2_stability(s) && j3_locality(s)
}

///|
/// 聯集覆蓋拓撲實例：子集格（subset_poset），covers[U] = 所有二分
/// {A, B}（A ∪ B ⊇ U、A,B ⊆ U、A,B ≤ U 在格中）——取代表族：
/// 覆蓋 U 之所有「補對」(A, U∖A) 與單族 (U)。
pub fn subset_coverage(n : Int32) -> Site {
  let p = subset_poset(n)
  let m = p.n
  let covers = Array::makei(m, fn(u) {
    let fams = Array::make(0, Array::make(0, 0))
    // 單族 {U}
    let one = Array::make(0, 0)
    one.push(u)
    fams.push(one)
    // 補對 (A, U∖A)：A 遍歷 U 的真子遮罩
    let mut a = (u - 1) & u
    while a > 0 {
      let b = u ^ a
      if b > 0 {
        let fam = Array::make(0, 0)
        fam.push(a)
        fam.push(b)
        fams.push(fam)
      }
      a = (a - 1) & u
    }
    fams
  })
  mk_site(p, covers)
}
