///|
/// ---------------- 範疇5：互模擬與半共軛 ----------------
/// 有限決定系統 (f : X→X、obs : X→Y)；跨系統關係 R ⊆ X×X' 為互模擬：
///   (i,j) ∈ R ⟹ obs(i) = obs'(j) ∧ (f(i), f'(j)) ∈ R。
/// 最大互模擬 = 全關係之 greatest fixpoint（迭代剔除）。
/// 定理：
///   T5-bisim-1 同系統最大互模擬為等價關係（自反、對稱、傳遞；違例 0）。
///   T5-bisim-2 商映射 h 為半共軛：h∘f = g∘h（g 良定；違例 0）。

///|
/// 最大互模擬（n×m Bool）：全關係起、迭代剔除不滿足步條件者。
pub fn greatest_bisim(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
  fp : Array[Int32],
  obsp : Array[Int32],
  m : Int32,
) -> Array[Bool] {
  if f.length() != n ||
    obs.length() != n ||
    fp.length() != m ||
    obsp.length() != m {
    abort("greatest_bisim: shape mismatch")
  }
  let r = Array::makei(n * m, fn(_t) { true })
  let mut changed = true
  while changed {
    changed = false
    for i in 0..<n {
      for j in 0..<m {
        if r[i * m + j] {
          let ok = obs[i] == obsp[j] && r[f[i] * m + fp[j]]
          if !ok {
            r[i * m + j] = false
            changed = true
          }
        }
      }
    }
  }
  r
}

///|
/// 同系統自反閉包用：R0 = greatest_bisim(system, system)。
pub fn bisim_self(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Array[Bool] {
  greatest_bisim(f, obs, n, f, obs, n)
}

///|
/// T5-bisim-1 等價性違例計數（0 = 自反∧對稱∧傳遞）。
pub fn bisim_equivalence_residual(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Double {
  let r = bisim_self(f, obs, n)
  let mut bad = 0.0
  // 自反
  for i in 0..<n {
    if !r[i * n + i] {
      bad = bad + 1.0
    }
  }
  // 對稱
  for i in 0..<n {
    for j in 0..<n {
      if r[i * n + j] && !r[j * n + i] {
        bad = bad + 1.0
      }
    }
  }
  // 傳遞
  for i in 0..<n {
    for j in 0..<n {
      if r[i * n + j] {
        for k in 0..<n {
          if r[j * n + k] && !r[i * n + k] {
            bad = bad + 1.0
          }
        }
      }
    }
  }
  bad
}

///|
/// 商代表：class[i] = 類中最小下標（等價關係下良定）。
pub fn bisim_classes(r : Array[Bool], n : Int32) -> Array[Int32] {
  Array::makei(n, fn(i) {
    let mut rep = i
    for j in 0..<n {
      if r[i * n + j] && j < rep {
        rep = j
      }
    }
    rep
  })
}

///|
/// T5-bisim-2 半共軛違例計數：
///   (1) g 良定：i ~ j ⟹ f(i) ~ f(j)（步條件保持同類）；
///   (2) h∘f = g∘h（由 (1) 構造，逐點核驗）。
pub fn quotient_semiconjugacy_residual(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Double {
  let r = bisim_self(f, obs, n)
  let cls = bisim_classes(r, n)
  let mut bad = 0.0
  // (1) 良定性
  for i in 0..<n {
    for j in 0..<n {
      if r[i * n + j] && !r[f[i] * n + f[j]] {
        bad = bad + 1.0
      }
    }
  }
  // (2) h∘f = g∘h：g(c) := class(f(x))（x ∈ c）——以代表元定義後逐點核驗
  // g(class[i]) 應 = class[f[i]]；以 i 為代表時定義，再對全點核驗一致性
  let gg = Array::makei(n, fn(_c) { -1 })
  for i in 0..<n {
    gg[cls[i]] = cls[f[i]]
  }
  for i in 0..<n {
    // h(f(i)) = cls[f[i]]；g(h(i)) = gg[cls[i]]
    if cls[f[i]] != gg[cls[i]] {
      bad = bad + 1.0
    }
  }
  bad
}
