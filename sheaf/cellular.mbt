///|
/// ---------------- 範疇4：胞腔層與上邊界算子 ----------------
/// 胞腔層（三角複形）：頂點 {0,1,2}、邊 e01,e12,e02、面 f。
/// 結構映射：頂點→邊 α_e, β_e（δ⁰ s(e) = α_e·s(u) + β_e·s(v)）、
///           邊→面 γ_e（δ¹ t(f) = Σ_e ±γ_e·t(e)，邊 e02 取負向）。
/// 層相容性（面映射與邊映射交換）⟹ 上邊界複形 δ¹∘δ⁰ = 0。
/// 定理：
///   T4-cell-1 相容映射下 δ¹δ⁰ = 0（殘差 0）；破壞一個 γ → 見證 ≠ 0。

///|
pub struct CellSheaf {
  alpha : Array[Double] // α_e：e01, e12, e02
  beta : Array[Double] // β_e：同上
  gamma : Array[Double] // γ_e：同上（面映射）
  res : Double
}

///|
pub fn CellSheaf::CellSheaf(
  alpha~ : Array[Double],
  beta~ : Array[Double],
  gamma~ : Array[Double],
) -> CellSheaf {
  if alpha.length() != 3 || beta.length() != 3 || gamma.length() != 3 {
    abort("CellSheaf: need 3 edges")
  }
  let c : CellSheaf = { alpha, beta, gamma, res: 0.0, }
  { ..c, res: coboundary_residual(c), }
}

///|
/// 求相容面映射 γ ∈ ker M（M 為 δ¹δ⁰ 之頂點係數 3×3 齊次系統）：
///   s0: γ0α0 − γ2α2 = 0；s1: γ0β0 + γ1α1 = 0；s2: γ1β1 − γ2β2 = 0。
/// 高斯消元（列主元）取一非零核向量；若只有零解（滿秩）回傳零向量
/// （δ¹ ≡ 0 亦為合法複形）。
pub fn compatible_gamma(
  alpha : Array[Double],
  beta : Array[Double],
) -> Array[Double] {
  // δ⁰ s(e01) = α0 s0 + β0 s1；δ⁰ s(e12) = α1 s1 + β1 s2；δ⁰ s(e02) = α2 s0 + β2 s2
  // δ¹ t = γ0 t01 + γ1 t12 − γ2 t02（面邊界 01 + 12 − 02）
  // δ¹δ⁰ s = s0(γ0 α0 − γ2 α2) + s1(γ0 β0 + γ1 α1) + s2(γ1 β1 − γ2 β2)
  // 恆 0 ⟺ 三係數 0：齊次 3×3 系統，取非零解（必有：秩 ≤ 3、零空間 ≥ 0…）
  // 以一行一列消元求解；若只有零解（退化），回傳零向量（δ¹ = 0 亦複形）。
  let m = Array::makei(3, fn(r) {
    // 方程 r 對應頂點 r 的係數
    match r {
      0 => [alpha[0], 0.0, -alpha[2]] // γ0 α0 − γ2 α2 = 0
      1 => [beta[0], alpha[1], 0.0] // γ0 β0 + γ1 α1 = 0
      2 => [0.0, beta[1], -beta[2]] // γ1 β1 − γ2 β2 = 0
      _ => [0.0, 0.0, 0.0]
    }
  })
  // 化為簡約列梯形（主元列號與欄號分開記錄；容差隨係數尺度）
  let mut scale = 0.0
  for row in m {
    for x in row {
      if x.abs() > scale {
        scale = x.abs()
      }
    }
  }
  let tol = 1.0e-12 * scale
  let piv_col = Array::make(3, -1) // piv_col[r] = 第 r 主元列之欄
  let mut rank = 0
  for col in 0..<3 {
    if rank >= 3 {
      break
    }
    let mut piv = rank
    for r in rank..<3 {
      if m[r][col].abs() > m[piv][col].abs() {
        piv = r
      }
    }
    if m[piv][col].abs() <= tol {
      continue // 自由欄
    }
    let tmp = m[rank]
    m[rank] = m[piv]
    m[piv] = tmp
    let d = m[rank][col]
    for c in 0..<3 {
      m[rank][c] = m[rank][c] / d
    }
    for r in 0..<3 {
      if r != rank {
        let f = m[r][col]
        for c in 0..<3 {
          m[r][c] = m[r][c] - f * m[rank][c]
        }
      }
    }
    piv_col[rank] = col
    rank = rank + 1
  }
  let g = Array::make(3, 0.0)
  if rank == 3 {
    // 滿秩：只有零解（δ¹ = 0 平凡複形）
    return g
  }
  // 取最後一個自由欄設 1，主元分量由 RREF 直接讀出
  let mut free = -1
  for col in 0..<3 {
    let mut is_piv = false
    for r in 0..<rank {
      if piv_col[r] == col {
        is_piv = true
      }
    }
    if !is_piv {
      free = col
    }
  }
  g[free] = 1.0
  for r in 0..<rank {
    g[piv_col[r]] = -m[r][free]
  }
  g
}

///|
/// δ⁰ : R³ → R³（邊空間）。
pub fn cell_delta0(c : CellSheaf, s : Array[Double]) -> Array[Double] {
  if s.length() != 3 {
    abort("cell_delta0: vertex dim = 3")
  }
  [
    c.alpha[0] * s[0] + c.beta[0] * s[1],
    c.alpha[1] * s[1] + c.beta[1] * s[2],
    c.alpha[2] * s[0] + c.beta[2] * s[2],
  ]
}

///|
/// δ¹ : R³ → R（面邊界 01 + 12 − 02）。
pub fn cell_delta1(c : CellSheaf, t : Array[Double]) -> Double {
  if t.length() != 3 {
    abort("cell_delta1: edge dim = 3")
  }
  c.gamma[0] * t[0] + c.gamma[1] * t[1] - c.gamma[2] * t[2]
}

///|
/// T4-cell-1 殘差：max_s |δ¹(δ⁰ s)| 之算子範數代替——以標準基計算 3 列。
pub fn coboundary_residual(c : CellSheaf) -> Double {
  let mut mx = 0.0
  for k in 0..<3 {
    let e = Array::makei(3, fn(i) { if i == k { 1.0 } else { 0.0 } })
    let d = cell_delta1(c, cell_delta0(c, e)).abs()
    mx = @markov.max_err(mx, d)
  }
  mx
}
