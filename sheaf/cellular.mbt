///|
/// ---------------- 範疇4：胞腔層與上邊界算子 ----------------
/// 胞腔層（三角複形）：頂點 {0,1,2}、邊 e01,e12,e02、面 f。
/// 結構映射：頂點→邊 α_e, β_e（δ⁰ s(e) = α_e·s(u) + β_e·s(v)）、
///           邊→面 γ_e（δ¹ t(f) = Σ_e ±γ_e·t(e)，邊 e02 取負向）。
/// 層相容性（面映射與邊映射交換）⟹ 上邊界複形 δ¹∘δ⁰ = 0。
/// 定理：
///   T4-cell-1 相容映射下 δ¹δ⁰ = 0（殘差 0）；破壞一個 γ → 見證 ≠ 0。

///|
pub(all) struct CellSheaf {
  alpha : Array[Double] // α_e：e01, e12, e02
  beta : Array[Double] // β_e：同上
  gamma : Array[Double] // γ_e：同上（面映射）
}

///|
pub fn mk_cell(
  alpha : Array[Double],
  beta : Array[Double],
  gamma : Array[Double],
) -> CellSheaf {
  if alpha.length() != 3 || beta.length() != 3 || gamma.length() != 3 {
    abort("mk_cell: need 3 edges")
  }
  CellSheaf::{ alpha, beta, gamma, }
}

///|
/// 由頂點→面映射 h = (h0,h1,h2) 與邊映射構造【相容】面映射：
/// 邊 e = (u,v) 之 γ_e := h_v（或 h_u，取一致方向：面映射沿邊映射分解）。
/// 相容條件：δ¹δ⁰ = 0 ⟺ 每頂點 v 之 Σ_{e ∋ v} (±γ_e)·(v 係數) = 0。
/// 此處以直接求解相容 γ：γ = (−h0+?…)——對三角複形取
/// α_e = 1, β_e = 1（δ⁰ s(e) = s(u)+s(v)）時相容 γ_e = h（常數）使
/// δ¹δ⁰ s = Σ ±γ(s(u)+s(v)) = h·(s0+s1 + s1+s2 − s0−s2) = 2h·s1?? —— 不恆 0。
/// 故相容性由【上邊界 δ¹ 之核】刻畫：給定 α、β，求 γ 使 γ·(邊和) = 0。
/// 實作：以線性代數解 γ ∈ ker(M)，M 由 δ⁰ 之頂點係數構成（3×3）。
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
  // 高斯消元求零空間（3×3 小系統）
  let a = Array::makei(3, fn(i) {
    Array::makei(4, fn(j) { if j < 3 { m[i][j] } else { 0.0 } })
  })
  // 列主元消元
  for col in 0..<3 {
    let mut piv = col
    for r in col..<3 {
      if a[r][col].abs() > a[piv][col].abs() {
        piv = r
      }
    }
    if a[piv][col].abs() < 1.0e-12 {
      continue // 自由變數
    }
    if piv != col {
      let tmp = a[col]
      a[col] = a[piv]
      a[piv] = tmp
    }
    for r in 0..<3 {
      if r != col {
        let f = a[r][col] / a[col][col]
        for c in col..<4 {
          a[r][c] = a[r][c] - f * a[col][c]
        }
      }
    }
  }
  // 取零空間向量：自由變數設 1（優先），回代
  let piv_rows = Array::make(3, -1)
  for col in 0..<3 {
    for r in 0..<3 {
      if a[r][col].abs() > 1.0e-12 {
        piv_rows[col] = r
        break
      }
    }
  }
  let mut g = Array::make(3, 0.0)
  // 找一個自由變數設 1
  let mut free = -1
  for col in 0..<3 {
    if piv_rows[col] < 0 {
      free = col
    }
  }
  if free >= 0 {
    g[free] = 1.0
    for col in 0..<3 {
      if piv_rows[col] >= 0 {
        let r = piv_rows[col]
        // a[r][free]·g[free] + a[r][col]·g[col] = 0（主元在 col）
        let mut s = 0.0
        for k in 0..<3 {
          if k != col {
            s = s + a[r][k] * g[k]
          }
        }
        g[col] = -s / a[r][col]
      }
    }
  } else {
    // 滿秩：只有零解（δ¹ = 0 平凡複形）
    g = Array::make(3, 0.0)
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
    if d > mx {
      mx = d
    }
  }
  mx
}
