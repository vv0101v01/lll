///|
/// ---------------- 範疇4：層拉普拉斯算子 ----------------
/// 三角複形上鏈複形 C⁰ → C¹ → C²（此處 C² = R，δ¹ : C¹ → C²）：
///   L⁰ = (δ⁰)ᵀδ⁰、L¹ = δ⁰(δ⁰)ᵀ + (δ¹)ᵀδ¹（δ² = 0 由 T4-cell-1 保證）。
/// 定理：
///   T4-lap-1 正半定：⟨x, Lx⟩ = ‖δ⁰x‖²（deg 0）、= ‖δ⁰ᵀt‖² + ‖δ¹t‖²（deg 1）
///           （精確恆等，殘差 0）；Lx = 0 ⟺ x 為調和（δx = 0 ∧ δ*x = 0）。

///|
/// L⁰ = (δ⁰)ᵀ δ⁰（3×3 row-major）。
pub fn sheaf_lap0(c : CellSheaf) -> Array[Double] {
  let d = Array::makei(3, fn(k) {
    let e = Array::makei(3, fn(i) { if i == k { 1.0 } else { 0.0 } })
    cell_delta0(c, e)
  })
  // d 列 k = δ⁰ e_k：L⁰ = Σ_k col colᵀ
  Array::makei(9, fn(t) {
    let r = t / 3
    let cc = t % 3
    // (δ⁰)ᵀδ⁰：Σ_e D[e][r]·D[e][c]；d[v] = δ⁰ e_v（列向量）→ d[r]·d[c]
    let mut s = 0.0
    for k in 0..<3 {
      s = s + d[r][k] * d[cc][k]
    }
    s
  })
}

///|
/// L¹ = δ⁰(δ⁰)ᵀ + (δ¹)ᵀδ¹（3×3 row-major）。
pub fn sheaf_lap1(c : CellSheaf) -> Array[Double] {
  let d = Array::makei(3, fn(k) {
    let e = Array::makei(3, fn(i) { if i == k { 1.0 } else { 0.0 } })
    cell_delta0(c, e)
  })
  // δ⁰(δ⁰)ᵀ：Σ_k d_k d_kᵀ（3×3）
  // (δ¹)ᵀδ¹：外積 g gᵀ（g = γ 帶號：γ0, γ1, −γ2）
  let g = [c.gamma[0], c.gamma[1], -c.gamma[2]]
  Array::makei(9, fn(t) {
    let r = t / 3
    let cc = t % 3
    let mut s = 0.0
    for k in 0..<3 {
      s = s + d[k][r] * d[k][cc]
    }
    s + g[r] * g[cc]
  })
}

///|
fn dot3(a : Array[Double], b : Array[Double]) -> Double {
  a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

///|
fn norm2sq(a : Array[Double]) -> Double {
  dot3(a, a)
}

///|
fn mv3(m : Array[Double], v : Array[Double]) -> Array[Double] {
  [
    m[0] * v[0] + m[1] * v[1] + m[2] * v[2],
    m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
    m[6] * v[0] + m[7] * v[1] + m[8] * v[2],
  ]
}

///|
/// T4-lap-1 殘差：對 deg-0 向量 x：|⟨x,L⁰x⟩ − ‖δ⁰x‖²|。
pub fn lap_psd_residual0(c : CellSheaf, x : Array[Double]) -> Double {
  let l = sheaf_lap0(c)
  let lhs = dot3(x, mv3(l, x))
  let rhs = norm2sq(cell_delta0(c, x))
  (lhs - rhs).abs()
}

///|
/// T4-lap-1 殘差（deg-1）：|⟨t,L¹t⟩ − (‖δ⁰ᵀt‖² + ‖δ¹t‖²)|。
pub fn lap_psd_residual1(c : CellSheaf, t : Array[Double]) -> Double {
  let l = sheaf_lap1(c)
  let lhs = dot3(t, mv3(l, t))
  // δ⁰ᵀ t：d 列與 t 內積
  let d = Array::makei(3, fn(k) {
    let e = Array::makei(3, fn(i) { if i == k { 1.0 } else { 0.0 } })
    cell_delta0(c, e)
  })
  let dt = [dot3(d[0], t), dot3(d[1], t), dot3(d[2], t)]
  let rhs = norm2sq(dt) + cell_delta1(c, t) * cell_delta1(c, t)
  (lhs - rhs).abs()
}

///|
/// 調和刻畫：L¹t = 0 ⟺ δ⁰ᵀt = 0 且 δ¹t = 0（殘差 max）。
pub fn harmonic_residual1(c : CellSheaf, t : Array[Double]) -> Double {
  // L¹t = 0 ⟺ δ⁰ᵀt = 0 ∧ δ¹t = 0（L¹ = δ⁰δ⁰ᵀ + (δ¹)ᵀδ¹ ⪰ 0）
  // 可執行形式：兩側零集一致度（0 = 一致；1 = 實作漂移）
  let l = sheaf_lap1(c)
  let lt = mv3(l, t)
  let d = Array::makei(3, fn(k) {
    let e = Array::makei(3, fn(i) { if i == k { 1.0 } else { 0.0 } })
    cell_delta0(c, e)
  })
  let dt = [dot3(d[0], t), dot3(d[1], t), dot3(d[2], t)]
  let mut ltn = 0.0
  let mut cpn = 0.0
  for i in 0..<3 {
    let a = lt[i].abs()
    let b = dt[i].abs()
    if a > ltn {
      ltn = a
    }
    if b > cpn {
      cpn = b
    }
  }
  let c1 = cell_delta1(c, t).abs()
  if c1 > cpn {
    cpn = c1
  }
  let lz = ltn <= 1.0e-9
  let cz = cpn <= 1.0e-9
  if lz == cz {
    0.0
  } else {
    1.0
  }
}
