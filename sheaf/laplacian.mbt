///|
/// ---------------- 範疇4：層拉普拉斯算子 ----------------
/// 三角複形上鏈複形 C⁰ → C¹ → C²（此處 C² = R，δ¹ : C¹ → C²）：
///   L⁰ = (δ⁰)ᵀδ⁰、L¹ = δ⁰(δ⁰)ᵀ + (δ¹)ᵀδ¹（δ² = 0 由 T4-cell-1 保證）。
/// 定理：
///   T4-lap-1 正半定：⟨x, Lx⟩ = ‖δ⁰x‖²（deg 0）、= ‖δ⁰ᵀt‖² + ‖δ¹t‖²（deg 1）
///           （精確恆等，殘差 0）；Lx = 0 ⟺ x 為調和（δx = 0 ∧ δ*x = 0）。

///|
/// δ⁰ 之列向量 d_k = δ⁰ e_k（k = 0,1,2）——Laplacian 與 δ⁰ᵀ 共用。
fn delta0_cols(c : CellSheaf) -> Array[Array[Double]] {
  Array::makei(3, fn(k) {
    let e = Array::makei(3, fn(i) { if i == k { 1.0 } else { 0.0 } })
    cell_delta0(c, e)
  })
}

///|
/// δ⁰ᵀ t（列與 t 內積）。
fn delta0_transpose(c : CellSheaf, t : Array[Double]) -> Array[Double] {
  let d = delta0_cols(c)
  [dot3(d[0], t), dot3(d[1], t), dot3(d[2], t)]
}

///|
/// L⁰ = (δ⁰)ᵀ δ⁰（3×3 row-major）：L⁰[r][c] = Σ_e D[e][r]·D[e][c] = d[r]·d[c]。
pub fn sheaf_lap0(c : CellSheaf) -> Array[Double] {
  let d = delta0_cols(c)
  Array::makei(9, fn(t) {
    let r = t / 3
    let cc = t % 3
    let mut s = 0.0
    for k in 0..<3 {
      s = s + d[r][k] * d[cc][k]
    }
    s
  })
}

///|
/// L¹ = δ⁰(δ⁰)ᵀ + (δ¹)ᵀδ¹（3×3 row-major）：
/// 前項 Σ_k d_k d_kᵀ，後項外積 g gᵀ（g = γ 帶號：γ0, γ1, −γ2）。
pub fn sheaf_lap1(c : CellSheaf) -> Array[Double] {
  let d = delta0_cols(c)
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
  let dt = delta0_transpose(c, t)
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
  let dt = delta0_transpose(c, t)
  let mut ltn = 0.0
  let mut cpn = 0.0
  for i in 0..<3 {
    let a = lt[i].abs()
    let b = dt[i].abs()
    if a > ltn || a.is_nan() {
      ltn = a
    }
    if b > cpn || b.is_nan() {
      cpn = b
    }
  }
  let c1 = cell_delta1(c, t).abs()
  if c1 > cpn || c1.is_nan() {
    cpn = c1
  }
  if (ltn + cpn).is_nan() {
    return ltn + cpn
  }
  let lz = ltn <= 1.0e-9
  let cz = cpn <= 1.0e-9
  if lz == cz {
    0.0
  } else {
    1.0
  }
}

///|
/// ===== 三空間特化（普適定理置換：T4-lap-1 → 正交／對偶／商） =====
///   [正交空間] T4-lap-2 `lap_orth_check`：L⁰ 對稱正半定（精確恆等）、
///     im L⁰ ⊥ ker L⁰（非平凡核夾具：α=[1,1,1]、β=[−1,1,1] →
///     ker = span(1,1,−1)）、rank–nullity（2 + 1 = 3）。
///   [對偶空間] T4-lap-3 `lap_dual_check`：三配對恆等——
///     ⟨δ⁰x, t⟩ = ⟨x, δ⁰ᵀt⟩、⟨x, L⁰y⟩ = ⟨δ⁰x, δ⁰y⟩、
///     ⟨t, L¹s⟩ = ⟨δ⁰ᵀt, δ⁰ᵀs⟩ + ⟨δ¹t, δ¹s⟩（皆 < 1e-12）。
///   [商空間]   T4-lap-4 `lap_quot_check`：ker L⁰ = ker δ⁰ 零集一致；
///     商映射良定（同陪集同 δ⁰ 像、異陪集異像 > 1e-6）；
///     ker L¹ = ker[δ⁰ᵀ; δ¹] 零集一致（堆疊維度：三角形上
///     兼容 γ ≠ 0 ⟹ 調和空間 {0}，rank–nullity 3 + 0 = 3）。

///|
/// 私有夾具：ker L⁰ 非平凡之相容胞腔（δ⁰ 核 = span(1,1,−1)）。
fn lap_signed_cell() -> CellSheaf {
  let alpha = [1.0, 1.0, 1.0]
  let beta = [-1.0, 1.0, 1.0]
  CellSheaf(alpha~, beta~, gamma=compatible_gamma(alpha, beta))
}

///|
/// 私有：列秩（高斯消元，m×n row-major 長度 m·n）。
fn row_rank(mat : Array[Double], m : Int32, n : Int32) -> Int32 {
  let a = Array::makei(m * n, fn(t) { mat[t] })
  let mut rank = 0
  let mut scale = 0.0
  for x in a {
    if x.abs() > scale {
      scale = x.abs()
    }
  }
  let tol = 1.0e-12 * scale
  let mut col = 0
  let mut r = 0
  while r < m && col < n {
    let mut piv = r
    for rr in r..<m {
      if a[rr * n + col].abs() > a[piv * n + col].abs() {
        piv = rr
      }
    }
    if a[piv * n + col].abs() <= tol {
      col = col + 1
      continue
    }
    // 交換列
    if piv != r {
      for c in 0..<n {
        let tmp = a[r * n + c]
        a[r * n + c] = a[piv * n + c]
        a[piv * n + c] = tmp
      }
    }
    let d = a[r * n + col]
    for c in 0..<n {
      a[r * n + c] = a[r * n + c] / d
    }
    for rr in 0..<m {
      if rr != r {
        let f = a[rr * n + col]
        for c in 0..<n {
          a[rr * n + c] = a[rr * n + c] - f * a[r * n + c]
        }
      }
    }
    rank = rank + 1
    r = r + 1
    col = col + 1
  }
  rank
}

///|
/// T4-lap-2 正交特化：PSD + im ⊥ ker + rank-nullity。
pub fn lap_orth_check() -> Bool {
  let c = lap_signed_cell()
  let mut ok = true
  // PSD 精確恆等（有號向量）
  for x in [[1.0, -1.0, 2.0], [0.5, -2.0, 1.5], [-1.0, 0.5, 3.0]] {
    if lap_psd_residual0(c, x) > 1.0e-12 {
      ok = false
    }
    let l0 = sheaf_lap0(c)
    let lx = mv3(l0, x)
    if dot3(x, lx) < -1.0e-12 {
      ok = false
    }
  }
  // 核向量 u = (1,1,−1)：δ⁰u = 0、L⁰u = 0
  let u = [1.0, 1.0, -1.0]
  for v in cell_delta0(c, u) {
    if v.abs() > 1.0e-12 {
      ok = false
    }
  }
  let l0 = sheaf_lap0(c)
  for v in mv3(l0, u) {
    if v.abs() > 1.0e-12 {
      ok = false
    }
  }
  // 對稱
  for i in 0..<3 {
    for j in 0..<3 {
      if (l0[i * 3 + j] - l0[j * 3 + i]).abs() > 1.0e-12 {
        ok = false
      }
    }
  }
  // im ⊥ ker：u 與 L⁰ 各行（im 生成元）正交
  for j in 0..<3 {
    let mut ip = 0.0
    for i in 0..<3 {
      ip = ip + u[i] * l0[i * 3 + j]
    }
    if ip.abs() > 1.0e-12 {
      ok = false
    }
  }
  // rank–nullity：rank(L⁰) = 2、nullity = 1、和 = 3
  let rk = row_rank(l0, 3, 3)
  if rk != 2 || 3 - rk != 1 {
    ok = false
  }
  ok
}

///|
/// T4-lap-3 對偶特化：三配對恆等。
pub fn lap_dual_check() -> Bool {
  let c = lap_signed_cell()
  let mut ok = true
  for x in [[1.0, -1.0, 2.0], [-0.5, 3.0, 1.0]] {
    for t in [[2.0, -1.0, 0.5], [1.0, 1.0, -2.0]] {
      // ⟨δ⁰x, t⟩ = ⟨x, δ⁰ᵀt⟩
      let d0x = cell_delta0(c, x)
      let lhs = dot3(d0x, t)
      let dt = delta0_transpose(c, t)
      let rhs = dot3(x, dt)
      if (lhs - rhs).abs() > 1.0e-12 {
        ok = false
      }
    }
  }
  for x in [[1.0, -1.0, 2.0]] {
    for y in [[0.5, -2.0, 1.5]] {
      // ⟨x, L⁰y⟩ = ⟨δ⁰x, δ⁰y⟩
      let l0 = sheaf_lap0(c)
      let lhs = dot3(x, mv3(l0, y))
      let rhs = dot3(cell_delta0(c, x), cell_delta0(c, y))
      if (lhs - rhs).abs() > 1.0e-12 {
        ok = false
      }
    }
  }
  for t in [[1.0, 2.0, -0.5], [-1.0, 0.5, 2.0]] {
    for s in [[2.0, -1.0, 1.0], [0.5, 1.5, -2.0]] {
      // ⟨t, L¹s⟩ = ⟨δ⁰ᵀt, δ⁰ᵀs⟩ + ⟨δ¹t, δ¹s⟩
      let l1 = sheaf_lap1(c)
      let lhs = dot3(t, mv3(l1, s))
      let dt = delta0_transpose(c, t)
      let ds = delta0_transpose(c, s)
      let rhs = dot3(dt, ds) + cell_delta1(c, t) * cell_delta1(c, s)
      if (lhs - rhs).abs() > 1.0e-12 {
        ok = false
      }
    }
  }
  ok
}

///|
/// T4-lap-4 商特化：零集一致 + 商良定 + 調和空間維度。
pub fn lap_quot_check() -> Bool {
  let c = lap_signed_cell()
  let l0 = sheaf_lap0(c)
  let mut ok = true
  // (i) ker L⁰ = ker δ⁰：取樣零集一致
  let samples = [
    [1.0, 1.0, -1.0],
    [2.0, 2.0, -2.0],
    [1.0, 0.0, 0.0],
    [0.3, -1.2, 0.7],
    [0.0, 0.0, 0.0],
  ]
  for x in samples {
    let nl = norm2sq(mv3(l0, x))
    let nd = norm2sq(cell_delta0(c, x))
    let zl = nl <= 1.0e-18
    let zd = nd <= 1.0e-18
    if zl != zd {
      ok = false
    }
  }
  // (ii) 商良定：x 與 x+u（u ∈ ker）同陪集 → 同 δ⁰ 像
  let u = [1.0, 1.0, -1.0]
  let x = [0.4, -1.1, 2.2]
  let xu = [x[0] + u[0], x[1] + u[1], x[2] + u[2]]
  if max_diff_arrays(cell_delta0(c, x), cell_delta0(c, xu)) > 1.0e-12 {
    ok = false
  }
  // 異陪集 → 異像（商單射於 C⁰/ker）
  let v = [1.0, 0.0, 0.0] // ∉ ker
  let xv = [x[0] + v[0], x[1] + v[1], x[2] + v[2]]
  if max_diff_arrays(cell_delta0(c, x), cell_delta0(c, xv)) <= 1.0e-6 {
    ok = false
  }
  // (iii) ker L¹ = ker[δ⁰ᵀ; δ¹] 零集一致（harmonic_residual1 編碼）
  for
    t in [[1.0, 1.0, -1.0], [1.0, 2.0, -0.5], [0.0, 0.0, 0.0], [-2.0, 1.0, 3.0]] {
    if harmonic_residual1(c, t) > 1.0e-9 {
      ok = false
    }
    // 組件面：L¹t = 0 ⟺ δ⁰ᵀt = 0 ∧ δ¹t = 0（逐分量）
    let l1 = sheaf_lap1(c)
    let lt = mv3(l1, t)
    let dt = delta0_transpose(c, t)
    let mut nlt = 0.0
    for a in lt {
      if a.abs() > nlt {
        nlt = a.abs()
      }
    }
    let mut ndt = 0.0
    for a in dt {
      if a.abs() > ndt {
        ndt = a.abs()
      }
    }
    let c1 = cell_delta1(c, t).abs()
    let z1 = nlt <= 1.0e-9
    let z2 = ndt <= 1.0e-9 && c1 <= 1.0e-9
    if z1 != z2 {
      ok = false
    }
  }
  // 堆疊 [δ⁰ᵀ; δ¹] 之 rank–nullity：rank 3、nullity 0（三角形 + 兼容 γ ≠ 0）
  let tvec = [1.0, 0.0, 0.0]
  let dt0 = delta0_transpose(c, tvec)
  let dt1 = delta0_transpose(c, [0.0, 1.0, 0.0])
  let dt2 = delta0_transpose(c, [0.0, 0.0, 1.0])
  let g1 = cell_delta1(c, [1.0, 0.0, 0.0])
  let g2 = cell_delta1(c, [0.0, 1.0, 0.0])
  let g3 = cell_delta1(c, [0.0, 0.0, 1.0])
  // 4×3 堆疊（row-major）
  let stacked = [
    dt0[0],
    dt0[1],
    dt0[2],
    dt1[0],
    dt1[1],
    dt1[2],
    dt2[0],
    dt2[1],
    dt2[2],
    g1,
    g2,
    g3,
  ]
  let rk = row_rank(stacked, 4, 3)
  if rk != 3 || 3 - rk != 0 {
    ok = false
  }
  ok
}

///|
/// 私有：兩等長向量之 max 差。
fn max_diff_arrays(a : Array[Double], b : Array[Double]) -> Double {
  let mut mx = 0.0
  for i in 0..<a.length() {
    let d = (a[i] - b[i]).abs()
    if d > mx {
      mx = d
    }
  }
  mx
}
