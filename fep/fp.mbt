///|
/// ---------------- 範疇3：福克—普朗克方程與亥姆霍茲分解 ----------------
/// Fokker–Planck（OU 過程 dx = −kx dt + √(2D) dW）：
///     ∂_t ρ = −∂_x(bρ) + D∂_x²ρ = −∂_x J，b = −kx、J = bρ − D∂_xρ；
///     平穩 ρ* ∝ exp(−kx²/2D)（解析）。
///     定理 T3-fp-1：離散化 ρ* 的流散度（FP 殘差）= O(h²) ≈ 0。
/// 亥姆霍茲（2D 網格，h=1）：v = ∇φ + w、∇·w = 0（Jacobi 解 ∇²φ = ∇·v，邊界 φ=0）。
///     離散算子取伴隨對：∇ = 前向差分、∇· = 後向差分，故 ∇·∇ 恰為 5 點
///     Laplacian（中心差分對則為跨步 2 之模板，與 Jacobi 不一致）。
///     定理 T3-fp-2：分解後內點 div(w) ≈ 0（Jacobi 固定點）、
///     ∇φ 離散無旋（浮點級 0）。

///|
/// OU 平穩密度網格（[-len, len]，n 點，h = 2len/(n−1)）：ρ* ∝ exp(−k x²/2D)，
/// 以 ∫ρ·h ≈ 1 歸一化。
pub fn ou_stationary_grid(
  k : Double,
  d : Double,
  n : Int32,
  len : Double,
) -> Array[Double] {
  if k <= 0.0 || d <= 0.0 || n < 3 || len <= 0.0 {
    abort("ou_stationary_grid: bad params")
  }
  let h = 2.0 * len / (n - 1).to_double()
  let raw = Array::makei(n, fn(i) {
    let x = -len + i.to_double() * h
    @math.exp(-k * x * x / (2.0 * d))
  })
  let mut z = 0.0
  for i in 0..<n {
    z = z + raw[i] * h
  }
  Array::makei(n, fn(i) { raw[i] / z })
}

///|
/// FP 平穩殘差：max_i |(J_{i+1/2} − J_{i−1/2})/h|，
/// J_{i+1/2} = b(x̄)·ρ̄ − D(ρ_{i+1}−ρ_i)/h（半點流量；網格中心對稱）。
pub fn fp_stationary_residual(
  rho : Array[Double],
  k : Double,
  d : Double,
  h : Double,
) -> Double {
  let n = rho.length()
  if n < 3 || h <= 0.0 {
    abort("fp_stationary_residual: need ≥3 points and h>0")
  }
  let half = fn(i : Int32) -> Double {
    // J_{i+1/2}：x_i = (i − (n−1)/2)·h（與 ou_stationary_grid 同中心）
    let xi = (i.to_double() - (n - 1).to_double() / 2.0) * h
    let xb = xi + h / 2.0
    let rho_bar = (rho[i] + rho[i + 1]) / 2.0
    -k * xb * rho_bar - d * (rho[i + 1] - rho[i]) / h
  }
  let mut m = 0.0
  for i in 1..<(n - 1) {
    let r = (half(i) - half(i - 1)) / h
    let ar = r.abs()
    if ar > m || ar.is_nan() {
      m = ar
    }
  }
  m
}

///|
/// Poisson 解 ∇²φ = ∇·v（Jacobi 迭代，邊界 φ = 0，h = 1）。
pub fn helmholtz_phi(
  vx : Array[Array[Double]],
  vy : Array[Array[Double]],
  iters : Int32,
) -> Array[Array[Double]] {
  let n = vx.length()
  if n < 3 || vy.length() != n || vx[0].length() != n {
    abort("helmholtz_phi: need ≥3 square grid")
  }
  let div = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { backward_div(vx, vy, i, j) })
  })
  let phi = Array::makei(n, fn(_i) { Array::makei(n, fn(_j) { 0.0 }) })
  for _ in 0..<iters {
    for i in 1..<(n - 1) {
      for j in 1..<(n - 1) {
        phi[i][j] = (
            phi[i + 1][j] +
            phi[i - 1][j] +
            phi[i][j + 1] +
            phi[i][j - 1] -
            div[i][j]
          ) /
          4.0
      }
    }
  }
  phi
}

///|
/// ∇φ（前向差分；末列/末行為 0）。
pub fn helmholtz_grad(
  phi : Array[Array[Double]],
) -> (Array[Array[Double]], Array[Array[Double]]) {
  let n = phi.length()
  let gx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      if i == n - 1 {
        0.0
      } else {
        phi[i + 1][j] - phi[i][j]
      }
    })
  })
  let gy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      if j == n - 1 {
        0.0
      } else {
        phi[i][j + 1] - phi[i][j]
      }
    })
  })
  (gx, gy)
}

///|
/// 後向差分散度（僅內點有定義，邊界回傳 0）。
fn backward_div(
  vx : Array[Array[Double]],
  vy : Array[Array[Double]],
  i : Int32,
  j : Int32,
) -> Double {
  let n = vx.length()
  if i == 0 || i == n - 1 || j == 0 || j == n - 1 {
    0.0
  } else {
    vx[i][j] - vx[i - 1][j] + (vy[i][j] - vy[i][j - 1])
  }
}

///|
/// 分解殘差：內點 max |div(v − ∇φ)|（直接對分解出的 w 取散度）。
pub fn helmholtz_div_residual(
  vx : Array[Array[Double]],
  vy : Array[Array[Double]],
  iters : Int32,
) -> Double {
  let phi = helmholtz_phi(vx, vy, iters)
  let (gx, gy) = helmholtz_grad(phi)
  let n = vx.length()
  let wx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { vx[i][j] - gx[i][j] })
  })
  let wy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { vy[i][j] - gy[i][j] })
  })
  let mut m = 0.0
  for i in 1..<(n - 1) {
    for j in 1..<(n - 1) {
      let r = backward_div(wx, wy, i, j).abs()
      if r > m || r.is_nan() {
        m = r
      }
    }
  }
  m
}

///|
/// ∇φ 的離散無旋殘差（四角環流； telescoping → 浮點級 0）。
pub fn helmholtz_curl_residual(
  vx : Array[Array[Double]],
  vy : Array[Array[Double]],
  iters : Int32,
) -> Double {
  let phi = helmholtz_phi(vx, vy, iters)
  let (gx, gy) = helmholtz_grad(phi)
  let n = vx.length()
  let mut m = 0.0
  // 前向差分旋度：∂gy/∂x − ∂gx/∂y；前向差分可交換 → 浮點級 0
  for i in 0..<(n - 1) {
    for j in 0..<(n - 1) {
      let c = gy[i + 1][j] - gy[i][j] - (gx[i][j + 1] - gx[i][j])
      let ac = c.abs()
      if ac > m || ac.is_nan() {
        m = ac
      }
    }
  }
  m
}

///|
/// ===== 三空間特化（普適定理置換：T3-fp-1..2 → 正交／對偶／商） =====
///   [正交空間] T3-fp-3 `fp_orth_check`：Hodge 投影 = 最小二乘正交投影——
///     解 φ 滿足正規方程（Galerkin 正交 ⟨v−∇φ, ∇χ⟩ = 0 對全體內點測試場 χ）
///     且為極小性（擾動方向皆不降低 ‖v−∇φ‖）。
///   [對偶空間] T3-fp-4 `fp_dual_check`：前向 ∇ 與全格後向散度（零外延）
///     為伴隨對——⟨∇φ, w⟩ = −⟨φ, D̃w⟩（方向號為離散约定），精確成立。
///   [商空間]   T3-fp-5 `fp_quot_check`：Hodge 補 w = v − ∇φ 降階到商空間
///     ℝ^E/im∇——v ∼ v + ∇ψ（ψ 零邊界）給出同一 w（商良定，數值 ≤1e-9）。

///|
/// T3-fp-3 正交特化：正規方程（Galerkin 正交）＋投影極小性。
pub fn fp_orth_check() -> Bool {
  let n = 7
  let iters = 4000
  let vx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { ((i * 3 + j * 5) % 7).to_double() * 0.25 - 0.75 })
  })
  let vy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { ((i * 2 + j * 3) % 5).to_double() * 0.3 - 0.6 })
  })
  let phi = helmholtz_phi(vx, vy, iters)
  let (gx, gy) = helmholtz_grad(phi)
  let rx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { vx[i][j] - gx[i][j] })
  })
  let ry = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { vy[i][j] - gy[i][j] })
  })
  let mut ok = true
  // Galerkin 正交：對每個內點單位測試場 χ，⟨r, ∇χ⟩ ≈ 0
  for ci in 1..<(n - 1) {
    for cj in 1..<(n - 1) {
      let chi = Array::makei(n, fn(i) {
        Array::makei(n, fn(j) { if i == ci && j == cj { 1.0 } else { 0.0 } })
      })
      let (cx, cy) = helmholtz_grad(chi)
      let mut inner = 0.0
      for i in 0..<n {
        for j in 0..<n {
          inner = inner + rx[i][j] * cx[i][j] + ry[i][j] * cy[i][j]
        }
      }
      if inner.abs() > 1.0e-6 || inner.is_nan() {
        ok = false
      }
    }
  }
  // 極小性：φ ± t·d 皆不低於 φ（t = ±0.5，d 為零邊界確定性場）
  let dx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      if i == 0 || i == n - 1 || j == 0 || j == n - 1 {
        0.0
      } else {
        ((i * 5 + j * 7) % 6).to_double() * 0.2 - 0.5
      }
    })
  })
  let dy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      if i == 0 || i == n - 1 || j == 0 || j == n - 1 {
        0.0
      } else {
        ((i * 3 + j * 2) % 5).to_double() * 0.2 - 0.4
      }
    })
  })
  let mut nrm0 = 0.0
  for i in 0..<n {
    for j in 0..<n {
      nrm0 = nrm0 + rx[i][j] * rx[i][j] + ry[i][j] * ry[i][j]
    }
  }
  for t in [0.5, -0.5] {
    let mut nrm = 0.0
    for i in 0..<n {
      for j in 0..<n {
        let ax = rx[i][j] - t * dx[i][j]
        let ay = ry[i][j] - t * dy[i][j]
        nrm = nrm + ax * ax + ay * ay
      }
    }
    if nrm < nrm0 - 1.0e-9 {
      ok = false
    }
  }
  ok
}

///|
/// T3-fp-4 對偶特化：∇／後向散度伴隨配對（精確）。
pub fn fp_dual_check() -> Bool {
  let n = 7
  let iters = 4000
  let vx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { ((i * 4 + j) % 6).to_double() * 0.2 - 0.5 })
  })
  let vy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { ((i + j * 3) % 5).to_double() * 0.25 - 0.5 })
  })
  let phi = helmholtz_phi(vx, vy, iters)
  let (gx, gy) = helmholtz_grad(phi)
  // 任意 w（含邊界環非零）
  let wx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { ((i * 2 + j * 5) % 7).to_double() * 0.3 - 0.9 })
  })
  let wy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { ((i * 5 + j * 2) % 4).to_double() * 0.4 - 0.6 })
  })
  // lhs = ⟨∇φ, w⟩（前向差分流）
  let mut lhs = 0.0
  for i in 0..<(n - 1) {
    for j in 0..<n {
      lhs = lhs + gx[i][j] * wx[i][j]
    }
  }
  for i in 0..<n {
    for j in 0..<(n - 1) {
      lhs = lhs + gy[i][j] * wy[i][j]
    }
  }
  // rhs = −⟨φ, D̃w⟩（全格後向散度、零外延）
  let mut rhs = 0.0
  for i in 0..<n {
    for j in 0..<n {
      let dv = if i == 0 { wx[0][j] } else { wx[i][j] - wx[i - 1][j] }
      let du = if j == 0 { wy[i][0] } else { wy[i][j] - wy[i][j - 1] }
      rhs = rhs - phi[i][j] * (dv + du)
    }
  }
  (lhs - rhs).abs() <= 1.0e-12 && !lhs.is_nan() && !rhs.is_nan()
}

///|
/// T3-fp-5 商特化：Hodge 補降階 ℝ^E/im∇（商良定）。
pub fn fp_quot_check() -> Bool {
  let n = 7
  let iters = 4000
  let vx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { ((i * 3 + j * 5) % 7).to_double() * 0.25 - 0.75 })
  })
  let vy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { ((i * 2 + j * 3) % 5).to_double() * 0.3 - 0.6 })
  })
  // ψ：純量勢、零邊界（Dirichlet 可加性精確）
  let ps = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      if i == 0 || i == n - 1 || j == 0 || j == n - 1 {
        0.0
      } else {
        ((i * 3 + j * 5) % 5).to_double() * 0.2 - 0.4
      }
    })
  })
  let (pgx, pgy) = helmholtz_grad(ps)
  let vx2 = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { vx[i][j] + pgx[i][j] })
  })
  let vy2 = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { vy[i][j] + pgy[i][j] })
  })
  // 兩次分解之 w = v − ∇φ 應相同（差 = 迭代誤差級）
  let phi1 = helmholtz_phi(vx, vy, iters)
  let (g1x, g1y) = helmholtz_grad(phi1)
  let phi2 = helmholtz_phi(vx2, vy2, iters)
  let (g2x, g2y) = helmholtz_grad(phi2)
  let mut worst = 0.0
  for i in 0..<n {
    for j in 0..<n {
      let d1 = (vx[i][j] - g1x[i][j] - (vx2[i][j] - g2x[i][j])).abs()
      let d2 = (vy[i][j] - g1y[i][j] - (vy2[i][j] - g2y[i][j])).abs()
      if d1 > worst {
        worst = d1
      }
      if d2 > worst {
        worst = d2
      }
    }
  }
  worst <= 1.0e-9 &&
  helmholtz_div_residual(vx, vy, iters) <= 1.0e-6 &&
  helmholtz_div_residual(vx2, vy2, iters) <= 1.0e-6
}
