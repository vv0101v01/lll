///|
/// ---------------- 範疇3：福克—普朗克方程與亥姆霍茲分解 ----------------
/// Fokker–Planck（OU 過程 dx = −kx dt + √(2D) dW）：
///     ∂_t ρ = −∂_x(bρ) + D∂_x²ρ = −∂_x J，b = −kx、J = bρ − D∂_xρ；
///     平穩 ρ* ∝ exp(−kx²/2D)（解析）。
///     定理 T3-fp-1：離散化 ρ* 的流散度（FP 殘差）= O(h²) ≈ 0。
/// 亥姆霍茲（2D 網格，h=1）：v = ∇φ + w、∇·w = 0（Jacobi 解 ∇²φ = ∇·v，邊界 φ=0）。
///     定理 T3-fp-2：分解後 div(w) ≈ 0（同一 5 點模板下 Jacobi 固定點精確）、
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
    if ar > m {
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
    Array::makei(n, fn(j) {
      let dx = if i == 0 || i == n - 1 {
        0.0
      } else {
        (vx[i + 1][j] - vx[i - 1][j]) / 2.0
      }
      let dy = if j == 0 || j == n - 1 {
        0.0
      } else {
        (vy[i][j + 1] - vy[i][j - 1]) / 2.0
      }
      dx + dy
    })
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
/// ∇φ（中心差分，邊界 0）。
pub fn helmholtz_grad(
  phi : Array[Array[Double]],
) -> (Array[Array[Double]], Array[Array[Double]]) {
  let n = phi.length()
  let gx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      if i == 0 || i == n - 1 {
        0.0
      } else {
        (phi[i + 1][j] - phi[i - 1][j]) / 2.0
      }
    })
  })
  let gy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      if j == 0 || j == n - 1 {
        0.0
      } else {
        (phi[i][j + 1] - phi[i][j - 1]) / 2.0
      }
    })
  })
  (gx, gy)
}

///|
fn center_div(
  vx : Array[Array[Double]],
  vy : Array[Array[Double]],
  i : Int32,
  j : Int32,
) -> Double {
  let n = vx.length()
  let dx = if i == 0 || i == n - 1 {
    0.0
  } else {
    (vx[i + 1][j] - vx[i - 1][j]) / 2.0
  }
  let dy = if j == 0 || j == n - 1 {
    0.0
  } else {
    (vy[i][j + 1] - vy[i][j - 1]) / 2.0
  }
  dx + dy
}

///|
/// 分解殘差：div(w) = div_center(v) − ∇²₅點(φ)（與 Jacobi 同模板；固定點 ≈ 0）。
pub fn helmholtz_div_residual(
  vx : Array[Array[Double]],
  vy : Array[Array[Double]],
  iters : Int32,
) -> Double {
  let phi = helmholtz_phi(vx, vy, iters)
  let n = vx.length()
  let mut m = 0.0
  for i in 1..<(n - 1) {
    for j in 1..<(n - 1) {
      let lap = phi[i + 1][j] +
        phi[i - 1][j] +
        phi[i][j + 1] +
        phi[i][j - 1] -
        4.0 * phi[i][j]
      let r = (center_div(vx, vy, i, j) - lap).abs()
      if r > m {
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
  // 中心差分散度：∂gy/∂x − ∂gx/∂y（內點）；對 ∇φ 為望遠鏡恆等 → 浮點級 0
  for i in 1..<(n - 1) {
    for j in 1..<(n - 1) {
      let c = (gy[i + 1][j] - gy[i - 1][j] - (gx[i][j + 1] - gx[i][j - 1])) /
        2.0
      let ac = c.abs()
      if ac > m {
        m = ac
      }
    }
  }
  m
}
