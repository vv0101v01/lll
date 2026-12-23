///|
/// 隨機餘代數（stochastic coalgebra）與多項式動力系統。
/// 餘代數 c : X → X×Y（列編碼 col = x'·|Y| + y），迭代為馬可夫鏈。
/// 定理：
///   T-co-1 【行為 = 路徑和】behavior(c,n) ≡ 逐步路徑枚舉
///          P(y₁..yₙ|x₀) = Σ_{x₁..xₙ} Π_t c(x_{t-1})(x_t, y_t)。
///   T-co-2 【平穩分布】遍歷有限鏈冪迭代收斂至 πP = π（殘差 ≤ tol）。
///   T-co-3 【多項式系統】x ↦ round(Σ aₖxᵏ) 加噪聲核 = 餘代數；
///          全混雜鏈之平穩分布為均勻、熵率 = ln m。

///|
/// 轉移邊緣 step(c) : X → X（對輸出求和）。
pub fn step(c : Kernel, y_size : Int32) -> Kernel {
  if y_size < 1 || c.cols != c.rows * y_size {
    abort("step: c : X→X×Y required")
  }
  let xs = c.rows
  Kernel(rows=xs, cols=xs, fn(x, xp) {
    let mut s = 0.0
    for y in 0..<y_size {
      s = s + at(c, x, xp * y_size + y)
    }
    s
  })
}

///|
/// n 步行為（輸出流分佈）behavior : X → Yⁿ；
/// 歷史 hist 以 y₁ 為最高位之 base-|Y| 編碼。
pub fn behavior(c : Kernel, y_size : Int32, n : Int32) -> Kernel {
  if n < 1 || y_size < 1 || c.cols != c.rows * y_size {
    abort("behavior: c : X→X×Y and n >= 1 required")
  }
  let xs = c.rows
  let mut cur = c // 維持 X → X×Y^t（保留末狀態相關性）
  let mut h = y_size
  let mut t = 1
  while t < n {
    let h2 = h * y_size
    let prev = cur
    let nxt = Kernel(rows=xs, cols=xs * h2, fn(x, col) {
      let xp = col / h2
      let hist2 = col % h2
      let hist = hist2 / y_size
      let y = hist2 % y_size
      let mut acc = 0.0
      for xpp in 0..<xs {
        acc = acc + at(prev, x, xpp * h + hist) * at(c, xpp, xp * y_size + y)
      }
      acc
    })
    cur = nxt
    h = h2
    t = t + 1
  }
  // 邊緣化末狀態：X → Y^n
  let joint = cur
  Kernel(rows=xs, cols=h, fn(x, hist) {
    let mut acc = 0.0
    for xp in 0..<xs {
      acc = acc + at(joint, x, xp * h + hist)
    }
    acc
  })
}

///|
/// 路徑枚舉版行為（暴力驗證用）：直接展開狀態路徑求和。
pub fn behavior_paths(c : Kernel, y_size : Int32, n : Int32) -> Kernel {
  if n < 1 || y_size < 1 || c.cols != c.rows * y_size {
    abort("behavior_paths: shape")
  }
  let xs = c.rows
  let mut h = 1
  for _ in 0..<n {
    h = h * y_size
  }
  Kernel(rows=xs, cols=h, fn(x0, hist) {
    let ys = Array::make(n, 0)
    let mut tmp = hist
    let mut i = n - 1
    while i >= 0 {
      ys[i] = tmp % y_size
      tmp = tmp / y_size
      i = i - 1
    }
    path_sum(c, y_size, x0, ys, 0)
  })
}

///|
/// 從 prev 出發、消耗 ys[t..] 的路徑概率和（遞迴枚舉中間狀態）。
fn path_sum(
  c : Kernel,
  y_size : Int32,
  prev : Int32,
  ys : Array[Int32],
  t : Int32,
) -> Double {
  if t == ys.length() {
    return 1.0
  }
  let mut acc = 0.0
  for nxt in 0..<c.rows {
    acc = acc +
      at(c, prev, nxt * y_size + ys[t]) * path_sum(c, y_size, nxt, ys, t + 1)
  }
  acc
}

///|
/// 冪迭代求平穩分布：π ← πP，迭代 iters 次（調用者以 ‖πP−π‖ 驗收）。
pub fn stationary(p : Kernel, iters : Int32) -> Dist {
  if p.rows != p.cols {
    abort("stationary: square transition required")
  }
  let mut pi = uniform(p.rows)
  let mut k = 0
  while k < iters {
    pi = pushforward(pi, p)
    k = k + 1
  }
  pi
}

///|
/// 熵率 H(P, π) = −Σ_x π(x) Σ_{x'} P(x,x')·ln P(x,x')。
pub fn entropy_rate(p : Kernel, pi : Dist) -> Double {
  if p.rows != p.cols || pi.rows != 1 || pi.cols != p.rows {
    abort("entropy_rate: shape")
  }
  let mut acc = 0.0
  for x in 0..<p.rows {
    let px = at(pi, 0, x)
    for xp in 0..<p.cols {
      let q = at(p, x, xp)
      if q > 0.0 || q.is_nan() {
        acc = acc - px * q * @math.ln(q)
      }
    }
  }
  acc
}

///|
/// 多項式動力系統（有限量化）：F(x) = round(Σₖ coef[k]·xᵏ) mod m（確定），
/// P = noise ∘ F（加性噪聲由列隨機核 noise : m→m 建模）。
pub fn poly_system(coefs : Array[Double], m : Int32, noise : Kernel) -> Kernel {
  if m < 2 || noise.rows != m || noise.cols != m {
    abort("poly_system: noise must be m→m")
  }
  let base = Kernel(rows=m, cols=m, fn(x, xp) {
    let mut v = 0.0
    let mut pw = 1.0
    let mut k = 0
    while k < coefs.length() {
      v = v + coefs[k] * pw
      pw = pw * x.to_double()
      k = k + 1
    }
    let q = @double.floor(v + 0.5)
    let qi = (q.to_int() % m + m) % m
    if xp == qi {
      1.0
    } else {
      0.0
    }
  })
  compose(noise, base)
}
