///|
/// ---------------- 範疇5：跡么半範疇與延遲保護 ----------------
/// 有限維向量空間之張量積結構上之跡（partial trace）：
///   f : A⊗X → B⊗X（矩陣 (b·x)×(a·x)），Tr^X(f) : A → B：
///   (Tr f)[i][j] = Σ_k f[i·x+k][j·x+k]。
/// JSV 公理之可執行核驗：曳尾（yanking）、消去 II（vanishing）、
/// 自然性（dinaturality）。
/// 延遲保護：回饋環含單位延遲 y_t = a + b·y_{t-1}：
///   |b| < 1 ⟹ 迭代收斂至 a/(1−b)（不動點存在唯一）；
///   |b| ≥ 1 ⟹ 無有限不動點（線性/指數發散）—— 延遲即守衛。
/// 定理：
///   T5-trace-1 曳尾 Tr(τ_{X,X}) = id_X（殘差 0）。
///   T5-trace-2 消去 II：Tr^{X⊗Y} = Tr^X∘Tr^Y（殘差 0）。
///   T5-trace-3 自然性（dinaturality）兩側相等（殘差 0）。
///   T5-trace-4 延遲保護：|b|<1 收斂（殘差 < eps）；b=1 線性發散見證。

///|
/// 側跡：f : A⊗X → B⊗X → Tr^X(f) : A → B（b×a row-major）。
pub fn partial_trace(
  f : Array[Double],
  a : Int32,
  b : Int32,
  x : Int32,
) -> Array[Double] {
  if f.length() != b * x * a * x {
    abort("partial_trace: shape mismatch")
  }
  Array::makei(b * a, fn(t) {
    let i = t / a
    let j = t % a
    let mut s = 0.0
    let mut k = 0
    while k < x {
      s = s + f[(i * x + k) * (a * x) + (j * x + k)]
      k = k + 1
    }
    s
  })
}

///|
/// T5-trace-1 曳尾：Tr^X(τ_{X,X}) = id_X。
pub fn trace_yanking_residual(x : Int32) -> Double {
  let tau = op_swap(x, x)
  let t = partial_trace(@markov.contiguous_buf(tau.m), x, x, x)
  let mut mx = 0.0
  for i in 0..<(x * x) {
    let d = (t[i] - (if i / x == i % x { 1.0 } else { 0.0 })).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T5-trace-2 消去 II：f : A⊗X⊗Y → B⊗X⊗Y（索引序 ((A·x)+X)·y+Y），
/// 先跡 Y 再跡 X = 一次跡 X⊗Y。
pub fn trace_vanishing_residual(
  f : Array[Double],
  a : Int32,
  b : Int32,
  x : Int32,
  y : Int32,
) -> Double {
  let z = x * y
  // 直接跡 Z = X⊗Y（把 (A·z)+Z 當單一伸展）
  let direct = partial_trace(f, a, b, z)
  // 先跡 Y：f 視為 A⊗X → B⊗X、內嵌 Y：行 ( (i·x+k)·y + s )
  let stride = a * x * y
  let mid = Array::makei(b * x * a * x, fn(t) {
    let r = t / (a * x)
    let c = t % (a * x)
    if r % x != c % x {
      0.0 // 共享 X 指標不一致：無貢獻
    } else {
      let mut s2 = 0.0
      let mut s = 0
      while s < y {
        s2 = s2 + f[(r * y + s) * stride + (c * y + s)]
        s = s + 1
      }
      s2
    }
  })
  let step = partial_trace(mid, a, b, x)
  let mut mx = 0.0
  for i in 0..<(a * b) {
    let d = (direct[i] - step[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T5-trace-3 自然性：f : A⊗X → B⊗Y、g : Y → X：
///   Tr^X(f∘(id_A⊗g)) = Tr^Y((id_B⊗g)∘f)。
pub fn trace_dinaturality_residual(
  f : Array[Double],
  g : Array[Int32],
  a : Int32,
  b : Int32,
  x : Int32,
  y : Int32,
) -> Double {
  // id_A ⊗ g : A⊗Y → A⊗X（(a·y)+y ↦ (a·x)+g(y)）
  let idag = Array::makei(a * x * a * y, fn(t) {
    let r = t / (a * y)
    let c = t % (a * y)
    let ai = r / x
    let xi = r % x
    let aj = c / y
    let yj = c % y
    if ai == aj && xi == g[yj] {
      1.0
    } else {
      0.0
    }
  })
  // f ∘ (id_A⊗g) : A⊗Y → B⊗Y —— 矩陣乘（f: (b·y)×(a·x)）
  let lhs_in = mat_mul_flat(f, b * y, a * x, idag, a * x, a * y)
  let lhs = partial_trace(lhs_in, a, b, y)
  // id_B ⊗ g : B⊗Y → B⊗X
  let idbg = Array::makei(b * x * b * y, fn(t) {
    let r = t / (b * y)
    let c = t % (b * y)
    let bi = r / x
    let xi = r % x
    let bj = c / y
    let yj = c % y
    if bi == bj && xi == g[yj] {
      1.0
    } else {
      0.0
    }
  })
  // (id_B⊗g) ∘ f : A⊗X → B⊗X
  let rhs_in = mat_mul_flat(idbg, b * x, b * y, f, b * y, a * x)
  let rhs = partial_trace(rhs_in, a, b, x)
  let mut mx = 0.0
  for i in 0..<(a * b) {
    let d = (lhs[i] - rhs[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// 通用矩陣乘：C(m×n) = A(m×k)·B(k×n)。
fn mat_mul_flat(
  a : Array[Double],
  m : Int32,
  k : Int32,
  b : Array[Double],
  k2 : Int32,
  n : Int32,
) -> Array[Double] {
  if k != k2 || a.length() != m * k || b.length() != k * n {
    abort("mat_mul_flat: shape mismatch")
  }
  Array::makei(m * n, fn(t) {
    let i = t / n
    let j = t % n
    let mut s = 0.0
    let mut p = 0
    while p < k {
      s = s + a[i * k + p] * b[p * n + j]
      p = p + 1
    }
    s
  })
}

///|
/// 延遲保護迭代：y_0 = 0、y_{t+1} = a + b·y_t（回路含單位延遲）。
pub fn guarded_iter(a : Double, b : Double, steps : Int32) -> Double {
  let mut y = 0.0
  let mut t = 0
  while t < steps {
    y = a + b * y
    t = t + 1
  }
  y
}

///|
/// T5-trace-4(1) 收斂（守衛 |b|<1）：|y_n − a/(1−b)|。
pub fn guarded_converge_residual(
  a : Double,
  b : Double,
  steps : Int32,
) -> Double {
  if b.abs() >= 1.0 {
    return 1.0e300
  }
  let closed = a / (1.0 - b)
  (guarded_iter(a, b, steps) - closed).abs()
}

///|
/// T5-trace-4(2) 無守衛發散見證（b = 1）：y_n = n·a 線性增長，
/// 回傳 y_n / (n·|a|)（≈1 即無有限不動點）。
pub fn unguarded_growth_ratio(a : Double, steps : Int32) -> Double {
  if a == 0.0 || steps < 1 {
    return 0.0
  }
  guarded_iter(a, 1.0, steps) / (steps.to_double() * a.abs())
}
