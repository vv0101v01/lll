///|
/// ---------------- 範疇5：行為函子 ----------------
/// Mealy 餘代數（以 OpenSys 線性特例）之行為：
///   behavior(M, u₀..u_{T−1}) = y₀..y_{T−1}（逐點推進狀態）。
/// 行為是涵子：B(I) = id（恆等流）、B(s₂∘s₁) = B(s₂)∘B(s₁)。
/// 定理：
///   T5-behav-1 恆等系統行為 = 恆等流（殘差 0）。
///   T5-behav-2 串聯行為複合：behavior(series(s₁,s₂)) =
///           behavior(s₂)∘behavior(s₁)（殘差 0）。
///   T5-behav-3 共軛不變：座標變換 S（S·A = A'·S 等）下行為相同（殘差 0）。

///|
/// 行為：輸入流（長 T、每步長 ni）→ 輸出流（長 T、每步長 no）。
pub fn behavior(
  s : OpenSys,
  x0 : Array[Double],
  inputs : Array[Array[Double]],
) -> Array[Array[Double]] {
  if x0.length() != s.ns {
    abort("behavior: state dim mismatch")
  }
  let mut x = Array::makei(s.ns, fn(i) { x0[i] })
  Array::makei(inputs.length(), fn(t) {
    let u = inputs[t]
    if u.length() != s.ni {
      abort("behavior: input dim mismatch")
    }
    // y = C x + D u
    let y = Array::makei(s.no, fn(i) {
      let mut acc = 0.0
      for j in 0..<s.ns {
        acc = acc + s.c[i * s.ns + j] * x[j]
      }
      for j in 0..<s.ni {
        acc = acc + s.d[i * s.ni + j] * u[j]
      }
      acc
    })
    // x' = A x + B u
    let nx = Array::makei(s.ns, fn(i) {
      let mut acc = 0.0
      for j in 0..<s.ns {
        acc = acc + s.a[i * s.ns + j] * x[j]
      }
      for j in 0..<s.ni {
        acc = acc + s.b[i * s.ni + j] * u[j]
      }
      acc
    })
    x = nx
    y
  })
}

///|
/// 兩行為流最大差。
pub fn stream_max_diff(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Double {
  if a.length() != b.length() {
    return 1.0e300
  }
  let mut mx = 0.0
  for t in 0..<a.length() {
    if a[t].length() != b[t].length() {
      return 1.0e300
    }
    for i in 0..<a[t].length() {
      let d = (a[t][i] - b[t][i]).abs()
      if d > mx || d.is_nan() {
        mx = d
      }
    }
  }
  mx
}

///|
/// 行為複合：先 s₁ 後 s₂ —— 對輸入流逐步推進兩段（中間流接線）。
pub fn behavior_compose(
  s1 : OpenSys,
  s2 : OpenSys,
  x1 : Array[Double],
  x2 : Array[Double],
  inputs : Array[Array[Double]],
) -> Array[Array[Double]] {
  if s1.no != s2.ni {
    abort("behavior_compose: interface mismatch")
  }
  let mid = behavior(s1, x1, inputs)
  behavior(s2, x2, mid)
}

///|
/// T5-behav-1 恆等系統行為 = 恆等流（y_t = u_t）。
pub fn behavior_identity_residual(
  n : Int32,
  inputs : Array[Array[Double]],
) -> Double {
  let id = opsys_identity(n)
  let out = behavior(id, [], inputs)
  let mut mx = 0.0
  for t in 0..<inputs.length() {
    for i in 0..<n {
      let d = (out[t][i] - inputs[t][i]).abs()
      if d > mx || d.is_nan() {
        mx = d
      }
    }
  }
  mx
}

///|
/// T5-behav-2 行為複合律：behavior(series(s₁,s₂)) = behavior(s₂)∘behavior(s₁)。
pub fn behavior_series_residual(
  s1 : OpenSys,
  s2 : OpenSys,
  x1 : Array[Double],
  x2 : Array[Double],
  inputs : Array[Array[Double]],
) -> Double {
  // 合成系統初值 = x1⧺x2（與分段推進同起點）
  let x0 = Array::make(0, 0.0)
  for v in x1 {
    x0.push(v)
  }
  for v in x2 {
    x0.push(v)
  }
  let composed = behavior(opsys_series(s1, s2), x0, inputs)
  let staged = behavior_compose(s1, s2, x1, x2, inputs)
  stream_max_diff(composed, staged)
}

///|
/// T5-behav-3 共軛不變：給定 S（可逆、與 A 纏繞且 SB = B'、C' S = C、
/// D' = D），兩系統行為相同。
/// 此處以對角 S（s ≠ 0）簡化：S⁻¹ = diag(1/s)。
pub fn behavior_conjugacy_residual(
  s : OpenSys,
  sv : Array[Double], // 對角元（長 ns）
  inputs : Array[Array[Double]],
) -> Double {
  let n = s.ns
  if sv.length() != n {
    abort("behavior_conjugacy: sv dim mismatch")
  }
  // A' = S A S⁻¹、B' = S B、C' = C S⁻¹、D' = D
  let si = Array::makei(n, fn(i) { 1.0 / sv[i] })
  let a2 = Array::make(n * n, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      a2[i * n + j] = sv[i] * s.a[i * n + j] * si[j]
    }
  }
  let b2 = Array::makei(n * s.ni, fn(t) { sv[t / s.ni] * s.b[t] })
  let c2 = Array::makei(s.no * n, fn(t) { s.c[t] * si[t % n] })
  let s2 = mk_opensys(n, s.ni, s.no, a2, b2, c2, s.d)
  let x0 = Array::makei(n, fn(i) { sv[i] * 1.0 }) // 對應初值 x'₀ = S x₀（取 x₀ = 1）
  let x0s = Array::makei(n, fn(_i) { 1.0 })
  let b1 = behavior(s, x0s, inputs)
  let b2s = behavior(s2, x0, inputs)
  stream_max_diff(b1, b2s)
}
