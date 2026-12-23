///|
/// ---------------- 範疇5：開放動力系統 / 介面餘代數 ----------------
/// 線性開放系統（狀態空間）：
///   x' = A·x + B·u、y = C·x + D·u（介面 u → y、內部態 x）。
/// 此即 Mealy 餘代數之線性特例；態射 = 介面間態射（串聯）。
/// 定理：
///   T5-odsys-1 串聯結合律：(s₁∘s₂)∘s₃ = s₁∘(s₂∘s₃)（矩陣殘差 0）。
///   T5-odsys-2 單位介線：恆等系統 I（x' = x、y = u）為串聯單位（殘差 0）。

///|
pub(all) struct OpenSys {
  ns : Int32 // 狀態維
  ni : Int32 // 輸入維
  no : Int32 // 輸出維
  a : Array[Double] // ns×ns
  b : Array[Double] // ns×ni
  c : Array[Double] // no×ns
  d : Array[Double] // no×ni
}

///|
pub fn mk_opensys(
  ns : Int32,
  ni : Int32,
  no : Int32,
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
  d : Array[Double],
) -> OpenSys {
  if ns < 0 || ni < 1 || no < 1 {
    abort("mk_opensys: bad dims")
  }
  if a.length() != ns * ns ||
    b.length() != ns * ni ||
    c.length() != no * ns ||
    d.length() != no * ni {
    abort("mk_opensys: shape mismatch")
  }
  OpenSys::{ ns, ni, no, a, b, c, d, }
}

///|
/// 恆等介線（無狀態：y = u）。
pub fn opensys_identity(n : Int32) -> OpenSys {
  mk_opensys(
    0,
    n,
    n,
    [],
    [],
    [],
    Array::makei(n * n, fn(t) { if t / n == t % n { 1.0 } else { 0.0 } }),
  )
}

///|
/// 串聯 s₁ : u→y、s₂ : y→z（s₂.ni = s₁.no）：
///   合狀態 (x₁, x₂)：
///   A = [A₁ 0; B₂C₁ A₂]、B = [B₁; B₂D₁]、C = [D₂C₁ C₂]、D = D₂D₁。
pub fn opensys_series(s1 : OpenSys, s2 : OpenSys) -> OpenSys {
  if s1.no != s2.ni {
    abort("opensys_series: interface mismatch")
  }
  let n1 = s1.ns
  let n2 = s2.ns
  let ns = n1 + n2
  let ni = s1.ni
  let no = s2.no
  let a = Array::make(ns * ns, 0.0)
  let b = Array::make(ns * ni, 0.0)
  let c = Array::make(no * ns, 0.0)
  let d = Array::make(no * ni, 0.0)
  // A：左上 A₁、右下 A₂、左下 B₂C₁
  for i in 0..<n1 {
    for j in 0..<n1 {
      a[i * ns + j] = s1.a[i * n1 + j]
    }
  }
  for i in 0..<n2 {
    for j in 0..<n2 {
      a[(n1 + i) * ns + (n1 + j)] = s2.a[i * n2 + j]
    }
    // 左下塊 B₂C₁：x₂' 依賴 x₁（y₁ = C₁x₁ + D₁u）
    for j in 0..<n1 {
      let mut s = 0.0
      for kk in 0..<s1.no {
        s = s + s2.b[i * s2.ni + kk] * s1.c[kk * n1 + j]
      }
      a[(n1 + i) * ns + j] = s
    }
  }
  // B：上 B₁、下 B₂D₁
  for i in 0..<n1 {
    for j in 0..<ni {
      b[i * ni + j] = s1.b[i * ni + j]
    }
  }
  for i in 0..<n2 {
    for j in 0..<ni {
      let mut s = 0.0
      for kk in 0..<s1.no {
        s = s + s2.b[i * s2.ni + kk] * s1.d[kk * ni + j]
      }
      b[(n1 + i) * ni + j] = s
    }
  }
  // C：左 D₂C₁、右 C₂
  for i in 0..<no {
    for j in 0..<n1 {
      let mut s = 0.0
      for kk in 0..<s1.no {
        s = s + s2.d[i * s2.ni + kk] * s1.c[kk * n1 + j]
      }
      c[i * ns + j] = s
    }
    for j in 0..<n2 {
      c[i * ns + (n1 + j)] = s2.c[i * n2 + j]
    }
    for j in 0..<ni {
      let mut s = 0.0
      for kk in 0..<s1.no {
        s = s + s2.d[i * s2.ni + kk] * s1.d[kk * ni + j]
      }
      d[i * ni + j] = s
    }
  }
  mk_opensys(ns, ni, no, a, b, c, d)
}

///|
/// 系統參數最大差（同形）。
pub fn opensys_max_diff(x : OpenSys, y : OpenSys) -> Double {
  if x.ns != y.ns || x.ni != y.ni || x.no != y.no {
    return 1.0e300
  }
  let mut mx = 0.0
  for i in 0..<x.a.length() {
    let d0 = (x.a[i] - y.a[i]).abs()
    if d0 > mx || d0.is_nan() {
      mx = d0
    }
  }
  for i in 0..<x.b.length() {
    let d1 = (x.b[i] - y.b[i]).abs()
    if d1 > mx || d1.is_nan() {
      mx = d1
    }
  }
  for i in 0..<x.c.length() {
    let d2 = (x.c[i] - y.c[i]).abs()
    if d2 > mx || d2.is_nan() {
      mx = d2
    }
  }
  for i in 0..<x.d.length() {
    let d3 = (x.d[i] - y.d[i]).abs()
    if d3 > mx || d3.is_nan() {
      mx = d3
    }
  }
  mx
}

///|
/// T5-odsys-1 結合律殘差。
pub fn series_associative_residual(
  s1 : OpenSys,
  s2 : OpenSys,
  s3 : OpenSys,
) -> Double {
  let left = opensys_series(opensys_series(s1, s2), s3)
  let right = opensys_series(s1, opensys_series(s2, s3))
  opensys_max_diff(left, right)
}

///|
/// T5-odsys-2 單位律殘差：series(I, s) = s = series(s, I)。
pub fn series_unital_residual(s : OpenSys) -> Double {
  let li = opensys_series(opensys_identity(s.ni), s)
  let ri = opensys_series(s, opensys_identity(s.no))
  let d1 = opensys_max_diff(li, s)
  let d2 = opensys_max_diff(ri, s)
  if d1 > d2 {
    d1
  } else {
    d2
  }
}
