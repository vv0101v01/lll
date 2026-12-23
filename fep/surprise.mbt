///|
/// ---------------- 範疇3：驚奇度 / 自資訊 ----------------
/// 自資訊 I(x) = −ln p(x)；期望自資訊 = 熵 H(p)。
/// 定理：
///   T3-sur-1 鏈式法則：H(X,Y) = H(X) + H(Y|X)（計算雙向相等）。

///|
/// 自資訊 I(i) = −ln p(i)；p(i)=0 → +1e300（ln 0 的有限替身）。
pub fn surprisal(p : @markov.Kernel, i : Int32) -> Double {
  if p.rows != 1 || i < 0 || i >= p.cols {
    abort("surprisal: p must be 1×n and i in range")
  }
  let px = @markov.at(p, 0, i)
  if px <= 0.0 {
    1.0e300
  } else {
    -@math.ln(px)
  }
}

///|
/// 期望自資訊（熵）H(p) = Σ p·ln(1/p)。
pub fn expected_surprisal(p : @markov.Kernel) -> Double {
  if p.rows != 1 {
    abort("expected_surprisal: p must be a row dist")
  }
  let mut acc = 0.0
  for i in 0..<p.cols {
    let px = @markov.at(p, 0, i)
    if px > 0.0 || px.is_nan() {
      acc = acc + px * -@math.ln(px)
    }
  }
  acc
}

///|
/// 聯合分佈（1×(x*y)，主序 x*y+y′）的 X 邊緣（1×X）。
pub fn joint_marginal_x(
  j : @markov.Kernel,
  x : Int32,
  y : Int32,
) -> @markov.Kernel {
  if j.rows != 1 || j.cols != x * y {
    abort("joint_marginal_x: shape mismatch")
  }
  @markov.Kernel::dist(x, fn(i) {
    let mut s = 0.0
    for k in 0..<y {
      s = s + @markov.at(j, 0, i * y + k)
    }
    s
  })
}

///|
/// 條件熵 H(Y|X) = Σ_x p(x)·H(Y|x)。
pub fn conditional_surprisal(
  j : @markov.Kernel,
  x : Int32,
  y : Int32,
) -> Double {
  let jx = joint_marginal_x(j, x, y)
  let mut acc = 0.0
  for i in 0..<x {
    let px = @markov.at(jx, 0, i)
    if px > 1.0e-300 {
      // 行條件化：p(y|x) = j(x,y)/p(x)
      let mut h = 0.0
      for k in 0..<y {
        let pj = @markov.at(j, 0, i * y + k)
        if pj > 0.0 {
          let pyx = pj / px
          h = h + pyx * -@math.ln(pyx)
        }
      }
      acc = acc + px * h
    }
  }
  acc
}

///|
/// T3-sur-1 殘差：|H(X,Y) − (H(X) + H(Y|X))|。
pub fn surprisal_chain_residual(
  j : @markov.Kernel,
  x : Int32,
  y : Int32,
) -> Double {
  let jx = joint_marginal_x(j, x, y)
  let lhs = expected_surprisal(j)
  let rhs = expected_surprisal(jx) + conditional_surprisal(j, x, y)
  (lhs - rhs).abs()
}
