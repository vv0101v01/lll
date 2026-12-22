///|
/// ---------------- 範疇3：貝特自由能 / 菊池自由能 ----------------
/// 樹狀馬可夫鏈 A—B—C（節點勢 ψ、邊勢 ψ_AB、ψ_BC；樹熵 H = Σ_e H(b_e) − Σ_內部 H(b_i)，
/// 葉節點熵已含於其唯一邊）：
///   F_Bethe(b) = Σ_e Σ b_e ln b_e − Σ_內部 Σ b_i ln b_i
///               − Σ_i Σ b_i ln ψ_i − Σ_e Σ b_e ln ψ_e
/// （菊池一階邊聚類展開於成對勢下與貝特同式。）
/// 定理：
///   T3-bf-1 BP 固定點（樹上 = 精確邊緣）⇒ F_Bethe = −ln Z（精確性）。
///   T3-bf-2 變分性：任意正消息誘導的一致信念族 F_Bethe ≥ −ln Z（擾動見證）。

///|
pub(all) struct BetheChain {
  k : Int32 // 每節點狀態數
  u0 : Array[Double]
  u1 : Array[Double]
  u2 : Array[Double]
  p01 : Array[Double] // k×k row-major
  p12 : Array[Double]
}

///|
pub fn mk_bethe(
  k : Int32,
  u0 : Array[Double],
  u1 : Array[Double],
  u2 : Array[Double],
  p01 : Array[Double],
  p12 : Array[Double],
) -> BetheChain {
  if k < 2 ||
    u0.length() != k ||
    u1.length() != k ||
    u2.length() != k ||
    p01.length() != k * k ||
    p12.length() != k * k {
    abort("mk_bethe: shape mismatch")
  }
  // 勢函數須為正（ln 定義域；防止 1e300 靜默路徑）
  for v in u0 {
    if !(v > 0.0) {
      abort("mk_bethe: potentials must be positive")
    }
  }
  for v in u1 {
    if !(v > 0.0) {
      abort("mk_bethe: potentials must be positive")
    }
  }
  for v in u2 {
    if !(v > 0.0) {
      abort("mk_bethe: potentials must be positive")
    }
  }
  for v in p01 {
    if !(v > 0.0) {
      abort("mk_bethe: potentials must be positive")
    }
  }
  for v in p12 {
    if !(v > 0.0) {
      abort("mk_bethe: potentials must be positive")
    }
  }
  BetheChain::{ k, u0, u1, u2, p01, p12, }
}

///|
/// 精確配分函數 Z = Σ ψ_A ψ_AB ψ_B ψ_BC ψ_C。
pub fn bethe_z(c : BetheChain) -> Double {
  let k = c.k
  let mut z = 0.0
  for i in 0..<k {
    for j in 0..<k {
      for l in 0..<k {
        z = z +
          c.u0[i] * c.p01[i * k + j] * c.u1[j] * c.p12[j * k + l] * c.u2[l]
      }
    }
  }
  z
}

///|
/// BP 消息：m_AB(j) = Σ_i ψ_A(i)ψ_AB(i,j)；m_CB(j) = Σ_l ψ_BC(j,l)ψ_C(l)。
pub fn bethe_messages(c : BetheChain) -> (Array[Double], Array[Double]) {
  let k = c.k
  let mab = Array::makei(k, fn(j) {
    let mut s = 0.0
    for i in 0..<k {
      s = s + c.u0[i] * c.p01[i * k + j]
    }
    s
  })
  let mcb = Array::makei(k, fn(j) {
    let mut s = 0.0
    for l in 0..<k {
      s = s + c.p12[j * k + l] * c.u2[l]
    }
    s
  })
  (mab, mcb)
}

///|
/// 由消息構造一致信念族 (b0, b1, b2, b01, b12)（任意正消息下邊緣相容）：
///   b1 ∝ ψ_B·m_AB·m_CB（含節點勢 ψ_B）；
///   b01(i,j) = b1(j)·ψ_A(i)ψ_AB(i,j)/m_AB(j)（Σ_i 恰 = b1）；
///   b12(j,l) = b1(j)·ψ_BC(j,l)ψ_C(l)/m_CB(j)（Σ_l 恰 = b1）；
///   b0 = Σ_j b01；b2 = Σ_j b12。
pub fn bethe_beliefs(
  c : BetheChain,
  mab : Array[Double],
  mcb : Array[Double],
) -> (Array[Double], Array[Double], Array[Double], Array[Double], Array[Double]) {
  let k = c.k
  // b1 ∝ ψ_B·m_AB·m_CB（含節點勢 ψ_B）
  let b1r = Array::makei(k, fn(j) { c.u1[j] * mab[j] * mcb[j] })
  let mut z1 = 0.0
  for j in 0..<k {
    z1 = z1 + b1r[j]
  }
  if !(z1 > 0.0) {
    abort("bethe_beliefs: zero mass")
  }
  let b1 = Array::makei(k, fn(j) { b1r[j] / z1 })
  // 一致族（任意正消息）：b01(i,j) = b1(j)·ψ_A(i)ψ_AB(i,j)/m_AB(j)（i 邊緣恰為 b1）
  let b01 = Array::makei(k * k, fn(t) {
    let i = t / k
    let j = t % k
    if !(mab[j] > 0.0) {
      abort("bethe_beliefs: non-positive message")
    }
    b1[j] * c.u0[i] * c.p01[i * k + j] / mab[j]
  })
  let b0 = Array::makei(k, fn(i) {
    let mut s = 0.0
    for j in 0..<k {
      s = s + b01[i * k + j]
    }
    s
  })
  // b12(j,l) = b1(j)·ψ_BC(j,l)ψ_C(l)/m_CB(j)（l 邊緣恰為 b1）
  let b12 = Array::makei(k * k, fn(t) {
    let j = t / k
    let l = t % k
    if !(mcb[j] > 0.0) {
      abort("bethe_beliefs: non-positive message")
    }
    b1[j] * c.p12[j * k + l] * c.u2[l] / mcb[j]
  })
  let b2 = Array::makei(k, fn(l) {
    let mut s = 0.0
    for j in 0..<k {
      s = s + b12[j * k + l]
    }
    s
  })
  (b0, b1, b2, b01, b12)
}

///|
fn ent_terms(b : Array[Double]) -> Double {
  let mut s = 0.0
  for v in b {
    if v > 0.0 || v.is_nan() {
      s = s + v * @math.ln(v)
    }
  }
  s
}

///|
fn cross_terms(b : Array[Double], psi : Array[Double]) -> Double {
  let mut s = 0.0
  for i in 0..<b.length() {
    if b[i] > 0.0 || b[i].is_nan() {
      if psi[i] <= 0.0 {
        return 1.0e300
      }
      s = s + b[i] * @math.ln(psi[i])
    }
  }
  s
}

///|
/// 貝特自由能（由信念族；鏈 A—B—C，內部節點 = B）：
///     F = Σ_e Σ b_e ln b_e − Σ_內部 Σ b_i ln b_i − Σ ⟨ln ψ⟩（節點）− Σ ⟨ln ψ_e⟩（邊）。
/// 樹熵 H = Σ_e H(b_e) − Σ_內部 H(b_i)（葉節點熵已含於其唯一邊），F = −H − ⟨ln ψ⟩。
pub fn bethe_free_energy(
  c : BetheChain,
  b0 : Array[Double],
  b1 : Array[Double],
  b2 : Array[Double],
  b01 : Array[Double],
  b12 : Array[Double],
) -> Double {
  let internal = ent_terms(b1) // 內部節點 B（葉節點 A、C 不計）
  let edges = ent_terms(b01) + ent_terms(b12)
  let unode = cross_terms(b0, c.u0) +
    cross_terms(b1, c.u1) +
    cross_terms(b2, c.u2)
  let mut uedge = 0.0
  for t in 0..<(c.k * c.k) {
    if b01[t] > 0.0 {
      if c.p01[t] <= 0.0 {
        return 1.0e300
      }
      uedge = uedge + b01[t] * @math.ln(c.p01[t])
    }
    if b12[t] > 0.0 {
      if c.p12[t] <= 0.0 {
        return 1.0e300
      }
      uedge = uedge + b12[t] * @math.ln(c.p12[t])
    }
  }
  edges - internal - unode - uedge
}

///|
/// T3-bf-1 殘差：|F_Bethe(BP固定點) − (−ln Z)|。
pub fn bethe_exactness_residual(c : BetheChain) -> Double {
  let (mab, mcb) = bethe_messages(c)
  let (b0, b1, b2, b01, b12) = bethe_beliefs(c, mab, mcb)
  let f = bethe_free_energy(c, b0, b1, b2, b01, b12)
  let lz = @math.ln(bethe_z(c))
  (f + lz).abs()
}

///|
/// T3-bf-2 見證：對消息作確定性擾動（正尺度）後 F_Bethe ≥ −ln Z − eps。
pub fn bethe_variation_witness(c : BetheChain, scale : Double) -> Bool {
  let (mab0, mcb0) = bethe_messages(c)
  if scale <= 0.0 {
    abort("bethe_variation_witness: scale must be positive")
  }
  // 擾動消息 A→B：mab'(j) = mab(j)·exp(±scale)（恆正；任意 scale 皆為有效競爭者）
  let mab = Array::makei(c.k, fn(j) {
    let sgn = if j % 2 == 0 { 1.0 } else { -1.0 }
    mab0[j] * @math.exp(scale * sgn)
  })
  let (b0, b1, b2, b01, b12) = bethe_beliefs(c, mab, mcb0)
  let f = bethe_free_energy(c, b0, b1, b2, b01, b12)
  f >= -@math.ln(bethe_z(c)) - 1.0e-9
}
