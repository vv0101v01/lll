///|
/// ---------------- 範疇3：貝特自由能 / 菊池自由能 ----------------
/// 樹狀馬可夫鏈 A—B—C（節點勢 ψ、邊勢 ψ_AB、ψ_BC；樹熵 H = Σ_e H(b_e) − Σ_內部 H(b_i)，
/// 葉節點熵已含於其唯一邊）：
///   F_Bethe(b) = Σ_e Σ b_e ln b_e − Σ_內部 Σ b_i ln b_i
///               − Σ_i Σ b_i ln ψ_i − Σ_e Σ b_e ln ψ_e
/// （菊池一階邊聚類展開於成對勢下與貝特同式。）
/// 定理：
///   T3-bf-1 BP 固定點（樹上 = 精確邊緣）⇒ F_Bethe = −ln Z（精確性）。
///   T3-bf-2 變分性（單向見證）：沿固定正尺度擾動之消息族 F_Bethe ≥ −ln Z；
///     變分界之本質面（一致信念流形上的全方向極小／駐點）見三空間特化
///     T3-bf-3/4/5。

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

///|
///由消息構造信念族 (b0, b1, b2, b01, b12)。邊緣相容（Σ_i b01 = b1、
/// Σ_l b12 = b1）恰於 BP 固定點消息成立；任意正消息下為實值信念表
///（變分評估用；不相容度之商刻畫見 T3-bf-5）：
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
  // 固定點消息下相容：b01(i,j) = b1(j)·ψ_A(i)ψ_AB(i,j)/m_AB(j)（Σ_i 恰 = b1）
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

///|
/// ===== 三空間特化（普適定理置換：T3-bf-1..2 → 正交／對偶／商） =====
///   [正交空間] T3-bf-3 `bf_orth_check`：Bethe 自由能在【一致信念流形】上
///     以 b1 = (x, 1−x) 參數化——固定點 x* 為駐點（有限差分梯度 ≈ 0）
///     與嚴格極小（掃描皆 ≥、二次抬升 > 0）。
///   [對偶空間] T3-bf-4 `bf_dual_check`：對偶間隙結構——固定點強間隙
///     F(x*) − (−ln Z) = 0；全體一致競爭者弱間隙 ≥ 0（對偶可行）。
///   [商空間]   T3-bf-5 `bf_quot_check`：信念空間的原像纖維——邊緣相容
///     （Σ b01 = b1、Σ b12 = b1）恰於固定點消息成立；擾動消息即脫離
///     相容商（不相容度 > 0 見證）。

///|
/// 一致流形上的 F：給定 b1（和為 1），以固定點消息為橋構造相容族並評估 F。
fn bethe_F_consistent(c : BetheChain, b1 : Array[Double]) -> Double {
  let k = c.k
  if b1.length() != k {
    abort("bethe_F_consistent: b1 length mismatch")
  }
  let (mab, mcb) = bethe_messages(c)
  let b01 = Array::makei(k * k, fn(t) {
    let i = t / k
    let j = t % k
    b1[j] * c.u0[i] * c.p01[i * k + j] / mab[j]
  })
  let b0 = Array::makei(k, fn(i) {
    let mut s = 0.0
    for j in 0..<k {
      s = s + b01[i * k + j]
    }
    s
  })
  let b12 = Array::makei(k * k, fn(t) {
    let j = t / k
    let l = t % k
    b1[j] * c.p12[j * k + l] * c.u2[l] / mcb[j]
  })
  let b2 = Array::makei(k, fn(l) {
    let mut s = 0.0
    for j in 0..<k {
      s = s + b12[j * k + l]
    }
    s
  })
  bethe_free_energy(c, b0, b1, b2, b01, b12)
}

///|
/// T3-bf-3 正交特化：一致流形上固定點為駐點與嚴格極小。
pub fn bf_orth_check() -> Bool {
  let c = mk_bethe(
    2,
    [1.2, 0.8],
    [0.9, 1.1],
    [1.0, 1.0],
    [1.0, 0.4, 0.4, 1.0],
    [1.0, 0.6, 0.6, 1.0],
  )
  let (mab, mcb) = bethe_messages(c)
  let (_, b1f, _, _, _) = bethe_beliefs(c, mab, mcb)
  let x0 = b1f[0]
  let mut ok = true
  // 駐點：有限差分梯度 ≈ 0
  let h = 1.0e-5
  let fd = (
      bethe_F_consistent(c, [x0 + h, 1.0 - (x0 + h)]) -
      bethe_F_consistent(c, [x0 - h, 1.0 - (x0 - h)])
    ) /
    (2.0 * h)
  if fd.abs() > 1.0e-6 || fd.is_nan() {
    ok = false
  }
  // 極小：掃描一致競爭者皆不低於固定點
  let f0 = bethe_F_consistent(c, b1f)
  for x in [0.1, 0.25, 0.4, 0.6, 0.75, 0.9] {
    let fx = bethe_F_consistent(c, [x, 1.0 - x])
    if fx < f0 - 1.0e-9 {
      ok = false
    }
  }
  // 嚴格抬升（二次曲率見證）
  let up = bethe_F_consistent(c, [x0 + 0.05, 1.0 - (x0 + 0.05)])
  if up - f0 < 1.0e-4 {
    ok = false
  }
  ok
}

///|
/// T3-bf-4 對偶特化：強間隙 0 ＋ 弱間隙非負（一致族全域）。
pub fn bf_dual_check() -> Bool {
  let c = mk_bethe(
    2,
    [1.2, 0.8],
    [0.9, 1.1],
    [1.0, 1.0],
    [1.0, 0.4, 0.4, 1.0],
    [1.0, 0.6, 0.6, 1.0],
  )
  let (mab, mcb) = bethe_messages(c)
  let (_, b1f, _, _, _) = bethe_beliefs(c, mab, mcb)
  let lz = @math.ln(bethe_z(c))
  let mut ok = true
  // 強對偶：固定點間隙 = 0
  let gap0 = bethe_F_consistent(c, b1f) + lz
  if gap0.abs() > 1.0e-12 || gap0.is_nan() {
    ok = false
  }
  // 弱對偶：全體一致競爭者間隙 ≥ 0
  for x in [0.05, 0.2, 0.35, 0.6, 0.75, 0.9, 0.95] {
    let gap = bethe_F_consistent(c, [x, 1.0 - x]) + lz
    if gap < -1.0e-9 || gap.is_nan() {
      ok = false
    }
  }
  ok
}

///|
/// T3-bf-5 商特化：邊緣相容纖維——固定點相容、擾動消息不相容（見證）。
pub fn bf_quot_check() -> Bool {
  let c = mk_bethe(
    2,
    [1.2, 0.8],
    [0.9, 1.1],
    [1.0, 1.0],
    [1.0, 0.4, 0.4, 1.0],
    [1.0, 0.6, 0.6, 1.0],
  )
  let k = c.k
  let (mab0, mcb0) = bethe_messages(c)
  let consist = fn(mab : Array[Double], mcb : Array[Double]) -> Double {
    let (_, b1, _, b01, b12) = bethe_beliefs(c, mab, mcb)
    let mut d = 0.0
    for j in 0..<k {
      let mut s1 = 0.0
      for i in 0..<k {
        s1 = s1 + b01[i * k + j]
      }
      let mut s2 = 0.0
      for l in 0..<k {
        s2 = s2 + b12[j * k + l]
      }
      let e1 = (s1 - b1[j]).abs()
      let e2 = (s2 - b1[j]).abs()
      if e1 > d {
        d = e1
      }
      if e2 > d {
        d = e2
      }
    }
    d
  }
  let c0 = consist(mab0, mcb0)
  if c0 > 1.0e-12 || c0.is_nan() {
    return false
  }
  let mab = Array::makei(k, fn(j) {
    let sgn = if j % 2 == 0 { 1.0 } else { -1.0 }
    mab0[j] * @math.exp(0.8 * sgn)
  })
  let c1 = consist(mab, mcb0)
  c1 > 1.0e-6 && !c1.is_nan()
}
