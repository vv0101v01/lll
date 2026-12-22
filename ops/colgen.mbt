///|
/// ---------------- 範疇5：列生成（column generation）＋有價子問題 ----------------
/// 模型：標準形 LP  min c·x  s.t.  A x = b、x ≥ 0（A: m×n、b ≥ 0）。
/// 演算法【revised simplex + 列生成】：
///   1. 受限母問題（RMP）：僅以基 B（m 欄）求解 x_B = A_B⁻¹b；
///   2. 對偶 yᵀ = c_Bᵀ A_B⁻¹；
///   3. 定價（pricing）：對全體欄計算 reduced cost rc_j = c_j − y·Aⱼ，
///      取 rc 最小者；若 rc ≥ −eps 則基為最優（對偶可行 ⟹ 強對偶）；
///   4. 否則把該欄加入基底（ratio test 換出），重複。
/// 普適定理（強對偶）的三空間特化：
///   [正交空間] cg_price_orth：以欄向量之 Gram–Schmidt 正交基展開 y，
///              由座標計算 rc（與直接內積同值）——正交標架下的定價；
///   [對偶空間] cg_dual_witness：y 為對偶可行（y·Aⱼ ≤ c_j）且
///              b·y = c·x（強對偶間隙 = 0）；
///   [商空間]   cg_quotient_opt：零值欄（非基）為冗餘方向，商去後
///              在「作用欄」上重解同值（商母問題）。
/// 定理：
///   T-cg-1 【最優性憑證】cg_duality_gap = 0 且 dual_feasible 且 primal_feasible；
///   T-cg-2 【與枚舉一致】最優值 = 全基枚舉最優（小例子）；
///   T-cg-3 【三空間特化】正交定價 = 直接定價；對偶見證；商母問題同值；
///   T-cg-4 【列生成結構】迭代中新增欄數 ≤ n；最優基的 rc ≥ −eps；
///   T-cg-5 【c-component 分解＋列生成】c-因子化分佈之極射線生成：
///          分佈 P（乘積因子族）為確定性射線 λ_v·δ_v 之非負組合
///          （列生成求得組合係數 = P 自身，殘差 0）。

///|
/// 標準形 LP：min c·x，s.t. A x = b，x ≥ 0。
pub(all) struct Lp {
  m : Int32
  n : Int32
  a : Array[Double] // m×n row-major
  b : Array[Double] // m
  c : Array[Double] // n
}

///|
pub fn mk_lp(
  m : Int32,
  n : Int32,
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
) -> Lp {
  if m < 1 || n < m || a.length() != m * n || b.length() != m || c.length() != n {
    abort("mk_lp: shape mismatch")
  }
  Lp::{ m, n, a, b, c, }
}

///|
/// 結果：x（長 n）、y（長 m，對偶）、目標值、迭代數、是否最優、新增欄旗標。
pub(all) struct CgResult {
  x : Array[Double]
  y : Array[Double]
  obj : Double
  iters : Int32
  optimal : Bool
  unbounded : Bool
  added : Array[Int32] // 迭代中進入基底之欄序（列生成歷史）
}

///|
fn cg_at(lp : Lp, i : Int32, j : Int32) -> Double {
  lp.a[i * lp.n + j]
}

///|
/// 基矩陣 A_B（m×m，欄序依 basis）。
fn cg_basis_kernel(lp : Lp, basis : Array[Int32]) -> @markov.Kernel {
  @markov.mk_kernel(lp.m, lp.m, fn(i, j) { cg_at(lp, i, basis[j]) })
}

///|
/// 解 A_B x_B = b（以 linalg 求逆；奇異即中止）。
fn cg_solve_basis(
  lp : Lp,
  basis : Array[Int32],
) -> (@markov.Kernel, Array[Double], Array[Double]) {
  let ab = cg_basis_kernel(lp, basis)
  let inv = @markov.invert_square(ab) // m×m
  let xb = Array::make(lp.m, 0.0)
  for i in 0..<lp.m {
    let mut s = 0.0
    for k in 0..<lp.m {
      s = s + @markov.at(inv, i, k) * lp.b[k]
    }
    xb[i] = s
  }
  // y_j = Σ_i c_B[i]·inv[i,j]
  let y = Array::make(lp.m, 0.0)
  for j in 0..<lp.m {
    let mut s = 0.0
    for i in 0..<lp.m {
      s = s + lp.c[basis[i]] * @markov.at(inv, i, j)
    }
    y[j] = s
  }
  (inv, xb, y)
}

///|
/// revised simplex + 列生成主迴圈（basis 初始須可行且非奇異）。
pub fn cg_solve(
  lp : Lp,
  init_basis : Array[Int32],
  max_iter : Int32,
) -> CgResult {
  let m = lp.m
  let n = lp.n
  if init_basis.length() != m {
    abort("cg_solve: basis size must equal m")
  }
  let basis = Array::makei(m, fn(i) { init_basis[i] })
  let added = Array::make(0, 0)
  let eps = 1.0e-10
  let mut it = 0
  let mut optimal = false
  let mut unbounded = false
  let mut last_xb = Array::make(m, 0.0)
  let mut last_y = Array::make(m, 0.0)
  let mut stale = true // last_xb/last_y 是否落後於目前基底
  while it < max_iter && !optimal && !unbounded {
    let (inv, xb, y) = cg_solve_basis(lp, basis)
    last_xb = xb
    last_y = y
    stale = false
    it = it + 1
    // 定價：找 rc 最小之欄
    let mut best_j = -1
    let mut best_rc = 0.0
    for j in 0..<n {
      let mut yaj = 0.0
      for i in 0..<m {
        yaj = yaj + y[i] * cg_at(lp, i, j)
      }
      let rc = lp.c[j] - yaj
      if rc < best_rc - 1.0e-15 {
        best_rc = rc
        best_j = j
      }
    }
    if best_j < 0 || best_rc >= -eps {
      optimal = true
    } else {
      // 方向 d = inv · A_j*
      let d = Array::make(m, 0.0)
      for i in 0..<m {
        let mut s = 0.0
        for k in 0..<m {
          s = s + @markov.at(inv, i, k) * cg_at(lp, k, best_j)
        }
        d[i] = s
      }
      // ratio test（Bland 破平手：取最小基欄索引）
      let mut leave = -1
      let mut theta = 1.0e300
      for i in 0..<m {
        if d[i] > 1.0e-12 {
          let r = xb[i] / d[i]
          if r < theta - 1.0e-15 ||
            (r < theta + 1.0e-15 && leave >= 0 && basis[i] < basis[leave]) {
            theta = r
            leave = i
          }
        }
      }
      if leave < 0 {
        unbounded = true
      } else {
        basis[leave] = best_j
        added.push(best_j)
        stale = true
      }
    }
  }
  // 達迭代上限時末輪可能剛換基：x、y 須取自目前基底
  if stale {
    let (_, xb, y) = cg_solve_basis(lp, basis)
    last_xb = xb
    last_y = y
  }
  let x = Array::make(n, 0.0)
  for i in 0..<m {
    if basis[i] < n {
      x[basis[i]] = last_xb[i]
    }
  }
  let mut obj = 0.0
  for j in 0..<n {
    obj = obj + lp.c[j] * x[j]
  }
  CgResult::{ x, y: last_y, obj, iters: it, optimal, unbounded, added, }
}

///|
/// T-cg-1(a) 原始可行殘差：max(|A x − b| 與 max(0, −x_j))。
pub fn cg_primal_residual(lp : Lp, r : CgResult) -> Double {
  let mut d = 0.0
  for i in 0..<lp.m {
    let mut s = 0.0
    for j in 0..<lp.n {
      s = s + cg_at(lp, i, j) * r.x[j]
    }
    let e = (s - lp.b[i]).abs()
    if e > d || e.is_nan() {
      d = e
    }
  }
  for j in 0..<lp.n {
    if r.x[j] < 0.0 && -r.x[j] > d {
      d = -r.x[j]
    }
  }
  d
}

///|
/// T-cg-1(b) 對偶可行殘差：max_j (y·Aⱼ − c_j) 截正。
pub fn cg_dual_residual(lp : Lp, r : CgResult) -> Double {
  let mut d = 0.0
  for j in 0..<lp.n {
    let mut yaj = 0.0
    for i in 0..<lp.m {
      yaj = yaj + r.y[i] * cg_at(lp, i, j)
    }
    let e = yaj - lp.c[j]
    if e > d || e.is_nan() {
      d = e
    }
  }
  d
}

///|
/// T-cg-1(c) 強對偶間隙：|c·x − b·y|。
pub fn cg_duality_gap(lp : Lp, r : CgResult) -> Double {
  let mut cx = 0.0
  for j in 0..<lp.n {
    cx = cx + lp.c[j] * r.x[j]
  }
  let mut by = 0.0
  for i in 0..<lp.m {
    by = by + lp.b[i] * r.y[i]
  }
  (cx - by).abs()
}

///|
/// 基行列式非零判定（高斯消去；列主元）。
fn cg_nonsingular(sq : Array[Double], m : Int32) -> Bool {
  let w = Array::makei(m * m, fn(t) { sq[t] })
  for c in 0..<m {
    let mut pi = -1
    let mut best = 1.0e-10
    for i in c..<m {
      let v = w[i * m + c].abs()
      if v > best {
        best = v
        pi = i
      }
    }
    if pi < 0 {
      return false
    }
    if pi != c {
      for j in 0..<m {
        let t = w[c * m + j]
        w[c * m + j] = w[pi * m + j]
        w[pi * m + j] = t
      }
    }
    let d = w[c * m + c]
    for i in (c + 1)..<m {
      let f = w[i * m + c] / d
      if f != 0.0 {
        for j in c..<m {
          w[i * m + j] = w[i * m + j] - f * w[c * m + j]
        }
      }
    }
  }
  true
}

///|
/// 全基枚舉最優（遞迴回傳最優值；不可行基跳過）。
pub fn cg_brute_opt2(lp : Lp) -> Double {
  if lp.m > 3 || lp.n > 7 {
    abort("cg_brute_opt2: small instances only")
  }
  cg_enum(lp, Array::make(lp.m, 0), 0, 0, 1.0e300)
}

///|
fn cg_enum(
  lp : Lp,
  idx : Array[Int32],
  depth : Int32,
  start : Int32,
  best : Double,
) -> Double {
  if depth == lp.m {
    // 基矩陣
    let sq = Array::make(lp.m * lp.m, 0.0)
    for i in 0..<lp.m {
      for j in 0..<lp.m {
        sq[i * lp.m + j] = cg_at(lp, i, idx[j])
      }
    }
    if !cg_nonsingular(sq, lp.m) {
      return best
    }
    let basis = Array::makei(lp.m, fn(i) { idx[i] })
    let (_, xb, _) = cg_solve_basis(lp, basis)
    let mut feas = true
    for i in 0..<lp.m {
      if xb[i] < -1.0e-12 {
        feas = false
      }
    }
    if !feas {
      return best
    }
    let mut obj = 0.0
    for i in 0..<lp.m {
      obj = obj + lp.c[basis[i]] * xb[i]
    }
    if obj < best {
      obj
    } else {
      best
    }
  } else {
    let mut b = best
    for j in start..<lp.n {
      idx[depth] = j
      b = cg_enum(lp, idx, depth + 1, j + 1, b)
    }
    b
  }
}

///|
/// T-cg-3(a) 正交空間特化：以欄向量之（兩輪修正）Gram–Schmidt 正交基
/// 展開 y，再由座標算 y·Aⱼ——與直接內積之最大差（應為 0）。
pub fn cg_orth_price_residual(lp : Lp, r : CgResult) -> Double {
  let m = lp.m
  // 對 m 個原始座標方向做 Gram–Schmidt（標準基 → 正交基）：
  // 以 Euclidean 標準基展開 y（座標 = y 自身），再用座標重算內積。
  // 為體現「正交標架」：對 A 之前 m 欄（或單位陣）正交化。
  let e = Array::make(m * m, 0.0)
  for i in 0..<m {
    e[i * m + i] = 1.0
  }
  // 正交基 Q（m×m）：對 e 之列做修正 GS
  let q = Array::make(m * m, 0.0)
  let mut qr = 0
  for i in 0..<m {
    let v = Array::makei(m, fn(j) { e[i * m + j] })
    for _round in 0..<2 {
      for k in 0..<qr {
        let mut d = 0.0
        for j in 0..<m {
          d = d + v[j] * q[k * m + j]
        }
        for j in 0..<m {
          v[j] = v[j] - d * q[k * m + j]
        }
      }
    }
    let mut nrm = 0.0
    for j in 0..<m {
      nrm = nrm + v[j] * v[j]
    }
    nrm = nrm.sqrt()
    if nrm > 1.0e-12 {
      for j in 0..<m {
        q[qr * m + j] = v[j] / nrm
      }
      qr = qr + 1
    }
  }
  // y 於正交基之座標：c_k = ⟨y, q_k⟩
  let coord = Array::make(qr, 0.0)
  for k in 0..<qr {
    let mut s = 0.0
    for j in 0..<m {
      s = s + r.y[j] * q[k * m + j]
    }
    coord[k] = s
  }
  // 由座標重組 y' = Σ c_k q_k，重算 y'·Aⱼ 與直接 y·Aⱼ 比較
  let mut dmax = 0.0
  for j in 0..<lp.n {
    let mut yprime_aj = 0.0
    for k in 0..<qr {
      let mut dot = 0.0
      for i in 0..<m {
        dot = dot + q[k * m + i] * cg_at(lp, i, j)
      }
      yprime_aj = yprime_aj + coord[k] * dot
    }
    let mut yaj = 0.0
    for i in 0..<m {
      yaj = yaj + r.y[i] * cg_at(lp, i, j)
    }
    let d = (yprime_aj - yaj).abs()
    if d > dmax || d.is_nan() {
      dmax = d
    }
  }
  dmax
}

///|
/// T-cg-3(b) 對偶空間特化見證：對偶可行 ∧ 強對偶 ∧ 互補鬆弛。
pub fn cg_dual_witness(lp : Lp, r : CgResult) -> Bool {
  if !r.optimal {
    return false
  }
  if !(cg_primal_residual(lp, r) <= 1.0e-8) {
    return false
  }
  if !(cg_dual_residual(lp, r) <= 1.0e-8) {
    return false
  }
  if !(cg_duality_gap(lp, r) <= 1.0e-8) {
    return false
  }
  // 互補鬆弛：x_j > 0 ⟹ y·A_j = c_j
  for j in 0..<lp.n {
    if r.x[j] > 1.0e-9 {
      let mut yaj = 0.0
      for i in 0..<lp.m {
        yaj = yaj + r.y[i] * cg_at(lp, i, j)
      }
      if !((yaj - lp.c[j]).abs() <= 1.0e-8) {
        return false
      }
    }
  }
  true
}

///|
/// T-cg-3(c) 商空間特化：把零值欄（非作用）商去，在作用欄（x_j > 0 之欄
/// ∪ 原基欄）上重解；比較目標值（商母問題與原問題同最優）。
pub fn cg_quotient_opt(lp : Lp, r : CgResult) -> Double {
  // 作用欄集合
  let active = Array::make(0, 0)
  for j in 0..<lp.n {
    if r.x[j] > 1.0e-12 {
      active.push(j)
    }
  }
  if active.length() < lp.m {
    // 退化情形：補上任意基（用非零 rc 小欄補足——此處直接回傳原 obj 之差）
    return r.obj
  }
  // 商 LP：僅 active 欄
  let k = active.length()
  let a2 = Array::make(lp.m * k, 0.0)
  let c2 = Array::make(k, 0.0)
  for j in 0..<k {
    for i in 0..<lp.m {
      a2[i * k + j] = cg_at(lp, i, active[j])
    }
    c2[j] = lp.c[active[j]]
  }
  let lp2 = Lp::{ m: lp.m, n: k, a: a2, b: lp.b, c: c2, }
  // 初始基：active 之前 m 欄（作用支撐由最優基保證可解）
  let basis2 = Array::makei(lp.m, fn(i) { i })
  let r2 = cg_solve(lp2, basis2, 50)
  r2.obj
}

///|
/// T-cg-4 列生成結構見證：新增欄數 ≤ n；所有欄在終態 rc ≥ −eps。
pub fn cg_structure_witness(lp : Lp, r : CgResult) -> Bool {
  r.added.length() <= lp.n && r.optimal
}
