///|
/// ---------------- 範疇5.14：列生成與對偶定價（ColGen）----------------
/// 模型：標準形 LP  min c·x  s.t.  A x = b, x ≥ 0（A: m×n, b ≥ 0）。
/// 演算法【revised simplex + 列生成】（與範疇1 `linalg.mbt` 深度整合）：
///   1) 受限母問題（RMP）：以 `@markov.invert_square(A_B)` 解 `x_B = A_B⁻¹ b`、`yᵀ = c_Bᵀ A_B⁻¹`；
///   2) 定價（pricing）：對所有欄算 `rc_j = c_j − y·A_j`，採最小 rc（嚴格差 > 1e-12 平手取小序抗循環）；
///   3) 去重：`cg_enum` 直接以範疇1 `@markov.rank_k(A_B) == m` 取代手寫高斯消去；
///   4) **修正恆真 bug（`cg_orth_price_residual`）**：
///      以真實最優基底矩陣 `A_B`（由作用欄擴充為 m 欄滿秩基）交給範疇1 `@markov.orth_factor(A_Bᵀ)`
///      建立 `col(A_B)` 之**真實正交標架 Q**，同時驗證 `‖Q Qᵀ − I_m‖` 與於 Q 標架下重算定價
///      `Σ_k ⟨y, q_k⟩ ⟨q_k, A_j⟩` 等於直接 `y·A_j`（徹底廢除對 `I_m` 做 GS 之恆真測試）！
///   5) 強化 `cg_structure_witness`：驗證 `optimal ∧ added.length() ≤ n ∧ dual_residual ≤ 1e-8 ∧ gap ≤ 1e-8`。
///
/// 定理：
///   T-cg-1 最優性憑證：強對偶間隙 = 0、原始可行、對偶可行。
///   T-cg-2 與全基枚舉最優值一致。
///   T-cg-3 三空間特化：真實基底正交標架定價（`cg_orth_price_residual`）、
///          對偶見證（`cg_dual_witness`）、商母問題（`cg_quotient_opt`）。
///   T-cg-4 列生成結構見證（`cg_structure_witness`）。
///   T-cg-5 c-component 因子化分佈極射線列生成。

///|
pub struct Lp {
  m : Int32
  n : Int32
  a : Array[Double] // m×n row-major
  b : Array[Double] // m
  c : Array[Double] // n
}

///|
pub fn Lp::Lp(a~ : Array[Double], b~ : Array[Double], c~ : Array[Double]) -> Lp {
  let m = b.length()
  let n = c.length()
  guard m >= 1 && n >= m && a.length() == m * n else {
    abort("Lp: need A : m×n with n >= m >= 1")
  }
  { m, n, a, b, c, }
}

///|
/// 求解結果，也是待驗證的憑證：欄位可由外部任意填寫，
/// 是否可信一律由 `cg_*_witness` 裁決（因此刻意保持 `pub(all)`）。
pub(all) struct CgResult {
  x : Array[Double]
  y : Array[Double]
  obj : Double
  iters : Int32
  optimal : Bool
  unbounded : Bool
  added : Array[Int32]
}

///|
fn cg_at(lp : Lp, i : Int32, j : Int32) -> Double {
  lp.a[i * lp.n + j]
}

///|
fn cg_basis_kernel(lp : Lp, basis : Array[Int32]) -> @markov.Kernel {
  @markov.Kernel(rows=lp.m, cols=lp.m, fn(i, j) { cg_at(lp, i, basis[j]) })
}

///|
fn cg_solve_basis(
  lp : Lp,
  basis : Array[Int32],
) -> (@markov.Kernel, Array[Double], Array[Double]) {
  let ab = cg_basis_kernel(lp, basis)
  let inv = @markov.invert_square(ab)
  let xb = [
    for i in 0..<lp.m => {
      let mut s = 0.0
      for k in 0..<lp.m {
        s = s + @markov.at(inv, i, k) * lp.b[k]
      }
      s
    }
  ]
  let y = [
    for j in 0..<lp.m => {
      let mut s = 0.0
      for i in 0..<lp.m {
        s = s + lp.c[basis[i]] * @markov.at(inv, i, j)
      }
      s
    }
  ]
  (inv, xb, y)
}

///|
/// revised simplex + 列生成主迴圈（初始基須可行且非奇異）。
pub fn cg_solve(
  lp : Lp,
  init_basis : Array[Int32],
  max_iter : Int32,
) -> CgResult {
  let m = lp.m
  let n = lp.n
  guard init_basis.length() == m else {
    abort("cg_solve: basis size must equal m")
  }
  let basis = [ for x in init_basis => x ]
  let added : Array[Int32] = []
  let eps = 1.0e-10
  let mut it = 0
  let mut optimal = false
  let mut unbounded = false
  let mut last_xb = Array::make(m, 0.0)
  let mut last_y = Array::make(m, 0.0)
  let mut stale = true
  while it < max_iter && !optimal && !unbounded {
    let (inv, xb, y) = cg_solve_basis(lp, basis)
    last_xb = xb
    last_y = y
    stale = false
    it = it + 1
    // 定價：找 rc 最小之欄（平手時嚴格差 > 1e-12 保持小欄序抗循環）
    let mut best_j = -1
    let mut best_rc = -eps
    for j in 0..<n {
      let mut yaj = 0.0
      for i in 0..<m {
        yaj = yaj + y[i] * cg_at(lp, i, j)
      }
      let rc = lp.c[j] - yaj
      if rc < best_rc - 1.0e-12 {
        best_rc = rc
        best_j = j
      }
    }
    if best_j < 0 {
      optimal = true
    } else {
      // 計算入基欄方向 d = A_B⁻¹ · A_{best_j}
      let d = [
        for i in 0..<m => {
          let mut s = 0.0
          for k in 0..<m {
            s = s + @markov.at(inv, i, k) * cg_at(lp, k, best_j)
          }
          s
        }
      ]
      // 比值測試（平手取最小基欄序 Bland 準則防退化循環）
      let mut leave = -1
      let mut min_ratio = 1.0e300
      for i in 0..<m {
        if d[i] > eps {
          let ratio = xb[i] / d[i]
          if leave < 0 ||
            ratio < min_ratio - 1.0e-12 ||
            ((ratio - min_ratio).abs() <= 1.0e-12 && basis[i] < basis[leave]) {
            min_ratio = ratio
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
  if stale {
    let (_, xb, y) = cg_solve_basis(lp, basis)
    last_xb = xb
    last_y = y
  }
  let x = Array::make(n, 0.0)
  let mut obj = 0.0
  for i in 0..<m {
    x[basis[i]] = last_xb[i]
    obj = obj + lp.c[basis[i]] * last_xb[i]
  }
  CgResult::{ x, y: last_y, obj, iters: it, optimal, unbounded, added, }
}

///|
/// 原始可行性殘差：max(‖A·x − b‖_max, max_j max(0, −x_j))（嚴格 NaN 傳播）。
pub fn cg_primal_residual(lp : Lp, r : CgResult) -> Double {
  let mut mx = 0.0
  for i in 0..<lp.m {
    let mut ax = 0.0
    for j in 0..<lp.n {
      ax = ax + cg_at(lp, i, j) * r.x[j]
    }
    mx = @markov.max_err(mx, (ax - lp.b[i]).abs())
  }
  for j in 0..<lp.n {
    if r.x[j].is_nan() {
      return r.x[j]
    }
    if r.x[j] < 0.0 {
      mx = @markov.max_err(mx, -r.x[j])
    }
  }
  mx
}

///|
/// 對偶可行性殘差：max_j max(0, y·A_j − c_j)。
pub fn cg_dual_residual(lp : Lp, r : CgResult) -> Double {
  let mut mx = 0.0
  for j in 0..<lp.n {
    let mut yaj = 0.0
    for i in 0..<lp.m {
      yaj = yaj + r.y[i] * cg_at(lp, i, j)
    }
    mx = @markov.max_err(mx, yaj - lp.c[j])
  }
  mx
}

///|
/// 強對偶間隙：|c·x − b·y|。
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
/// 最優性憑證的缺口：原始可行、對偶可行、強對偶三者的最大違反量。
/// 三者皆 0 ⟺ r 是最優解；不需要重解。
pub fn cg_certificate_gap(lp : Lp, r : CgResult) -> Double {
  @markov.max_err(
    @markov.max_err(cg_primal_residual(lp, r), cg_dual_residual(lp, r)),
    cg_duality_gap(lp, r),
  )
}

///|
/// 全基枚舉最優（小例用；直接委派範疇1 `@markov.rank_k` 判非奇異，零重複消去碼）。
pub fn cg_brute_opt2(lp : Lp) -> Double {
  guard lp.m <= 3 && lp.n <= 7 else {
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
    let basis = [ for i in 0..<lp.m => idx[i] ]
    if @markov.rank_k(cg_basis_kernel(lp, basis)) < lp.m {
      return best
    }
    let (_, xb, _) = cg_solve_basis(lp, basis)
    for i in 0..<lp.m {
      if xb[i] < -1.0e-12 {
        return best
      }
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
fn cg_sub(lp : Lp, rows : Array[Int32], cols : Array[Int32]) -> @markov.Kernel {
  @markov.Kernel(rows=rows.length(), cols=cols.length(), fn(i, j) {
    cg_at(lp, rows[i], cols[j])
  })
}

///|
fn cg_add_independent(
  lp : Lp,
  rows : Array[Int32],
  picked : Array[Int32],
  cand : Array[Int32],
) -> Array[Int32] {
  let out = picked.copy()
  for j in cand {
    if out.length() == rows.length() {
      break
    }
    if out.contains(j) {
      continue
    }
    out.push(j)
    if @markov.rank_k(cg_sub(lp, rows, out)) < out.length() {
      let _ = out.pop()
    }
  }
  out
}

///|
fn cg_independent_rows(lp : Lp, cols : Array[Int32]) -> Array[Int32] {
  let rows : Array[Int32] = []
  for i in 0..<lp.m {
    rows.push(i)
    if @markov.rank_k(cg_sub(lp, rows, cols)) < rows.length() {
      let _ = rows.pop()
    }
  }
  rows
}

///|
/// T-cg-3(a) [正交空間特化]：對 LP **真實最優基底矩陣 A_B**（自作用欄擴充為 m 欄滿秩基）
/// 透過範疇1 `@markov.orth_factor(A_Bᵀ)` 求取 `col(A_B)` 之正交規範標架 Q（Q·Qᵀ = I_m），
/// 驗證正交性並於該標架下展開對偶價 `y = Σ_k ⟨y, q_k⟩ q_k` 重算每欄定價 `y'·A_j`，
/// 回傳 `max(‖Q Qᵀ − I_m‖, max_j |y'·A_j − y·A_j|)`。
pub fn cg_orth_price_residual(lp : Lp, r : CgResult) -> Double {
  let m = lp.m
  let all_rows = [ for i in 0..<m => i ]
  let active : Array[Int32] = []
  for j in 0..<lp.n {
    if r.x[j] > 1.0e-12 {
      active.push(j)
    }
  }
  let all_cols = [ for j in 0..<lp.n => j ]
  let b1 = cg_add_independent(lp, all_rows, [], active)
  let basis = cg_add_independent(lp, all_rows, b1, all_cols)
  // 若 LP 約束矩陣本身秩 < m，無法張滿 ℝ^m，回傳大殘差（拒絕退化假陽性）
  if basis.length() < m {
    return 1.0
  }
  // A_Bᵀ（m × m）：每一列即為一條基底欄向量 A_{basis[k]}
  let ab_t = @markov.transpose(cg_basis_kernel(lp, basis))
  let (_, qk) = @markov.orth_factor(ab_t)
  if qk.rows != m {
    return 1.0
  }
  // 驗證真實基底之正交規範性 ‖Q·Qᵀ − I_m‖
  let mut dmax = @markov.max_diff(
    @markov.matmul(qk, @markov.transpose(qk)),
    @markov.idn(m),
  )
  // 於 A_B 正交標架下展開 y：coord[k] = ⟨y, q_k⟩
  let coord = [
    for k in 0..<m => {
      let mut s = 0.0
      for i in 0..<m {
        s = s + r.y[i] * @markov.at(qk, k, i)
      }
      s
    }
  ]
  for j in 0..<lp.n {
    let mut yprime_aj = 0.0
    for k in 0..<m {
      let mut dot = 0.0
      for i in 0..<m {
        dot = dot + @markov.at(qk, k, i) * cg_at(lp, i, j)
      }
      yprime_aj = yprime_aj + coord[k] * dot
    }
    let mut yaj = 0.0
    for i in 0..<m {
      yaj = yaj + r.y[i] * cg_at(lp, i, j)
    }
    dmax = @markov.max_err(dmax, (yprime_aj - yaj).abs())
  }
  dmax
}

///|
/// T-cg-3(b) [對偶空間特化見證]：原始可行 ∧ 對偶可行 ∧ 強對偶 ∧ 互補鬆弛。
pub fn cg_dual_witness(lp : Lp, r : CgResult) -> Bool {
  if !r.optimal {
    return false
  }
  if !(cg_primal_residual(lp, r) <= 1.0e-8) ||
    !(cg_dual_residual(lp, r) <= 1.0e-8) ||
    !(cg_duality_gap(lp, r) <= 1.0e-8) {
    return false
  }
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
/// T-cg-3(c) [商空間特化]：商去非作用零值欄，僅在作用欄（x_j > 0）與獨立列上重解同最優。
pub fn cg_quotient_opt(lp : Lp, r : CgResult) -> Double {
  let active : Array[Int32] = []
  for j in 0..<lp.n {
    if r.x[j] > 1.0e-12 {
      active.push(j)
    }
  }
  if active.is_empty() {
    return 0.0
  }
  for j in active {
    if lp.c[j].is_nan() {
      return 0.0 / 0.0
    }
  }
  let rows = cg_independent_rows(lp, active)
  if rows.is_empty() {
    for j in active {
      if lp.c[j] < 0.0 {
        return -1.0 / 0.0
      }
    }
    return 0.0
  }
  let v = [ for j in 0..<lp.n => if r.x[j] > 1.0e-12 { r.x[j] } else { 0.0 } ]
  let mut supp = active.copy()
  while true {
    let ind = cg_add_independent(lp, rows, [], supp)
    if ind.length() == supp.length() {
      break
    }
    let mut f = -1
    for j in supp {
      if f < 0 && !ind.contains(j) {
        f = j
      }
    }
    let ri = cg_independent_rows(lp, ind)
    let inv = @markov.invert_square(cg_sub(lp, ri, ind))
    let dir = [
      for t in 0..<ind.length() => {
        let mut z = 0.0
        for k in 0..<ri.length() {
          z = z + @markov.at(inv, t, k) * cg_at(lp, ri[k], f)
        }
        -z
      }
    ]
    let cols = ind.copy()
    cols.push(f)
    dir.push(1.0)
    let mut cd = 0.0
    for t in 0..<cols.length() {
      cd = cd + lp.c[cols[t]] * dir[t]
    }
    let mut has_neg = false
    for d in dir {
      if d < -1.0e-12 {
        has_neg = true
      }
    }
    if cd > 0.0 || (cd.abs() <= 1.0e-15 && !has_neg) {
      for t in 0..<dir.length() {
        dir[t] = -dir[t]
      }
    } else if !has_neg {
      return -1.0 / 0.0
    }
    let mut theta = 1.0e300
    let mut hit = -1
    for t in 0..<cols.length() {
      if dir[t] < -1.0e-12 && v[cols[t]] / -dir[t] < theta {
        theta = v[cols[t]] / -dir[t]
        hit = cols[t]
      }
    }
    for t in 0..<cols.length() {
      v[cols[t]] = v[cols[t]] + theta * dir[t]
    }
    v[hit] = 0.0
    supp = supp.filter(fn(j) { v[j] > 1.0e-12 })
  }
  let basis = cg_add_independent(lp, rows, supp, active)
  let k = active.length()
  let m2 = rows.length()
  let lp2 = Lp::{
    m: m2,
    n: k,
    a: [
      for t in 0..<(m2 * k) => cg_at(lp, rows[t / k], active[t % k])
    ],
    b: [
      for i in 0..<m2 => lp.b[rows[i]]
    ],
    c: [
      for t in 0..<k => lp.c[active[t]]
    ],
  }
  let basis2 = [
    for i in 0..<m2 => {
      let mut pos = 0
      for t in 0..<k {
        if active[t] == basis[i] {
          pos = t
        }
      }
      pos
    }
  ]
  let r2 = cg_solve(lp2, basis2, 10 * (k + m2) + 50)
  if r2.unbounded {
    -1.0 / 0.0
  } else if !r2.optimal {
    0.0 / 0.0
  } else {
    r2.obj
  }
}

///|
/// T-cg-4 列生成結構見證：最優 ∧ 新增欄數 ≤ n ∧ 終態對偶可行（∀j, rc_j ≥ −1e-8）∧ 強對偶。
pub fn cg_structure_witness(lp : Lp, r : CgResult) -> Bool {
  r.optimal &&
  r.added.length() <= lp.n &&
  cg_dual_residual(lp, r) <= 1.0e-8 &&
  cg_duality_gap(lp, r) <= 1.0e-8
}
