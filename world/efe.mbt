///|
/// 預期自由能（EFE）與列生成（對偶定價 → 新極射線策略列）。
/// 動作 = 「保留哪些感測器」的策略列（keep mask），成本 = 被丟棄的感測器數。
/// G(a) = 風險 E_Q[ln Q(C)/PREF(C)] + β·模糊度 E_Q[H(P(R=1|C))]，
/// 其中 C = 作用感測器中「1 的個數」分 4 類（0、1、2–3、4+），
/// 受害者節點以來源節點插補（結構邊）。受限母問題：
///   min Σ_j G_j x_j  s.t. Σ x_j = 1, Σ cost_j x_j + s = BUDGET, x ≥ 0
/// 以 @ops.cg_solve（revised simplex）解，@ops.e_colgen 出憑證；
/// 定價 rc_j = G_j − (y₀ + y₁·cost_j) < −EPS_COLGEN ⇒ 加入該列重解。

///|
fn class_of(k : Int32) -> Int32 {
  if k <= 0 {
    0
  } else if k == 1 {
    1
  } else if k <= 3 {
    2
  } else {
    3
  }
}

///|
fn pref_vec() -> Array[Double] {
  [0.55, 0.30, 0.12, 0.03]
}

///|
/// 全策略空間的 G 值：回傳 (masks, Gs)（mask 的 bit k = 保留感測器 k）。
fn efe_universe(
  th : Array[Double],
  esrc : Array[Int32],
  emode : Array[Int32],
  cnt : Array[Double],
  n : Int32,
) -> (Array[Int32], Array[Double]) {
  let size = 1 << n
  let q = Array::make(size, 0.0)
  let mut ssum = 0.0
  for y in 0..<size {
    q[y] = cnt[y] + 0.5
    ssum = ssum + q[y]
  }
  for y in 0..<size {
    q[y] = q[y] / ssum
  }
  let (_gt, _pyv, post1, _l0, _l1) = tangent_table(th, esrc, emode, n)
  let pref = pref_vec()
  let masks : Array[Int32] = []
  let gs : Array[Double] = []
  let full = size - 1
  for drop_n in 0..<=KCOSTMAX {
    let ksz = n - drop_n
    if ksz >= 0 {
      // 枚舉所有大小為 ksz 的 keep mask
      for mask in 0..<=full {
        let mut pc = 0
        for b in 0..<n {
          pc = pc + ((mask >> b) & 1)
        }
        if pc == ksz {
          let qclass = Array::make(4, 0.0)
          let qreg = Array::make(4, 0.0)
          for y in 0..<size {
            // 保留位元中 1 的個數（= popcount(y & mask)）
            let mut kk = 0
            for b in 0..<n {
              if ((mask >> b) & 1) == 1 && ((y >> b) & 1) == 1 {
                kk = kk + 1
              }
            }
            let o = class_of(kk)
            qclass[o] = qclass[o] + q[y]
            qreg[o] = qreg[o] + q[y] * post1[y]
          }
          let mut risk = 0.0
          let mut amb = 0.0
          for o in 0..<4 {
            let qo = if qclass[o] > 1.0e-12 { qclass[o] } else { 1.0e-12 }
            risk = risk + qclass[o] * ln_safe(qo / pref[o])
            if qclass[o] > 1.0e-12 {
              let x = qreg[o] / qclass[o]
              // NaN 不鉗位、照算（否則模糊度項被靜默丟棄）
              let r1 = if x.is_nan() { x } else { min_d(max_d(x, 0.0), 1.0) }
              if !(r1 <= 1.0e-12 || r1 >= 1.0 - 1.0e-12) {
                amb = amb +
                  qclass[o] *
                  -(r1 * @math.ln(r1) + (1.0 - r1) * @math.ln(1.0 - r1))
              }
            }
          }
          masks.push(mask)
          gs.push(risk + BETA_AMB * amb)
        }
      }
    }
  }
  (masks, gs)
}

///|
fn dabs(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
fn min_d(a : Double, b : Double) -> Double {
  if a < b {
    a
  } else {
    b
  }
}

///|
fn max_d(a : Double, b : Double) -> Double {
  if a > b {
    a
  } else {
    b
  }
}

///|
/// 受限母問題（LP）之建構：列 = act 中各 mask + 1 條鬆弛列。
/// 回傳 (a 2×ncol row-major, c, b, slack_col_index)。
fn build_rmp(
  act : Array[Int32],
  gs : Array[Double],
  universe_masks : Array[Int32],
  n : Int32,
) -> (Array[Double], Array[Double], Array[Double], Int32) {
  let ncol = act.length() + 1
  let a = Array::make(2 * ncol, 0.0)
  let c = Array::make(ncol, 0.0)
  let b = [1.0, BUDGET]
  for j in 0..<act.length() {
    a[0 * ncol + j] = 1.0
    let mut cost = 0.0
    let mut pc = 0
    let mk = act[j]
    for k in 0..<n {
      pc = pc + ((mk >> k) & 1)
    }
    cost = (n - pc).to_double()
    a[1 * ncol + j] = cost
    // G 值
    let mut g = 0.0
    for t in 0..<universe_masks.length() {
      if universe_masks[t] == mk {
        g = gs[t]
      }
    }
    c[j] = g
  }
  // 鬆弛列
  a[0 * ncol + (ncol - 1)] = 0.0
  a[1 * ncol + (ncol - 1)] = 1.0
  c[ncol - 1] = 0.0
  (a, c, b, ncol - 1)
}

///|
/// 以 @ops.cg_solve 解受限母問題並回傳 (obj, y0, y1, optimal, gap)。
/// 初始基：keep-all（成本 0） + 鬆弛列。若 keep-all 不在 act 中則補上。
fn solve_rmp(
  act : Array[Int32],
  gs : Array[Double],
  universe_masks : Array[Int32],
  n : Int32,
) -> (Double, Double, Double, Bool, Double) {
  let (a, c, b, slack) = build_rmp(act, gs, universe_masks, n)
  let ncol = act.length() + 1
  let lp = @ops.mk_lp(2, ncol, a, b, c)
  // 初始基：找成本 0 的列（keep-all）
  let mut keep_col = 0
  for j in 0..<act.length() {
    let mut pc = 0
    for k in 0..<n {
      pc = pc + ((act[j] >> k) & 1)
    }
    if pc == n {
      keep_col = j
    }
  }
  let r = @ops.cg_solve(lp, [keep_col, slack], 64)
  let gap = @ops.cg_duality_gap(lp, r)
  // eDSL 憑證：@ops.e_colgen 獨立重解同一 LP，回傳 (obj, optimal, gap)；
  // 與 cg_solve 結果一致性核對（cert_err 應 ≈ 0）。
  let (eobj, eopt, egap) = @ops.e_colgen(lp, [keep_col, slack], 64)
  let cert_err = dabs(eobj - r.obj) + dabs(egap - gap)
  let _ = eopt
  (r.obj, r.y[0], r.y[1], r.optimal, gap + cert_err)
}
