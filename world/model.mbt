///|
/// 模型核心（agent 的機率模型 + 反向路徑微積分）。
/// θ ∈ R^17 存於 @markov.Arena 的連續緩衝（跨 tick 持久化）：
///   θ₀ = logit P(R=1)，θ_{1+k} = logit a_k（P(S_k=1|R=0)），θ_{9+k} = logit b_k（P(S_k=1|R=1)）。
/// 結構邊（故障假設）：victim v ← source s，模式 k = 1 複製（v=s）、k = 2 反複製（v=1−s），
///   以 ε = EPS_D 的翻轉機率軟化（保證全支撐、可微）。

///|
const KMAX : Int32 = 8

///|
const DIM : Int32 = 17

///|
const EPS_D : Double = 0.03

///|
const ETA : Double = 0.25

///|
const LAM : Double = 0.1

///|
const TAU_SHEAF : Double = 0.06

///|
const C_PERSIST : Int32 = 3

///|
const COOLDOWN : Int32 = 10

///|
const NG_SETTLE : Double = 0.15

///|
const TAU_ATTR_ADD : Double = 0.15

///|
const TAU_ATTR_REM : Double = 0.25

///|
const TAU_ACE : Double = 0.30

///|
const KCOSTMAX : Int32 = 4

///|
const BUDGET : Double = 1.5

///|
const BETA_AMB : Double = 0.35

///|
const EPS_COLGEN : Double = 0.02

///|
const IPFP_PASSES : Int32 = 8

///|
const WARM : Int32 = 42

///|
fn sigmoid(x : Double) -> Double {
  let xc = if x > 35.0 { 35.0 } else if x < -35.0 { -35.0 } else { x }
  1.0 / (1.0 + @math.exp(-xc))
}

///|
fn ln_safe(x : Double) -> Double {
  if x <= 1.0e-300 {
    -690.0
  } else {
    @math.ln(x) // NaN → NaN
  }
}

///|
/// 讀取 θ（1×DIM 視圖 → 長 DIM 陣列）。
fn theta_read(theta : @markov.Kernel) -> Array[Double] {
  let out = Array::make(DIM, 0.0)
  for i in 0..<DIM {
    out[i] = @markov.at(theta, 0, i)
  }
  out
}

///|
/// 模型參數：(w, a[], b[])。
fn model_params(th : Array[Double]) -> (Double, Array[Double], Array[Double]) {
  let w = sigmoid(th[0])
  let a = Array::make(KMAX, 0.04)
  let b = Array::make(KMAX, 0.80)
  for k in 0..<KMAX {
    a[k] = sigmoid(th[1 + k])
    b[k] = sigmoid(th[9 + k])
  }
  (w, a, b)
}

///|
/// 每 pattern 的 regime 條件似然 l0(y)、l1(y) 與聯合 py(y)（2^n 表）。
/// 自由感測器以 Bern(a_k)/Bern(b_k)；受害者以結構邊 h(v|s)（ε 軟化）。
fn struct_probs(
  th : Array[Double],
  esrc : Array[Int32],
  emode : Array[Int32],
  n : Int32,
) -> (Array[Double], Array[Double], Array[Double]) {
  let (w, a, b) = model_params(th)
  let size = 1 << n
  let l0 = Array::make(size, 0.0)
  let l1 = Array::make(size, 0.0)
  let py = Array::make(size, 0.0)
  for y in 0..<size {
    let mut v0 = 1.0
    let mut v1 = 1.0
    for k in 0..<n {
      let s = esrc[k]
      if s < 0 || s >= n {
        let bit = (y >> k) & 1
        if bit == 1 {
          v0 = v0 * a[k]
          v1 = v1 * b[k]
        } else {
          v0 = v0 * (1.0 - a[k])
          v1 = v1 * (1.0 - b[k])
        }
      }
    }
    for v in 0..<n {
      let s = esrc[v]
      if s >= 0 && s < n {
        let bv = (y >> v) & 1
        let bs = (y >> s) & 1
        let f = if emode[v] == 1 { bs } else { 1 - bs }
        let h = if bv == f { 1.0 - EPS_D } else { EPS_D }
        v0 = v0 * h
        v1 = v1 * h
      }
    }
    l0[y] = v0
    l1[y] = v1
    py[y] = (1.0 - w) * v0 + w * v1
  }
  (py, l0, l1)
}

///|
/// S_k 在 tick 內 DAG 的唯一父節點（節點 0=R、u+1=S_u），與 struct_probs 的
/// 因子分解一致：受害者只以來源為父（給定來源即與 regime 獨立），其餘以 R 為父。
fn world_parent(esrc : Array[Int32], n : Int32, k : Int32) -> Int32 {
  let s = esrc[k]
  if k < n && s >= 0 && s < n {
    s + 1
  } else {
    0
  }
}

///|
/// tick 內 DAG 邊清單（每個感測器一條父邊）。
fn world_dag_edges(esrc : Array[Int32], n : Int32) -> Array[(Int32, Int32)] {
  Array::makei(KMAX, fn(k) { (world_parent(esrc, n, k), k + 1) })
}

///|
/// tangent 連鎖微商：gtab[y][d] = ∂ log p(y) / ∂θ_d（解析式），以及 py、post1。
/// 鏈式法則：∂log p/∂θ₀ = post1 − w；自由感測器 ∂log p/∂ logit = (bit − p)。
fn tangent_table(
  th : Array[Double],
  esrc : Array[Int32],
  emode : Array[Int32],
  n : Int32,
) -> (
  Array[Array[Double]],
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
) {
  let (w, a, b) = model_params(th)
  let size = 1 << n
  let gtab = Array::makei(size, fn(_) { Array::make(DIM, 0.0) })
  let py = Array::make(size, 0.0)
  let post1 = Array::make(size, 0.0)
  let l0 = Array::make(size, 0.0)
  let l1 = Array::make(size, 0.0)
  for y in 0..<size {
    let mut v0 = 1.0
    let mut v1 = 1.0
    for k in 0..<n {
      let s = esrc[k]
      if s < 0 || s >= n {
        let bit = (y >> k) & 1
        if bit == 1 {
          v0 = v0 * a[k]
          v1 = v1 * b[k]
        } else {
          v0 = v0 * (1.0 - a[k])
          v1 = v1 * (1.0 - b[k])
        }
      }
    }
    for v in 0..<n {
      let s = esrc[v]
      if s >= 0 && s < n {
        let bv = (y >> v) & 1
        let bs = (y >> s) & 1
        let f = if emode[v] == 1 { bs } else { 1 - bs }
        let h = if bv == f { 1.0 - EPS_D } else { EPS_D }
        v0 = v0 * h
        v1 = v1 * h
      }
    }
    let mix = (1.0 - w) * v0 + w * v1
    let p = if mix <= 1.0e-300 { 1.0e-300 } else { mix }
    let p1 = w * v1 / p
    py[y] = p
    post1[y] = p1
    l0[y] = v0
    l1[y] = v1
    gtab[y][0] = p1 - w
    for k in 0..<n {
      let s = esrc[k]
      if s < 0 || s >= n {
        let bit = (y >> k) & 1
        gtab[y][1 + k] = (1.0 - p1) * (bit.to_double() - a[k])
        gtab[y][9 + k] = p1 * (bit.to_double() - b[k])
      }
    }
  }
  (gtab, py, post1, l0, l1)
}

///|
/// 自然梯度步：F = Σ_y py(y)·g_y g_yᵀ（Fisher），∇VFE = −Σ_y q(y)·g_y，
/// 解 (F + λI)·d = ∇VFE（@fep.solve_linear），回傳 (d, vfe, grad_norm)。
fn natural_grad_step(
  gtab : Array[Array[Double]],
  py : Array[Double],
  cnt : Array[Double],
  n_total : Double,
) -> (Array[Double], Double) {
  let size = gtab.length()
  let grad = Array::make(DIM, 0.0)
  let fmat = Array::makei(DIM, fn(_) { Array::make(DIM, 0.0) })
  let mut vfe = 0.0
  for y in 0..<size {
    let qy = cnt[y] / n_total
    let gy = gtab[y]
    if qy > 0.0 {
      for d in 0..<DIM {
        grad[d] = grad[d] + qy * gy[d]
      }
      vfe = vfe + qy * -ln_safe(py[y])
    }
    let p = py[y]
    for r in 0..<DIM {
      let gr = gy[r]
      if gr != 0.0 {
        for c in 0..<DIM {
          fmat[r][c] = fmat[r][c] + p * gr * gy[c]
        }
      }
    }
  }
  for d in 0..<DIM {
    fmat[d][d] = fmat[d][d] + LAM
  }
  // ∇VFE = −grad；解 F d = ∇VFE ⇒ 下降方向 d（θ ← θ − η·d）
  let nable = Array::make(DIM, 0.0)
  for d in 0..<DIM {
    nable[d] = -grad[d]
  }
  let d = @fep.solve_linear(fmat, nable)
  (d, vfe)
}

///|
/// sheaf 障礙偵測：把「經驗成對邊際（平滑）」與「模型成對邊際」都當作
/// 覆蓋上的局部截面，交給 @sheaf.ipfp 做最大熵黏合，回傳黏合後的
/// 邊際復原殘差（>0 ⇒ 局部截面不相容 ⇒ 參數微調消解不了）。
fn sheaf_residual(
  py : Array[Double],
  cnt : Array[Double],
  n_total : Double,
  n : Int32,
) -> Double {
  let size = 1 << n
  let dummy = @markov.Kernel::flat(rows=1, cols=1, [1.0])
  let margs : Array[@markov.Kernel] = Array::make(0, dummy)
  let masks : Array[Int32] = []
  for i in 0..<n {
    for j in (i + 1)..<n {
      let mask = (1 << i) | (1 << j)
      let e = Array::make(4, 0.0)
      let m = Array::make(4, 0.0)
      for y in 0..<size {
        let idx = ((y >> i) & 1) + 2 * ((y >> j) & 1)
        e[idx] = e[idx] + cnt[y] / (n_total + 2.0)
        m[idx] = m[idx] + py[y]
      }
      for k in 0..<4 {
        e[k] = e[k] + 0.5 / (n_total + 2.0)
        if m[k] < 1.0e-9 {
          m[k] = 1.0e-9
        }
      }
      margs.push(@markov.Kernel::flat(rows=1, cols=4, e))
      masks.push(mask)
      margs.push(@markov.Kernel::flat(rows=1, cols=4, m))
      masks.push(mask)
    }
  }
  let p = @sheaf.ipfp(margs, masks, n, IPFP_PASSES)
  @sheaf.ipfp_marginal_residual(p, margs, masks)
}

///|
/// 反事實孿生歸因（@markov.twin_joint / cf_query）：
/// 3 節點 BN（0=R、1=src、2=vic），對 cf 側做 do(S_src=x)，
/// 讀 P(S_vic'=1 | E=(S_src=uo, S_vic=vo))，回傳 ACE = P(do=1) − P(do=0)。
/// mode：1 複製、2 反複製、0 無結構邊（ACE 必 ≈ 0，作對照）。
fn twin_ace(
  th : Array[Double],
  src : Int32,
  vic : Int32,
  mode : Int32,
  uo : Int32,
  vo : Int32,
) -> Double {
  let (w, a, b) = model_params(th)
  let dag = @markov.Dag(n=3, [(0, 1), (0, 2), (1, 2)])
  let c0 = @markov.Kernel(rows=1, cols=2, fn(_, col) {
    if col == 1 {
      w
    } else {
      1.0 - w
    }
  })
  let c1 = @markov.Kernel(rows=2, cols=2, fn(row, col) {
    let p = if row == 0 { a[src] } else { b[src] }
    if col == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let c2 = @markov.Kernel(rows=4, cols=2, fn(row, col) {
    let r = row % 2
    let u = (row >> 1) % 2
    let p = if mode == 1 {
      if u == 1 {
        1.0 - EPS_D
      } else {
        EPS_D
      }
    } else if mode == 2 {
      if u == 0 {
        1.0 - EPS_D
      } else {
        EPS_D
      }
    } else if r == 0 {
      a[vic]
    } else {
      b[vic]
    }
    if col == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let cpds = [c0, c1, c2]
  let e_mask = (1 << 1) | (1 << 2)
  let e_val = (uo << 1) | (vo << 2)
  let p1 = @markov.cf_query(dag, cpds, 1 << 1, 1 << 1, 2, e_mask, e_val)
  let p0 = @markov.cf_query(dag, cpds, 1 << 1, 0, 2, e_mask, e_val)
  p1 - p0
}

///|
/// 沿結構邊從 v 可達的節點集合（reachability，用於保持 DAG 無環）。
fn reachable(esrc : Array[Int32], v : Int32, n : Int32) -> Int32 {
  // 反向走：誰的來源鏈上會到 v
  let mut seen = 1 << v
  let mut changed = true
  while changed {
    changed = false
    for k in 0..<n {
      let s = esrc[k]
      if s >= 0 && s < n && ((seen >> s) & 1) == 1 && ((seen >> k) & 1) == 0 {
        seen = seen | (1 << k)
        changed = true
      }
    }
  }
  seen
}

///|
/// 全域似然歸因：對所有 (i<j, mode∈{0 無,1 複製,2 反複製}) 的
/// 單邊假設，回傳使加權對數似然增益最大者 (margin, i, j, mode)。
/// 排除會造成 DAG 有環的假設（反向邊與可達性檢查）。
fn attribution(
  th : Array[Double],
  esrc : Array[Int32],
  emode : Array[Int32],
  cnt : Array[Double],
  n : Int32,
  py_cur : Array[Double],
) -> (Double, Int32, Int32, Int32) {
  let size = 1 << n
  let q = Array::make(size, 0.0)
  let mut s = 0.0
  for y in 0..<size {
    q[y] = cnt[y] + 0.5
    s = s + q[y]
  }
  for y in 0..<size {
    q[y] = q[y] / s
  }
  let mut ll_cur = 0.0
  for y in 0..<size {
    if q[y] > 0.0 {
      ll_cur = ll_cur + q[y] * ln_safe(py_cur[y])
    }
  }
  let mut best = -1.0e300
  let mut bi = 0
  let mut bj = 1
  let mut bmode = 0
  for i in 0..<n {
    for j in (i + 1)..<n {
      let cur = if esrc[j] == i { emode[j] } else { -1 }
      for mode in 0..<=2 {
        // 造成環的候選排除：加 i→j 時，若 j 可沿結構邊達 i（或已有 j→i）⇒ 有環
        let cyc = if mode != 0 && cur != mode {
          esrc[i] == j || ((reachable(esrc, j, n) >> i) & 1) == 1
        } else {
          false
        }
        if !cyc && mode != cur && !(mode == 0 && cur == -1) {
          let es = Array::makei(KMAX, fn(k) { esrc[k] })
          let em = Array::makei(KMAX, fn(k) { emode[k] })
          if mode == 0 {
            es[j] = -1
            em[j] = 0
          } else {
            es[j] = i
            em[j] = mode
          }
          let (pyt, _, _) = struct_probs(th, es, em, n)
          let mut ll = 0.0
          for y in 0..<size {
            if q[y] > 0.0 {
              ll = ll + q[y] * ln_safe(pyt[y])
            }
          }
          let margin = ll - ll_cur
          if margin > best {
            best = margin
            bi = i
            bj = j
            bmode = mode
          }
        }
      }
    }
  }
  (best, bi, bj, bmode)
}
