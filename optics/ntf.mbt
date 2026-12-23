///|
using @markov {
  type Kernel,
  at,
  matmul,
  max_diff,
  orth_factor,
  subkernel,
  transpose,
}

///|
/// ================================================================
/// 神經張量融合層（Neural Tensor Fusion Layer, NTF）
/// ---------------------------------------------------------------
/// 定位：本層**屬於既有五範疇的範疇1（馬可夫範疇核心張量）**，不另開新範疇。
/// 它新增的是一條「學習 → 儲存」通道：
///     自由能最小化在低維譜上快速高效學習（收縮、補全）
///       → 奇異值自動補全後正交投影（orthogonal projection）
///       → 落到 bond 受限張量網絡（neural tensor）作為長期儲存。
/// 動機：自由能單獨學習必然容量不足（譜收縮，Σσ* ≤ Σa）；而張量儲存容量
/// 受 bond 維度限制。兩者互補：以自由能縮短學習時間與算力，以正交投影
/// 保住容量（投影後模態能量精確守恆），並以 δ-截斷給出「恰當的張量網絡
/// 維度」。
///
/// 計算機抽象導出的定理（證明與討論見 docs/theory.md §NTF）：
///   T-ntf-1【自由能譜駐點】
///     譜泛函 F(σ) = ½ Σ_i (σ_i − a_i)² + λ Σ_i ln(σ_i + ε)，
///     其駐點有閉式解 σ_i* = ½[(a_i − ε) + √((a_i + ε)² − 4λ)]；
///     λ = 0 ⇒ σ* = a（無收縮）；dσ*/dλ < 0（嚴格單調）；
///     判別式 ≤ 0 ⇒ 該模態湮滅（σ* = 0）。
///   T-ntf-2【奇異值自動補全】
///     未達門檻 τ 之模態視為「未觀測」，以容量先驗 σ̄（已觀測譜均值）代入
///     a_i ⇒ 補上 σ*_i > 0；補全張量 K̂ = Σ σ*_i u_i v_iᵀ 之前 r 分量等於
///     K（殘差 0），而 ‖K̂‖² − ‖K‖² > 0（容量被補回）。
///   T-ntf-3【正交投影儲存】
///     P = QᵀQ（Q 行正交）滿足 P² = P、Pᵀ = P 與 ⟨K − PK, PK⟩ = 0；
///     rank(K) ≤ Q.rows ⇒ ‖PK − K‖ = 0（無損儲存）。
///   T-ntf-4【容量恢復】自由能階段（λ > 0）容量比 ρ_F < 1（缺口 > 0）；
///     經投影儲存後 ρ_P = ‖PK‖²/‖K‖² = 1（缺口歸零）。
///   T-ntf-5【張量網絡維度】展開秩引理：d 模態張量之第 k 展開秩即 bond
///     下界；δ-截斷取最小 r 使尾譜能量 ≤ δ·總能量。參數量
///     Σ_k r_{k−1} n_k r_k < Π_k n_k（嚴格節省）。
///   T-ntf-6【對偶空間伴隨步】正交投影自伴：⟨PE, E⟩ = ‖PE‖²；
///     最優步長 η* = ⟨PE, E⟩/‖PE‖² 使殘差嚴格下降，
///     且 E ∈ range(P) ⇔ 一步歸零。
///   T-ntf-7【商空間壓縮】rank-r 截斷滿足 Eckart–Young 精確式
///     ‖K − K_r‖²_F = Σ_{i>r} σ_i²；K ↦ K_r 即商映射 X ↠ X/ker 之代表。
///   T-ntf-8【三演算法同構】正交 A1／對偶 A2／商 A3 三路徑對同一 rank-r
///     目標之重建殘差一致（差 < 1e-12）。
///   T-ntf-9【底層等值】V128 f64x2 FMA 內積與純量參考實作殘差 < 1e-12
///     （相對），且分塊融合投影與 naive 投影等值。
///
/// 三種空間 → 三種演算法（計算機抽象：定理的正交／對偶／商特化）：
///   A1 正交空間 orth_store —— 修正 Gram–Schmidt + 投影儲存（ntf_project_store）
///   A2 對偶空間 dual_step  —— 伴隨回投 + 最優步長（ntf_dual_step）
///   A3 商空間   quot_compress —— 譜截斷 = 商化（ntf_quot_compress）

///|
/// ---------- 0. 數值原語 ----------
/// Frobenius 平方範數 ‖K‖²_F = Σ_ij K_ij²。
pub fn fro2(k : Kernel) -> Double {
  let mut s = 0.0
  for i in 0..<k.rows {
    for j in 0..<k.cols {
      let v = at(k, i, j)
      s = s + v * v
    }
  }
  s
}

///|
/// 歐氏內積 ⟨x, y⟩ = Σ_i x_i·y_i（等長前提；測試與定理殘差用）。
pub fn dot_v(x : Array[Double], y : Array[Double]) -> Double {
  if x.length() != y.length() {
    abort("dot_v: length mismatch")
  }
  let mut s = 0.0
  for i in 0..<x.length() {
    s = s + x[i] * y[i]
  }
  s
}

///|
/// 兩矩陣之元素內積 ⟨A, B⟩ = Σ_ij A_ij·B_ij（形狀須相同）。
pub fn inner_m(a : Kernel, b : Kernel) -> Double {
  if a.rows != b.rows || a.cols != b.cols {
    abort("inner_m: shape mismatch")
  }
  let mut s = 0.0
  for i in 0..<a.rows {
    for j in 0..<a.cols {
      s = s + at(a, i, j) * at(b, i, j)
    }
  }
  s
}

///|
/// ---------- 1. 譜分解（對稱 Jacobi 旋轉 + 譜排序） ----------
/// 對稱矩陣 Jacobi 旋轉特徵分解：回傳（特徵值、V；V 之第 i 欄為第 i 個
/// 特徵向量）。以相對收斂判據 off ≤ tol·Σ|a_jj| 停止（與整體縮放無關）。
fn jacobi_sym(a0 : Kernel, sweeps : Int32) -> (Array[Double], Kernel) {
  let n = a0.rows
  if a0.cols != n || n < 1 {
    abort("jacobi_sym: need square nonempty matrix")
  }
  let a = Array::makei(n * n, fn(t) { at(a0, t / n, t % n) })
  let v = Array::makei(n * n, fn(t) { if t / n == t % n { 1.0 } else { 0.0 } })
  for _sw in 0..<sweeps {
    let mut off = 0.0
    let mut diag = 0.0
    for p in 0..<n {
      diag = diag + a[p * n + p].abs()
      for q in (p + 1)..<n {
        off = off + a[p * n + q] * a[p * n + q]
      }
    }
    if off.sqrt() <= 1.0e-15 * diag {
      break
    }
    for p in 0..<(n - 1) {
      for q in (p + 1)..<n {
        let apq = a[p * n + q]
        if apq.abs() > 0.0 {
          let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq)
          let sgn = if theta >= 0.0 { 1.0 } else { -1.0 }
          let t = sgn / (theta.abs() + (theta * theta + 1.0).sqrt())
          let c = 1.0 / (t * t + 1.0).sqrt()
          let s = t * c
          for k in 0..<n {
            let akp = a[k * n + p]
            let akq = a[k * n + q]
            a[k * n + p] = c * akp - s * akq
            a[k * n + q] = s * akp + c * akq
          }
          for k in 0..<n {
            let apk = a[p * n + k]
            let aqk = a[q * n + k]
            a[p * n + k] = c * apk - s * aqk
            a[q * n + k] = s * apk + c * aqk
          }
          for k in 0..<n {
            let vkp = v[k * n + p]
            let vkq = v[k * n + q]
            v[k * n + p] = c * vkp - s * vkq
            v[k * n + q] = s * vkp + c * vkq
          }
        }
      }
    }
  }
  (
    Array::makei(n, fn(i) { a[i * n + i] }),
    @markov.Kernel::flat(rows=n, cols=n, v),
  )
}

///|
/// 譜（奇異值分解）之緊緻載體：K = U·diag(s)·Vᵀ，
/// u : rows×k（欄為左奇異向量）、vt : k×cols（列為右奇異向量）、
/// s 已降冪排序。
pub struct Spectrum {
  s : Array[Double]
  u : Kernel
  vt : Kernel
}

///|
/// 小矩陣 SVD（經 K·Kᵀ 之 Jacobi 譜分解；k = min(rows, cols)）。
/// σ_i = √max(λ_i, 0)，v_i = Kᵀu_i/σ_i。
/// 零模態（σ_i ≤ 1e-12·σ_max）之右向量以標準基經 Gram–Schmidt 補全為正交補方向——
/// 這正是 T-ntf-2「自動補上奇異值」所需之載體：補上的譜值落在 K 之正交
/// 補空間，故不擾動已觀測分量而只增加儲存容量。
pub fn svd_small(k : Kernel, sweeps : Int32) -> Spectrum {
  let m = k.rows
  let n = k.cols
  let kk = if m < n { m } else { n }
  let b = matmul(k, transpose(k))
  let (d0, v0) = jacobi_sym(b, sweeps)
  // 依特徵值降冪排序（選擇排序；k 小）
  let order = Array::makei(m, fn(i) { i })
  for i in 0..<(m - 1) {
    let mut best = i
    for j in (i + 1)..<m {
      if d0[order[j]] > d0[order[best]] {
        best = j
      }
    }
    if best != i {
      let t = order[i]
      order[i] = order[best]
      order[best] = t
    }
  }
  let u = @markov.Kernel(rows=m, cols=kk, fn(i, j) { at(v0, i, order[j]) })
  // σ_j 直接由 ‖Kᵀu_j‖ 量測（而非 √特徵值）：對近零模態避免 √ 放大捨入誤差
  let s = Array::makei(kk, fn(j) {
    let mut acc = 0.0
    for c in 0..<n {
      let mut w = 0.0
      for i in 0..<m {
        w = w + at(k, i, c) * at(u, i, j)
      }
      acc = acc + w * w
    }
    acc.sqrt()
  })
  // 右向量：已觀測模態取 Kᵀu_j/σ_j 並對前面模態再正交化（相對 σ_max 極小者
  // 之 Kᵀu_j 多為捨入雜訊，正交化後塌縮即視為零模態）；零模態稍後補全
  let mut smax = 0.0
  for x in s {
    if x > smax || x.is_nan() {
      smax = x
    }
  }
  let tol = 1.0e-12 * smax
  let vt = Array::make(kk * n, 0.0)
  let live = Array::make(kk, false)
  for j in 0..<kk {
    if s[j] > tol {
      let v = Array::makei(n, fn(c) {
        let mut acc = 0.0
        for i in 0..<m {
          acc = acc + at(k, i, c) * at(u, i, j)
        }
        acc / s[j]
      })
      for t in 0..<j {
        if live[t] {
          let mut d = 0.0
          for c in 0..<n {
            d = d + v[c] * vt[t * n + c]
          }
          for c in 0..<n {
            v[c] = v[c] - d * vt[t * n + c]
          }
        }
      }
      let mut nrm = 0.0
      for c in 0..<n {
        nrm = nrm + v[c] * v[c]
      }
      nrm = nrm.sqrt()
      if nrm > 0.5 || nrm.is_nan() {
        for c in 0..<n {
          vt[j * n + c] = v[c] / nrm
        }
        live[j] = true
      }
    }
  }
  // 正交補方向補全（對每個空列，取第一個可正交化之標準基向量）
  for j in 0..<kk {
    if !live[j] {
      let mut done = false
      let mut cand = 0
      while !done && cand < n {
        let v = Array::make(n, 0.0)
        v[cand] = 1.0
        for _pass in 0..<2 {
          for t in 0..<kk {
            // 對全部已定向量正交（含後面之已觀測模態）
            let mut d = 0.0
            for c in 0..<n {
              d = d + v[c] * vt[t * n + c]
            }
            for c in 0..<n {
              v[c] = v[c] - d * vt[t * n + c]
            }
          }
        }
        let mut nrm = 0.0
        for c in 0..<n {
          nrm = nrm + v[c] * v[c]
        }
        nrm = nrm.sqrt()
        if nrm > 1.0e-8 {
          for c in 0..<n {
            vt[j * n + c] = v[c] / nrm
          }
          done = true
        } else {
          cand = cand + 1
        }
      }
      if !done {
        // 不變量：k ≤ min(rows, cols)，標準基必可補出正交方向；失敗即中止，
        // 不可靜默留零列（那會破壞 vt 之行正交性，污染後續所有幾何量）
        abort("svd_small: right-vector completion failed")
      }
    }
  }
  Spectrum::{ s, u, vt: @markov.Kernel::flat(rows=kk, cols=n, vt), }
}

///|
/// 譜重建：Σ_i s_i·u_i v_iᵀ（僅取前 r 個模態；r ≤ min(rows, cols)）。
pub fn spectrum_rebuild(
  sp : Spectrum,
  r : Int32,
  rows : Int32,
  cols : Int32,
) -> Kernel {
  let rr = if r < 0 { 0 } else if r > sp.s.length() { sp.s.length() } else { r }
  @markov.Kernel(rows~, cols~, fn(i, c) {
    let mut acc = 0.0
    for t in 0..<rr {
      acc = acc + sp.s[t] * at(sp.u, i, t) * at(sp.vt, t, c)
    }
    acc
  })
}

///|
/// ---------- 2. 自由能譜學習（T-ntf-1／T-ntf-2） ----------
/// T-ntf-1 自由能譜駐點：F(σ) = ½(σ − a)² + λ·ln(σ + ε) 之駐點閉式解。
/// 由 (σ − a)(σ + ε) + λ = 0 取正根：
///     σ* = ½[(a − ε) + √((a + ε)² − 4λ)]，
/// 判別式 ≤ 0（λ > (a + ε)²/4）時模態湮滅，回傳 0。
pub fn fe_stationary(a : Double, lambda : Double, eps : Double) -> Double {
  if eps <= 0.0 {
    abort("fe_stationary: eps must be > 0")
  }
  if lambda < 0.0 {
    abort("fe_stationary: lambda must be >= 0")
  }
  let disc = (a + eps) * (a + eps) - 4.0 * lambda
  if disc <= 0.0 {
    0.0
  } else {
    let r = 0.5 * (a - eps + disc.sqrt())
    if r > 0.0 {
      r
    } else {
      0.0
    }
  }
}

///|
/// T-ntf-1 駐點殘差 |σ² + (ε − a)σ + λ − aε|（0 ⇔ 駐點方程成立）。
pub fn fe_stationary_residual(
  a : Double,
  lambda : Double,
  eps : Double,
) -> Double {
  let disc = (a + eps) * (a + eps) - 4.0 * lambda
  if disc <= 0.0 {
    // 湮滅分支：無正駐點（邊界解 s = 0 由 T-ntf-1 之 KKT 條件刻畫，殘差定義為 0）
    0.0
  } else {
    // 有正駐點時，夾邊（s 截為 0）會留下非零 KKT 缺口——不得靜默歸零
    let root = 0.5 * (a - eps + disc.sqrt())
    let s = if root > 0.0 { root } else { 0.0 }
    (s * s + (eps - a) * s + lambda - a * eps).abs()
  }
}

///|
/// 譜泛函值 F(σ) = ½ Σ (σ_i − a_i)² + λ Σ ln(σ_i + ε)。
pub fn fe_value(
  sigma : Array[Double],
  a : Array[Double],
  lambda : Double,
  eps : Double,
) -> Double {
  if sigma.length() != a.length() {
    abort("fe_value: length mismatch")
  }
  let mut s = 0.0
  for i in 0..<sigma.length() {
    let d = sigma[i] - a[i]
    s = s + 0.5 * d * d + lambda * @math.ln(sigma[i] + eps)
  }
  s
}

///|
/// T-ntf-2 奇異值自動補全（譜層）：未觀測模態（seen = false）以容量先驗
/// prior_i 代入，其餘用觀測譜 obs_i；再逐模態套自由能駐點。
pub fn fe_fill_spectrum(
  obs : Array[Double],
  seen : Array[Bool],
  prior : Array[Double],
  lambda : Double,
  eps : Double,
) -> Array[Double] {
  let n = obs.length()
  if seen.length() != n || prior.length() != n {
    abort("fe_fill_spectrum: length mismatch")
  }
  Array::makei(n, fn(i) {
    fe_stationary(if seen[i] { obs[i] } else { prior[i] }, lambda, eps)
  })
}

///|
/// ---------- 3. 神經張量融合層（儲存與讀出） ----------
/// 融合層句柄：張量維度 dims、TT bond 維度 bonds、左／右正交基、
/// 融合譜 sigma 與自由能溫度 lambda。儲存量 = Σ_i (rows + cols + 1)·r。
pub struct NtfLayer {
  dims : Array[Int32] // 模態維度（2 模態：(rows, cols)）
  bonds : Array[Int32] // TT bond 維度（長度 = dims.length − 1）
  u : Kernel // rows×r 左正交基（T-ntf-3：行正交）
  q : Kernel // r×cols 右正交基（行正交，P = qᵀq）
  sigma : Array[Double] // 融合譜（長度 r）
  lambda : Double // 自由能溫度
}

///|
/// 張量網絡參數量（TT 計數）：Σ_k r_{k−1}·n_k·r_k（邊界 r_0 = r_d = 1）。
pub fn tt_param_count(dims : Array[Int32], bonds : Array[Int32]) -> Int32 {
  let d = dims.length()
  if bonds.length() != d - 1 {
    abort("tt_param_count: bonds length must be dims length - 1")
  }
  let mut total = 0
  for k in 0..<d {
    let rl = if k == 0 { 1 } else { bonds[k - 1] }
    let rr = if k == d - 1 { 1 } else { bonds[k] }
    total = total + rl * dims[k] * rr
  }
  total
}

///|
/// 稠密張量參數量 Π_k n_k。
pub fn dense_param_count(dims : Array[Int32]) -> Int32 {
  let mut p = 1
  for d in dims {
    p = p * d
  }
  p
}

///|
/// T-ntf-5 恰當維度選擇：δ-截斷——取最小 r 使尾譜能量 Σ_{i≥r} σ_i² ≤ δ·Σσ²。
/// r ≥ 1（至少保留主模態）；δ = 0 ⇒ r = 數值秩。
pub fn bond_choose(sigma : Array[Double], delta : Double) -> Int32 {
  if delta < 0.0 {
    abort("bond_choose: delta must be >= 0")
  }
  let n = sigma.length()
  // 尾能量以後綴和直接累加：不由總能量逐項扣減，否則消去誤差使零尾不歸零
  let tail = Array::make(n + 1, 0.0)
  for i in 0..<n {
    let j = n - 1 - i
    tail[j] = tail[j + 1] + sigma[j] * sigma[j]
  }
  let total = tail[0]
  if total <= 0.0 {
    return 1
  }
  // 相對能量 1e-24（即 σ ≤ 1e-12·σ_max）以下屬捨入雜訊，δ = 0 時仍視為零
  let bound = (if delta > 1.0e-24 { delta } else { 1.0e-24 }) * total
  let mut r = 1
  while r < n && !(tail[r] <= bound) {
    r = r + 1
  }
  r
}

///|
/// T-ntf-5 δ-截斷之尾譜能量比（殘差語意：(Σ_{i≥r} σ_i²)/Σσ² ≤ δ）。
pub fn bond_tail_ratio(sigma : Array[Double], r : Int32) -> Double {
  let mut total = 0.0
  let mut tail = 0.0
  for i in 0..<sigma.length() {
    let e = sigma[i] * sigma[i]
    total = total + e
    if i >= r {
      tail = tail + e
    }
  }
  if total <= 0.0 {
    0.0
  } else {
    tail / total
  }
}

///|
/// 譜前處理（單一真實來源）：觀測判定 → 容量先驗補全 → 自由能收縮。
/// 回傳長度 = min(rows, cols) 之融合譜 σ*（未截斷）。
/// tau：觀測門檻（σ_i ≤ tau 視為未觀測，以已觀測譜均值 σ̄ 補全）；
///       tau < 0 停用補全（純自由能學習模式）。
pub fn ntf_spectrum_prime(
  sp : Spectrum,
  lambda : Double,
  eps : Double,
  tau : Double,
) -> Array[Double] {
  let n = sp.s.length()
  let seen = Array::makei(n, fn(i) {
    if tau < 0.0 {
      true
    } else {
      sp.s[i] > tau
    }
  })
  let mut obs_sum = 0.0
  let mut obs_cnt = 0
  for i in 0..<n {
    if seen[i] {
      obs_sum = obs_sum + sp.s[i]
      obs_cnt = obs_cnt + 1
    }
  }
  let prior_val = if obs_cnt > 0 { obs_sum / obs_cnt.to_double() } else { 1.0 }
  let prior = Array::make(n, prior_val)
  fe_fill_spectrum(sp.s, seen, prior, lambda, eps)
}

///|
/// 融合（fuse）：譜分解 → 奇異值自動補全（T-ntf-2）→ 自由能收縮（T-ntf-1）
/// → δ-截斷定 bond（T-ntf-5）→ 正交基儲存（T-ntf-3）。
/// tau：觀測門檻（σ_i ≤ tau 視為未觀測模態，以容量先驗補全）；
///      tau < 0 表示**停用補全**（純自由能學習模式，供容量對照）；
/// delta：尾能量容許比（δ-截斷）。
pub fn ntf_fuse(
  k : Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
  delta : Double,
) -> NtfLayer {
  let rows = k.rows
  let cols = k.cols
  let sp = svd_small(k, 64)
  let sigma = ntf_spectrum_prime(sp, lambda, eps, tau)
  let r = bond_choose(sigma, delta)
  NtfLayer::{
    dims: [rows, cols],
    bonds: [r],
    u: subkernel(sp.u, 0, 0, rows, r),
    q: subkernel(sp.vt, 0, 0, r, cols),
    sigma: Array::makei(r, fn(i) { sigma[i] }),
    lambda,
  }
}

///|
/// 讀出（read）：K̂ = U_r·diag(σ*)·V_rᵀ —— 融合層之張量重建。
pub fn ntf_read(layer : NtfLayer) -> Kernel {
  let r = layer.sigma.length()
  let rows = layer.dims[0]
  let cols = layer.dims[1]
  @markov.Kernel(rows~, cols~, fn(i, c) {
    let mut acc = 0.0
    for t in 0..<r {
      acc = acc + layer.sigma[t] * at(layer.u, i, t) * at(layer.q, t, c)
    }
    acc
  })
}

///|
/// 融合層參數量（TT 計數：rows·r + r·cols + r 個譜值）。
pub fn ntf_layer_params(layer : NtfLayer) -> Int32 {
  tt_param_count(layer.dims, layer.bonds) + layer.bonds[0]
}

///|
/// T-ntf-3 正交投影儲存：P = QᵀQ，儲存值 store = K·P。
/// 回傳 (store, q)；q 為 r×cols 行正交基。
pub fn ntf_project_store(k : Kernel, r : Int32) -> (Kernel, Kernel) {
  let (_, q) = orth_factor(k)
  let rr = if r < q.rows { r } else { q.rows }
  let qs = subkernel(q, 0, 0, rr, q.cols)
  (matmul(matmul(k, transpose(qs)), qs), qs)
}

///|
/// T-ntf-3 投影子殘差 max(‖P² − P‖, ‖Pᵀ − P‖)，P = qᵀq。
pub fn projector_residual(q : Kernel) -> Double {
  let p = matmul(transpose(q), q)
  let a = max_diff(matmul(p, p), p)
  let b = max_diff(transpose(p), p)
  if a > b {
    a
  } else {
    b
  }
}

///|
/// T-ntf-3 殘差正交性：|⟨K − PK, PK⟩| / max(1, ‖K‖²)（0 ⇔ 殘差 ⊥ 投影）。
pub fn orthogonality_residual(k : Kernel, q : Kernel) -> Double {
  let p = matmul(transpose(q), q)
  let pk = matmul(k, p)
  let resid = @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    at(k, i, j) - at(pk, i, j)
  })
  let ip = inner_m(resid, pk).abs()
  let den = if fro2(k) > 1.0 { fro2(k) } else { 1.0 }
  ip / den
}

///|
/// T-ntf-3 無損儲存殘差：rank(K) ≤ q.rows 時 ‖PK − K‖ = 0。
pub fn storage_residual(k : Kernel, q : Kernel) -> Double {
  let p = matmul(transpose(q), q)
  max_diff(matmul(k, p), k)
}

///|
/// 自由能收縮儲存（學習階段之唯一實作）：以駐點譜 σ*(λ) 重建張量，
/// 回傳 (收縮張量、能量比 ρ = Σσ*²/Σσ²)。λ = 0 時 ρ = 1（無損）。
/// 範疇2 之透鏡 put、範疇3 之容量對照皆委派此函式（避免多份實作漂移）。
pub fn ntf_fe_store(
  k : Kernel,
  lambda : Double,
  eps : Double,
) -> (Kernel, Double) {
  let sp = svd_small(k, 64)
  let n = sp.s.length()
  let star = Array::makei(n, fn(i) { fe_stationary(sp.s[i], lambda, eps) })
  let shrunk = Spectrum::{ s: star, u: sp.u, vt: sp.vt, }
  let out = spectrum_rebuild(shrunk, n, k.rows, k.cols)
  let mut num = 0.0
  for x in star {
    num = num + x * x
  }
  let den = fro2(k)
  (out, if den <= 0.0 { 1.0 } else { num / den })
}

///|
/// ---------- 4. 容量（T-ntf-4） ----------
/// 容量比 ρ(X) = ‖X‖²/‖K‖²：自由能階段 ρ_F < 1（缺口 > 0），
/// 投影儲存後 ρ_P = 1（缺口歸零）。
pub fn capacity_ratio(k : Kernel, approx : Kernel) -> Double {
  let d = fro2(k)
  if d <= 0.0 {
    1.0
  } else {
    fro2(approx) / d
  }
}

///|
/// T-ntf-4 容量缺口 κ = max(0, 1 − ρ)。自由能單獨學習 κ > 0；投影儲存 κ = 0。
pub fn capacity_deficit(k : Kernel, approx : Kernel) -> Double {
  let kappa = 1.0 - capacity_ratio(k, approx)
  if kappa > 0.0 {
    kappa
  } else {
    0.0
  }
}

///|
/// ---------- 5. 三演算法（正交 A1／對偶 A2／商 A3） ----------
/// A1【正交空間】投影儲存演算法：正交基 + 極小範數投影。
/// 回傳 (儲存張量、保留模態數 r)：以修正 Gram–Schmidt 建基，投影至 r 維。
pub fn ntf_orth_store(k : Kernel, r : Int32) -> (Kernel, Int32) {
  let (store, q) = ntf_project_store(k, r)
  (store, q.rows)
}

///|
/// A2【對偶空間】伴隨回投與最優步長：
///   E = K − T（對偶空間中的誤差泛函梯度）、PE = P·E、
///   η* = ⟨PE, E⟩/‖PE‖²（Cauchy–Schwarz 最小化 ‖E − ηPE‖²），T' = T + η*·PE。
/// 回傳 (更新後 T、更新前誤差範數、更新後誤差範數)。
pub fn ntf_dual_step(
  k : Kernel,
  t : Kernel,
  q : Kernel,
) -> (Kernel, Double, Double) {
  if k.rows != t.rows || k.cols != t.cols {
    abort("ntf_dual_step: shape mismatch")
  }
  let p = matmul(transpose(q), q)
  let e = @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    at(k, i, j) - at(t, i, j)
  })
  let pe = matmul(e, p)
  let num = inner_m(pe, e)
  let den = fro2(pe)
  let eta = if den <= 1.0e-300 { 0.0 } else { num / den }
  let t2 = @markov.Kernel(rows=t.rows, cols=t.cols, fn(i, j) {
    at(t, i, j) + eta * at(pe, i, j)
  })
  let e2 = @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    at(k, i, j) - at(t2, i, j)
  })
  (t2, fro2(e).sqrt(), fro2(e2).sqrt())
}

///|
/// T-ntf-6 伴隨配對恆等式殘差 |⟨PE, E⟩ − ‖PE‖²| / max(1, ‖PE‖²)。
pub fn dual_pairing_residual_n(e : Kernel, q : Kernel) -> Double {
  if e.cols != q.cols {
    abort("dual_pairing_residual_n: E must be rows×cols with q: r×cols")
  }
  let p = matmul(transpose(q), q)
  let pe = matmul(e, p)
  let a = inner_m(pe, e)
  let b = fro2(pe)
  let den = if b > 1.0 { b } else { 1.0 }
  (a - b).abs() / den
}

///|
/// T-ntf-6 最優步長：η* = ⟨PE, E⟩/‖PE‖²（‖PE‖ = 0 時定義為 0）。
pub fn dual_optimal_eta(e : Kernel, q : Kernel) -> Double {
  let p = matmul(transpose(q), q)
  let pe = matmul(e, p)
  let den = fro2(pe)
  if den <= 1.0e-300 {
    0.0
  } else {
    inner_m(pe, e) / den
  }
}

///|
/// A3【商空間】譜截斷 = 商化：K ↦ K_r（丟棄核之補空間），
/// 回傳 (K_r、丟棄能量 ‖K − K_r‖²)。
pub fn ntf_quot_compress(k : Kernel, r : Int32) -> (Kernel, Double) {
  let sp = svd_small(k, 64)
  let kr = spectrum_rebuild(sp, r, k.rows, k.cols)
  let d = @markov.Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    at(k, i, j) - at(kr, i, j)
  })
  (kr, fro2(d))
}

///|
/// T-ntf-7 Eckart–Young 殘差：|‖K − K_r‖² − Σ_{i≥r} σ_i²| / max(1, ‖K‖²)。
pub fn eckart_young_residual(k : Kernel, r : Int32) -> Double {
  let sp = svd_small(k, 64)
  let (_, discarded) = ntf_quot_compress(k, r)
  let mut tail = 0.0
  for i in 0..<sp.s.length() {
    if i >= r {
      tail = tail + sp.s[i] * sp.s[i]
    }
  }
  let den = if fro2(k) > 1.0 { fro2(k) } else { 1.0 }
  (discarded - tail).abs() / den
}

///|
/// T-ntf-8 三演算法同構殘差：對同一 rank-r 目標 K_r，
/// max(‖A1 − K_r‖, ‖A2 − K_r‖, ‖A3 − K_r‖)（前綴重建殘差，0 ⇔ 三者一致）。
pub fn ntf_algo_agreement_residual(k : Kernel, r : Int32) -> Double {
  let (kr, _) = ntf_quot_compress(k, r)
  let (a1, _) = ntf_orth_store(k, r)
  let zero = @markov.Kernel(rows=k.rows, cols=k.cols, fn(_, _) { 0.0 })
  let (_, qall) = orth_factor(k)
  let rq = if r < qall.rows { r } else { qall.rows } // r 超過秩時取全部行基
  let (a2, _, _) = ntf_dual_step(kr, zero, subkernel(qall, 0, 0, rq, k.cols))
  let d1 = max_diff(spectrum_rebuild(svd_small(k, 64), r, k.rows, k.cols), kr)
  let d2 = max_diff(a1, a2)
  let d3 = max_diff(a2, kr)
  let mut m = d1
  if d2 > m || d2.is_nan() {
    m = d2
  }
  if d3 > m || d3.is_nan() {
    m = d3
  }
  m
}

///|
/// ---------- 6. 底層：V128 f64x2 FMA 加速與分塊融合（T-ntf-9） ----------
/// 內積之 V128（f64x2）實作：委派 `dot_range_v128`（單一真實來源，含
/// 雙通道 FMA 累加與純量尾段）。硬體加速語意：每迭代 2 個 lane 之乘加，
/// 映射到 wasm/native 之 `f64x2.relaxed_madd`（融合乘加）。
#warnings("-alert_experimental")
pub fn dot_v128(x : Array[Double], y : Array[Double]) -> Double {
  if x.length() != y.length() {
    abort("dot_v128: length mismatch")
  }
  dot_range_v128(x, 0, y, 0, x.length())
}

///|
/// 軸加 y ← y + a·x 之 V128 實作（就地；回傳 y 之指標語意以零複製視圖體現）。
#warnings("-alert_experimental")
pub fn axpy_v128(a : Double, x : Array[Double], y : Array[Double]) -> Unit {
  let n = x.length()
  if n != y.length() {
    abort("axpy_v128: length mismatch")
  }
  let va = @simd.f64x2_splat(a)
  let mut i = 0
  while i + 1 < n {
    let vx = @simd.f64x2_replace_lane(@simd.f64x2_splat(x[i]), x[i + 1], 1)
    let vy = @simd.f64x2_replace_lane(@simd.f64x2_splat(y[i]), y[i + 1], 1)
    let acc = @simd.f64x2_relaxed_madd(va, vx, vy)
    y[i] = @simd.f64x2_extract_lane(acc, 0)
    y[i + 1] = @simd.f64x2_extract_lane(acc, 1)
    i = i + 2
  }
  while i < n {
    y[i] = y[i] + a * x[i]
    i = i + 1
  }
}

///|
/// 分塊融合投影（底層優化）：store = K·Qᵀ·Q 以 Tile 分塊 + V128 內積計算，
/// 與 naive 投影語意等值。bs 為列分塊大小。
pub fn ntf_block_project(k : Kernel, q : Kernel, bs : Int32) -> Kernel {
  let r = q.rows
  let cols = k.cols
  let block = if bs < 1 { 1 } else { bs }
  // 先算座標 C = K·Qᵀ（rows×r）
  let coords = Array::make(k.rows * r, 0.0)
  let mut i0 = 0
  while i0 < k.rows {
    let i1 = if i0 + block < k.rows { i0 + block } else { k.rows }
    for i in i0..<i1 {
      let row = Array::makei(cols, fn(c) { at(k, i, c) })
      for t in 0..<r {
        let qrow = Array::makei(cols, fn(c) { at(q, t, c) })
        coords[i * r + t] = dot_v128(row, qrow)
      }
    }
    i0 = i1
  }
  @markov.Kernel(rows=k.rows, cols~, fn(i, c) {
    let mut acc = 0.0
    for t in 0..<r {
      acc = acc + coords[i * r + t] * at(q, t, c)
    }
    acc
  })
}

///|
/// T-ntf-9 V128 內積等值殘差：|dot_v128 − 純量 dot_v| / max(1, |dot_v|)。
pub fn v128_dot_residual(x : Array[Double], y : Array[Double]) -> Double {
  let a = dot_v128(x, y)
  let b = dot_v(x, y)
  let den = if b.abs() > 1.0 { b.abs() } else { 1.0 }
  (a - b).abs() / den
}

///|
/// T-ntf-9 分塊融合投影等值殘差：max |block_project − naive_project|。
pub fn block_project_residual(k : Kernel, q : Kernel, bs : Int32) -> Double {
  let naive = matmul(matmul(k, transpose(q)), q)
  max_diff(ntf_block_project(k, q, bs), naive)
}
