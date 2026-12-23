///|
/// ================================================================
/// 幾何尾巴（geometric tail）· ρ 二分法守恆 · 數值下溢截斷
/// ---------------------------------------------------------------
/// 問題：δ-截斷在 r 處切掉尾巴，被切掉的模態**沒有方向、也沒有譜值**，
/// 於是「守恆」無從談起——自由能學習到的能量就此憑空消失（或憑先驗亂補）。
///
/// 本模組改用**幾何尾巴模型**補齊 r 之後的譜：
///     σ̂_{r+j} = c · σ_r · ρ^j ,  j = 1, 2, …
/// 其中 c 固定（呼叫者給定，預設 1），**改以二分法解 ρ**，使尾巴能量守恆：
///     E(ρ) = Σ_{j≥1} (c σ_r ρ^j)² = (c σ_r)² · ρ²/(1 − ρ²) = Σ_{i≥r} σ_i² =: E_tail
///
/// 定理：
///   T-ntf-tail-1【存在唯一與收斂】E(ρ) 於 [0,1) 嚴格遞增（E'(ρ) = 2a²ρ/(1−ρ²)² > 0，
///     a = c σ_r），E(0) = 0、E(ρ)→∞（ρ→1⁻），故 E_tail > 0 時存在唯一根 ρ*，
///     二分法收斂；且閉式證書 ρ* = √(E_tail / (E_tail + a²)) 與二分結果一致。
///   T-ntf-tail-2【守恆殘差】|E(ρ_bisect) − E_tail| / max(1, E_tail) ≤ 2^−iters。
///   T-ntf-tail-3【下溢截斷】只保留 σ̂_{r+j} ≥ uf 之項：
///     J = ⌊ln(uf/(cσ_r)) / ln ρ⌋（夾在 [0, k−r]），被截掉之能量為幾何餘項
///     R = (cσ_r ρ^{J+1})²/(1−ρ²)（下溢未觸發時 R < uf²/(1−ρ²)）；
///     且 σ̂ < uf 之項一律沖為 0（避免 denormal 拖慢 FMA）。
///   T-ntf-tail-4【方向正交】第 r+j 個尾巴模態使用譜分解之正交補方向
///     （svd_small 之補全），故 ⟨尾巴部分, 核心部分⟩_F = 0，兩者能量可加。
///
/// 與 tcore 之關係：幾何尾巴讓「不物化的 FMA 路徑」可用**閉式幾何和**處理
/// 尾巴（不需為每個尾巴模態搬運 rows×cols 的張量），見 ntf_tcore.mbt。

///|
/// 幾何尾巴參數與結果。
pub struct GeoTail {
  c : Double // 固定係數（不動，僅二分 ρ）
  rho : Double // 二分法解得之幾何比 ∈ [0, 1)
  sigma_r : Double // 錨定奇異值 σ_r（第 r 個保留模態）
  target : Double // 守恆目標 E_tail = Σ_{i≥r} σ_i²
  energy : Double // 幾何尾巴總能量（閉式、未截斷）
  j_max : Int32 // 下溢截斷長度
  uf : Double // 下溢門檻
  iters : Int32 // 二分迭代數
}

///|
/// 幾何尾巴能量 E(ρ) = a²ρ²/(1−ρ²)，a = c·σ_r（ρ ≥ 1 視為發散，回傳 +∞ 之替代大數）。
pub fn geo_energy(a : Double, rho : Double) -> Double {
  let aa = a * a
  if rho <= 0.0 {
    0.0
  } else if rho >= 1.0 {
    1.0e300
  } else {
    aa * rho * rho / (1.0 - rho * rho)
  }
}

///|
/// T-ntf-tail-1 閉式證書：ρ* = √(E_tail/(E_tail + a²))（供二分結果交叉核對）。
pub fn geo_rho_closed(a : Double, target : Double) -> Double {
  if target <= 0.0 || a <= 0.0 {
    0.0
  } else {
    (target / (target + a * a)).sqrt()
  }
}

///|
/// T-ntf-tail-1／2 ρ 二分法：在 [0, 1−δ) 上求 E(ρ) = target 之根。
/// 不變量：f(lo) ≤ 0 ≤ f(hi)；每次迭代區間減半 ⇒ 收斂率 2^−iters。
/// 第四個參數（下溢門檻）僅為簽名相容保留，不影響 ρ。
pub fn geo_rho_bisect(
  a : Double,
  target : Double,
  iters : Int32,
  _uf : Double,
) -> Double {
  if a <= 0.0 || target <= 0.0 {
    return 0.0
  }
  let mut lo = 0.0
  // 上界與下溢門檻 uf 無關（uf 只決定尾長；混用會夾住 ρ、破壞守恆）
  let mut hi = 1.0 - 1.0e-12
  if geo_energy(a, hi) < target {
    // 目標能量超出此區間可表示範圍（a 極小 / target 極大）：夾住上界
    return hi
  }
  for _ in 0..<iters {
    let mid = 0.5 * (lo + hi)
    if geo_energy(a, mid) < target {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

///|
/// T-ntf-tail-2 守恆殘差 |E(ρ) − target| / max(1, target)。
pub fn geo_conservation_residual(
  a : Double,
  rho : Double,
  target : Double,
) -> Double {
  let den = if target > 1.0 { target } else { 1.0 }
  (geo_energy(a, rho) - target).abs() / den
}

///|
/// T-ntf-tail-3 下溢截斷長度：最大 J 使 c·σ_r·ρ^J ≥ uf（夾在 [0, cap]）。
pub fn geo_tail_len(
  a : Double,
  rho : Double,
  uf : Double,
  cap : Int32,
) -> Int32 {
  if cap <= 0 || a <= 0.0 || rho <= 0.0 || rho >= 1.0 {
    return 0
  }
  if uf <= 0.0 {
    return cap
  }
  let ratio = uf / a
  if ratio >= 1.0 {
    return 0
  }
  let j = @math.ln(ratio) / @math.ln(rho)
  if j <= 0.0 {
    return 0
  }
  let ji = j.floor().to_int()
  if ji > cap {
    cap
  } else {
    ji
  }
}

///|
/// 建構幾何尾巴：以 σ 之前 r 個模態為核心，尾巴守恆 Σ_{i≥r} σ_i²。
/// cap 為可用方向數上限（= min(rows, cols) − r）。
pub fn geo_tail_build(
  sigma : Array[Double],
  r : Int32,
  c : Double,
  uf : Double,
  iters : Int32,
  cap : Int32,
) -> GeoTail {
  let n = sigma.length()
  let rr = if r < 0 { 0 } else if r > n { n } else { r }
  let mut target = 0.0
  for i in 0..<n {
    if i >= rr {
      target = target + sigma[i] * sigma[i]
    }
  }
  let sigma_r = if rr > 0 { sigma[rr - 1] } else { 0.0 }
  let a = c * sigma_r
  let rho = geo_rho_bisect(a, target, iters, uf)
  let j_max = geo_tail_len(a, rho, uf, cap)
  GeoTail::{
    c,
    rho,
    sigma_r,
    target,
    energy: geo_energy(a, rho),
    j_max,
    uf,
    iters,
  }
}

///|
/// 幾何尾巴之譜值（長度 j_max；含下溢沖零：σ̂ < uf ⇒ 0）。
pub fn geo_tail_values(t : GeoTail) -> Array[Double] {
  let a = t.c * t.sigma_r
  let out = Array::make(t.j_max, 0.0)
  let mut p = t.rho
  for j in 0..<t.j_max {
    let v = a * p
    out[j] = if v < t.uf { 0.0 } else { v }
    p = p * t.rho
  }
  out
}

///|
/// T-ntf-tail-3 截斷誤差界：被截掉之幾何餘項
///     R = Σ_{j>J} (cσ_r ρ^j)² = (cσ_r ρ^{J+1})² / (1 − ρ²)。
/// 下溢截斷為其特例：若 cσ_r ρ^{J+1} < uf 則 R < uf²/(1−ρ²)。
/// （實作時發現：以 uf²/(1−ρ²) 為界**不成立**——當 J 受方向數 cap 限制時，
/// 餘項由 ρ^{J+1} 而非 uf 決定，故邊界必須用幾何餘項本式。）
pub fn geo_trunc_bound(t : GeoTail) -> Double {
  if t.rho <= 0.0 {
    t.target
  } else if t.rho >= 1.0 {
    1.0e300
  } else {
    let a = t.c * t.sigma_r
    let mut p = 1.0
    for _j in 0..<t.j_max {
      p = p * t.rho
    }
    let next = a * p * t.rho
    next * next / (1.0 - t.rho * t.rho)
  }
}

///|
/// 幾何尾巴之實際（截斷後）能量 Σ_{j=1..J} σ̂_j²。
pub fn geo_tail_energy_actual(t : GeoTail) -> Double {
  let v = geo_tail_values(t)
  dot_v(v, v)
}

///|
/// T-ntf-tail-4 融合層擴展：核心前 r 模態 + 幾何尾巴（方向取譜分解之
/// 正交補方向，故與核心正交）。回傳 (層、幾何尾巴)。
/// 尾巴長度自動夾在「可用方向數」內（k − r）。
pub fn ntf_fuse_geo(
  k : Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
  delta : Double,
  c : Double,
  uf : Double,
  iters : Int32,
) -> (NtfLayer, GeoTail) {
  let rows = k.rows
  let cols = k.cols
  let sp = svd_small(k, 64)
  let sigma = ntf_spectrum_prime(sp, lambda, eps, tau)
  let nall = sigma.length()
  let r = bond_choose(sigma, delta)
  let tail = geo_tail_build(sigma, r, c, uf, iters, nall - r)
  let len = tail.j_max
  let vals = geo_tail_values(tail)
  let n = r + len
  let full = Array::makei(n, fn(i) {
    if i < r {
      sigma[i]
    } else {
      vals[i - r]
    }
  })
  (
    NtfLayer::{
      dims: [rows, cols],
      bonds: [n],
      u: subkernel(sp.u, 0, 0, rows, n),
      q: subkernel(sp.vt, 0, 0, n, cols),
      sigma: full,
      lambda,
    },
    tail,
  )
}

///|
/// T-ntf-tail-4 正交性與能量可加殘差：
/// max( |⟨K̂_core, K̂_tail⟩| / ‖K̂‖² , |‖K̂‖² − (‖K̂_core‖² + ‖K̂_tail‖²)| / ‖K̂‖² )。
/// 方向正交 ⇒ 兩項皆 0（能量可加）。
pub fn geo_orthogonality_residual(layer : NtfLayer, r_core : Int32) -> Double {
  let rows = layer.dims[0]
  let cols = layer.dims[1]
  let n = layer.sigma.length()
  let part = fn(lo : Int32, hi : Int32) {
    @markov.Kernel(rows=rows, cols=cols, fn(i, j) {
      let mut acc = 0.0
      for t in lo..<hi {
        acc = acc + layer.sigma[t] * at(layer.u, i, t) * at(layer.q, t, j)
      }
      acc
    })
  }
  let h = if r_core < 0 { 0 } else if r_core > n { n } else { r_core }
  let core = part(0, h)
  let tail = part(h, n)
  let ip = inner_m(core, tail).abs()
  let e_core = fro2(core)
  let e_tail = fro2(tail)
  let tot = e_core + e_tail
  let den = if tot > 1.0 { tot } else { 1.0 }
  let add = (fro2(ntf_read(layer)) - tot).abs()
  let a = ip / den
  let b = add / den
  if a > b {
    a
  } else {
    b
  }
}
