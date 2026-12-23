///|
/// ================================================================
/// 幾何尾巴（geometric tail）· ρ 二分法守恆 · 數值下溢截斷
/// ---------------------------------------------------------------
/// δ-截斷在 r 處切掉尾巴，切掉的能量 E_tail 以無方向的變異數預算
/// （`NtfLayer::slack`，T-ntf-2）保留。本模組給這筆能量一個兩參數的譜包絡：
///     σ̂_{r+j} = c · σ_r · ρ^j ,  j = 1, 2, …
/// c 由呼叫者給定，以二分法解 ρ 使能量守恆：
///     E(ρ) = Σ_{j≥1} (c σ_r ρ^j)² = a² · ρ²/(1 − ρ²) = E_tail，a = c σ_r。
/// 包絡只是譜的摘要（衰減率與有效模態數），**不指派任何方向**；因此尾長不受
/// 可用方向數限制，融合層也保持等變。
///
/// 定理：
///   T-ntf-tail-1【存在唯一與收斂】E(ρ) 於 [0,1) 嚴格遞增，E(0) = 0、E → ∞，
///     故 E_tail > 0 時根唯一；閉式 ρ* = √(E_tail/(E_tail + a²)) 與二分一致。
///   T-ntf-tail-2【守恆殘差】|E(ρ) − E_tail| / max(1, E_tail) 以 2^−iters 的速率下降
///     （|ρ_k − ρ*| ≤ 2^−k）。
///   T-ntf-tail-3【下溢截斷】只計 σ̂ ≥ uf 的項：J = ⌊ln(uf/a)/ln ρ⌋。因 J 不設
///     上限，恆有 a·ρ^{J+1} < uf，餘項 R = (aρ^{J+1})²/(1−ρ²) < uf²/(1−ρ²)。
///   T-ntf-tail-4【能量守恆】E‖K̂ + Δ‖² = ‖K̂_core‖² + E_tail = ‖K‖²（λ = 0、不補全），
///     無論截斷點與形狀。

///|
/// 幾何尾巴參數與結果。
pub struct GeoTail {
  a : Double // 起始振幅 c·σ_r
  rho : Double // 幾何比 ∈ [0, 1)
  target : Double // 守恆目標 E_tail
  terms : Int64 // 不低於下溢門檻的項數 J
  uf : Double // 下溢門檻
}

///|
/// 幾何尾巴能量 E(ρ) = a²ρ²/(1−ρ²)；ρ ≥ 1 時發散。
pub fn geo_energy(a : Double, rho : Double) -> Double {
  if rho <= 0.0 {
    0.0
  } else if rho >= 1.0 {
    1.0 / 0.0
  } else {
    a * a * rho * rho / (1.0 - rho * rho)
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
/// T-ntf-tail-1／2 ρ 二分法：在 [0, 1−1e-12] 上求 E(ρ) = target 之根。
/// 不變量：E(lo) < target ≤ E(hi)；每次迭代區間減半。
pub fn geo_rho_bisect(a : Double, target : Double, iters : Int32) -> Double {
  if a <= 0.0 || target <= 0.0 {
    return 0.0
  }
  let mut lo = 0.0
  let mut hi = 1.0 - 1.0e-12
  if geo_energy(a, hi) < target {
    // 目標能量超出此區間可表示範圍（a 極小或 target 極大）：夾住上界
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
  (geo_energy(a, rho) - target).abs() / @markov.max_err(target, 1.0)
}

///|
/// 建構幾何尾巴：錨定於最後一個保留模態 `anchor` = σ_r，守恆 `target`。
pub fn GeoTail::GeoTail(
  target : Double,
  anchor~ : Double,
  scale~ : Double,
  uf~ : Double,
  iters~ : Int32,
) -> GeoTail {
  if !(target >= 0.0 && anchor >= 0.0 && scale > 0.0 && uf > 0.0) {
    abort("GeoTail: need target, anchor >= 0 and scale, uf > 0")
  }
  let a = scale * anchor
  let rho = geo_rho_bisect(a, target, iters)
  let terms = if a * rho < uf {
    0L
  } else {
    (@math.ln(uf / a) / @math.ln(rho)).floor().to_int64()
  }
  { a, rho, target, terms, uf, }
}

///|
/// 第 j 項譜值 a·ρ^j。
pub fn GeoTail::at(self : GeoTail, j : Int64) -> Double {
  if j == 0L {
    self.a
  } else if self.rho <= 0.0 {
    0.0
  } else {
    self.a * @math.exp(j.to_double() * @math.ln(self.rho))
  }
}

///|
/// T-ntf-tail-3 截掉的幾何餘項 R = Σ_{j>J} (aρ^j)²。
pub fn GeoTail::dropped(self : GeoTail) -> Double {
  let next = self.at(self.terms + 1L)
  next * next / (1.0 - self.rho * self.rho)
}
