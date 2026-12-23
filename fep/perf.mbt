///|
/// ---------------- 範疇3：效能層語法（3 種底層優化） ----------------
/// e_scratch — 就地預分配循環（scratch 複用、無 per-step 分配）
/// e_logtab  — 對數查表（預計算 ln 網格 + 線性插值；小端二冪約化，
///             誤差 ≤ h²/(8a²)，a = max(lo, hi/2 − h)）
/// e_sypack  — 對稱半存儲（packed 上三角）matvec（n(n+1)/2 存儲、O(n²/2) 算）
/// 定理：
///   T3-pf-1 別名安全 axpy 就地版 = 逐元素參考（含別名 a≡y 見證）。
///   T3-pf-2 查表最大誤差 ≤ h²/(8·a²)（二階泰勒界；a 見 logtab_error_bound）。
///   T3-pf-3 pack 長度 = n(n+1)/2；半存儲 matvec = 全矩陣 matvec（等值）。

///|
/// y ← a·x + y（就地，無分配；x、y 可別名）。
pub fn axpy_into(a : Double, x : Array[Double], y : Array[Double]) -> Unit {
  if x.length() != y.length() {
    abort("axpy_into: length mismatch")
  }
  let n = y.length()
  let mut i = 0
  while i < n {
    y[i] = a * x[i] + y[i]
    i = i + 1
  }
}

///|
/// 參考版（分配新陣列）。
pub fn axpy_ref(
  a : Double,
  x : Array[Double],
  y : Array[Double],
) -> Array[Double] {
  Array::makei(y.length(), fn(i) { a * x[i] + y[i] })
}

///|
/// T3-pf-1 殘差：就地 vs 參考；aliased=true 時 y 傳入 x 同一陣列。
pub fn axpy_scratch_residual(
  a : Double,
  x : Array[Double],
  y : Array[Double],
  aliased : Bool,
) -> Double {
  let expect = axpy_ref(a, x, y)
  let got = if aliased {
    // 就地版之 x、y 為同一陣列（寫入副本，不改寫呼叫端資料）
    let xx = Array::makei(x.length(), fn(i) { x[i] })
    axpy_into(a, xx, xx)
    xx
  } else {
    let yy = Array::makei(y.length(), fn(i) { y[i] })
    axpy_into(a, x, yy)
    yy
  }
  let mut m = 0.0
  for i in 0..<expect.length() {
    let d = (expect[i] - got[i]).abs()
    if d > m || d.is_nan() {
      m = d
    }
  }
  m
}

///|
/// 對數查表：對 ln(x)（x ∈ [lo, hi]）以步長 h 均勻網格 + 線性插值。
pub struct LogTab {
  lo : Double
  h : Double
  tab : Array[Double] // tab[i] = ln(lo + i·h)
}

///|
pub fn LogTab::LogTab(lo~ : Double, hi~ : Double, n~ : Int32) -> LogTab {
  if lo <= 0.0 || hi <= lo || n < 2 {
    abort("LogTab: need 0 < lo < hi and n ≥ 2")
  }
  let h = (hi - lo) / (n - 1).to_double()
  LogTab::{
    lo,
    h,
    tab: Array::makei(n, fn(i) { @math.ln(lo + i.to_double() * h) }),
  }
}

///|
/// 網格右端。
fn logtab_hi(t : LogTab) -> Double {
  t.lo + t.h * (t.tab.length() - 1).to_double()
}

///|
/// 查表插值 ln(x)。均勻網格在小端相對步長太粗（lo = 1e-6 時單一區段跨兩個
/// 數量級），故先把 x 乘 2^k 推入 [hi/2, hi] 再查表，回傳前減 k·ln 2。
pub fn logtab_eval(t : LogTab, x : Double) -> Double {
  if x <= 0.0 {
    abort("logtab_eval: x must be positive")
  }
  if x <= t.lo {
    return t.tab[0] // 網格左端及以外：就近端
  }
  let half = logtab_hi(t) * 0.5
  let mut y = x
  let mut k = 0
  while y < half {
    y = y * 2.0
    k = k + 1
  }
  logtab_lerp(t, y) - k.to_double() * 0.6931471805599453
}

///|
/// 網格內線性插值（x ≥ lo）。
fn logtab_lerp(t : LogTab, x : Double) -> Double {
  let n = t.tab.length()
  let fx = (x - t.lo) / t.h
  let i = fx.to_int()
  if i >= n - 1 {
    return t.tab[n - 1]
  }
  let frac = fx - i.to_double()
  t.tab[i] * (1.0 - frac) + t.tab[i + 1] * frac
}

///|
/// T3-pf-2 查表誤差界：max |logtab − ln| ≤ h²/(8a²)（於 [lo,hi] 採樣）。
/// 二冪約化後實際查到的區段左端 ≥ a = max(lo, hi/2 − h)。
pub fn logtab_error_bound(t : LogTab) -> Double {
  let left = logtab_hi(t) * 0.5 - t.h
  let a = if left > t.lo { left } else { t.lo }
  t.h * t.h / (8.0 * a * a)
}

///|
/// T3-pf-2 實測誤差（對數均勻採樣 1000 點，小端與大端皆覆蓋）。
pub fn logtab_max_error(t : LogTab) -> Double {
  let ratio = @math.ln(logtab_hi(t) / t.lo)
  let mut m = 0.0
  for k in 0..<1000 {
    let x = t.lo * @math.exp(ratio * (k.to_double() + 0.5) / 1000.0)
    let e = (logtab_eval(t, x) - @math.ln(x)).abs()
    if e > m || e.is_nan() {
      m = e
    }
  }
  m
}

///|
/// 對稱矩陣上三角打包長度 n(n+1)/2。
pub fn sypack_len(n : Int32) -> Int32 {
  n * (n + 1) / 2
}

///|
/// 打包：全矩陣（n×n row-major，對稱）→ packed（行序 i，列 j ≤ i）。
pub fn sypack_pack(full : Array[Double], n : Int32) -> Array[Double] {
  if full.length() != n * n {
    abort("sypack_pack: shape mismatch")
  }
  let mut idx = 0
  let out = Array::make(sypack_len(n), 0.0)
  for i in 0..<n {
    for j in 0..<(i + 1) {
      out[idx] = full[i * n + j]
      idx = idx + 1
    }
  }
  out
}

///|
/// 半存儲 matvec：y = A·x（A 對稱，行序下三角打包；非對角項散射到兩側）。
pub fn sypack_matvec(
  packed : Array[Double],
  n : Int32,
  x : Array[Double],
) -> Array[Double] {
  if packed.length() != sypack_len(n) || x.length() != n {
    abort("sypack_matvec: shape mismatch")
  }
  let y = Array::make(n, 0.0)
  let mut idx = 0
  for i in 0..<n {
    for j in 0..<(i + 1) {
      let v = packed[idx]
      idx = idx + 1
      if i == j {
        y[i] = y[i] + v * x[i]
      } else {
        y[i] = y[i] + v * x[j]
        y[j] = y[j] + v * x[i]
      }
    }
  }
  y
}

///|
/// T3-pf-3 半存儲 matvec 與全矩陣 matvec 等值殘差。
pub fn sypack_matvec_residual(
  full : Array[Double],
  n : Int32,
  x : Array[Double],
) -> Double {
  let packed = sypack_pack(full, n)
  let a = sypack_matvec(packed, n, x)
  // 全矩陣參考
  let b = Array::makei(n, fn(i) {
    let mut s = 0.0
    for j in 0..<n {
      s = s + full[i * n + j] * x[j]
    }
    s
  })
  let mut m = 0.0
  for i in 0..<n {
    let d = (a[i] - b[i]).abs()
    if d > m || d.is_nan() {
      m = d
    }
  }
  m
}
