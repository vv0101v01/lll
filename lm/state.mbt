///|
/// ================================================================
/// ⑦ 多詞上下文狀態（leaky 遺忘 × OpenSys 串聯 × BSR 稀疏）
/// ---------------------------------------------------------------
/// 第四輪：把「單詞記憶」（mu := gate(token)）升級為多詞上下文狀態——
///   u_t = gate(tok_t)（V×H 軟門控；H=256 語意狀態）
///   s1（快層，遺忘因子 ρ）：x₁' = A₁·x₁ + (1−ρ)·u，y₁ = x₁'
///      A₁ = ρ·I + γ·Tᵀ（T：訓練集狀態過渡核，行歸一＋閾值稀疏；γ = 過渡回饋）
///   s2（慢層，遺忘因子 ρ₂）：x₂' = ρ₂·x₂ + (1−ρ₂)·y₁，
///      y₂ = w₂·x₂' + (1−w₂)·y₁
///   串聯 S = opsys_series(s1, s2)（介面 u → y₂，狀態空間 2H）；
///   μ_t = 歸一((1−mix)·u_t + mix·y₂_t)（計數/解碼用的狀態分佈）。
/// 每步 = 一次 BSR 稀疏 matvec：x' = A·x + B·u（A 為 S 的 2H×2H 系統矩陣，
/// 以 @sheaf.bsr_from_dense / bsr_matvec 存算；B 為兩段對角縮放，O(H)）。
/// 不變量（state_test.mbt）：
///   T-lm-state-1 串聯等價：series 輸出 y = 兩層直接遞推（殘差 < 1e-12）。
///   T-lm-state-2 BSR 等價：bsr_matvec(A_b, x) = A·x（e_bsr 殘差 < 1e-12，
///                且稀疏存儲 < 稠密）。
///   T-lm-state-3 遺忘與歸一：μ 為機率分佈（和 1）；γ=0、w=0 時
///                x₁_t = ρ^t x₁_0 + (1−ρ)Σ ρ^{t−1−j} u_j（閉式一致）。
///   T-lm-state-4 決定性：同輸入序列兩次遞推逐位相同；reset 後回到初態。
/// ================================================================

///|
/// 多詞上下文狀態動力學（雙時間尺度 leaky ＋ 過渡回饋；OpenSys 串聯實現）。
pub(all) struct StateDyn {
  hsz : Int32
  rho : Double // 快層遺忘因子
  rho_slow : Double // 慢層遺忘因子
  w_slow : Double // 慢層混合權重
  mix : Double // μ = (1−mix)·u + mix·y
  gamma : Double // 過渡回饋強度
  s1 : @ops.OpenSys // 快層：u → y₁
  s2 : @ops.OpenSys // 慢層：y₁ → y₂
  series : @ops.OpenSys // opsys_series(s1, s2)（2H 狀態）
  ab : @sheaf.Bsr // series.a 的 BSR（2H×2H）
  d2s : Double // (1−w₂) + w₂(1−ρ₂)
  tt : Array[Double] // Tᵀ（H×H；供重建/多層堆疊共用）
  mut xf : Array[Double] // 快狀態 x₁（H）
  mut xs : Array[Double] // 慢狀態 x₂（H）
}

///|
fn zeros_v(n : Int32) -> Array[Double] {
  Array::make(n, 0.0)
}

///|
fn scaled_eye(n : Int32, s : Double) -> Array[Double] {
  let m = zeros_v(n * n)
  for i in 0..<n {
    m[i * n + i] = s
  }
  m
}

///|
/// BSR 塊邊長：取 ≤ hint 且整除 n 的最大者（n < 8 時自動退化）。
fn pick_bs(n : Int32, hint : Int32) -> Int32 {
  let mut bs = if hint < 1 { 1 } else { hint }
  while bs > 1 && n % bs != 0 {
    bs = bs - 1
  }
  bs
}

///|
/// 建構狀態動力學。tt = Tᵀ（H×H row-major；T 為行歸一過渡核；空陣列＝無回饋）。
pub fn state_dyn_new(
  hsz : Int32,
  rho : Double,
  rho_slow : Double,
  w_slow : Double,
  mix : Double,
  gamma : Double,
  tt : Array[Double],
  bs_hint : Int32,
) -> StateDyn {
  if hsz < 1 {
    abort("state_dyn_new: hsz must be >= 1")
  }
  let h = hsz
  // A₁ = ρ·I + γ·Tᵀ
  let a1 = scaled_eye(h, rho)
  if tt.length() == h * h && gamma != 0.0 {
    for i in 0..<(h * h) {
      a1[i] = a1[i] + gamma * tt[i]
    }
  }
  let c1 = 1.0 - rho
  let cs = 1.0 - rho_slow
  let b1 = scaled_eye(h, c1)
  // s1：u → y₁（y₁ = A₁ x₁ + c₁ u）
  let s1 = @ops.mk_opensys(h, h, h, a1, b1, a1, b1)
  // s2：y₁ → y₂（x₂' = ρ₂ x₂ + (1−ρ₂) y₁；y₂ = w₂ x₂' + (1−w₂) y₁）
  let a2 = scaled_eye(h, rho_slow)
  let b2 = scaled_eye(h, cs)
  let c2 = scaled_eye(h, w_slow * rho_slow)
  let d2 = scaled_eye(h, w_slow * cs + (1.0 - w_slow))
  let s2 = @ops.mk_opensys(h, h, h, a2, b2, c2, d2)
  // 串聯（2H 狀態）；系統矩陣 A 以 BSR 分塊稀疏存儲
  let series = @ops.opsys_series(s1, s2)
  let bs = pick_bs(2 * h, bs_hint)
  let ab = @sheaf.bsr_from_dense(series.a, 2 * h, bs)
  let d2s = 1.0 - w_slow + w_slow * cs
  StateDyn::{
    hsz: h,
    rho,
    rho_slow,
    w_slow,
    mix,
    gamma,
    s1,
    s2,
    series,
    ab,
    d2s,
    tt,
    xf: zeros_v(h),
    xs: zeros_v(h),
  }
}

///|
/// 無回饋、單時間尺度的最小動力學（玩具模型／測試用）。
pub fn state_dyn_plain(hsz : Int32, rho : Double, mix : Double) -> StateDyn {
  state_dyn_new(hsz, rho, 0.0, 0.0, mix, 0.0, [], 1)
}

///|
/// 複製動力學（狀態向量獨立；矩陣/BSR 共享唯讀）。
pub fn state_dyn_clone(d : StateDyn) -> StateDyn {
  StateDyn::{
    hsz: d.hsz,
    rho: d.rho,
    rho_slow: d.rho_slow,
    w_slow: d.w_slow,
    mix: d.mix,
    gamma: d.gamma,
    s1: d.s1,
    s2: d.s2,
    series: d.series,
    ab: d.ab,
    d2s: d.d2s,
    tt: d.tt,
    xf: Array::makei(d.hsz, fn(i) { d.xf[i] }),
    xs: Array::makei(d.hsz, fn(i) { d.xs[i] }),
  }
}

///|
/// 重設狀態向量（回到 x₁ = x₂ = 0）。
pub fn state_reset(d : StateDyn) -> Unit {
  d.xf = zeros_v(d.hsz)
  d.xs = zeros_v(d.hsz)
}

///|
/// 一步狀態遞推：u = gate(token)（長 H）→ 回傳 μ（長 H，歸一）。
/// 以串聯系統 S 的稀疏 A 實現：x' = A·x + B·u；
/// 串聯輸出 y = C·x + D·u = d2s·x₁' + w₂ρ₂·x₂_old。
pub fn state_step(d : StateDyn, u : Array[Double]) -> Array[Double] {
  let h = d.hsz
  if u.length() != h {
    abort("state_step: input dim mismatch")
  }
  // 打包 X = (x₁, x₂)（2H）
  let x = zeros_v(2 * h)
  for i in 0..<h {
    x[i] = d.xf[i]
    x[h + i] = d.xs[i]
  }
  let ax = @sheaf.bsr_matvec(d.ab, x)
  let c1 = 1.0 - d.rho
  let b2d1 = (1.0 - d.rho_slow) * c1
  let out = zeros_v(h)
  let nx1 = zeros_v(h)
  let nx2 = zeros_v(h)
  let mut z = 0.0
  for i in 0..<h {
    // 快層新狀態（s1 的輸出 y₁ = C₁x + D₁u）
    let y1 = ax[i] + c1 * u[i]
    // 慢層新狀態 x₂' = B₂C₁x + A₂x + B₂D₁u
    let n2 = ax[h + i] + b2d1 * u[i]
    // 串聯輸出 y = C·X + D·u = d2s·y₁ + w₂ρ₂·x₂_old
    let y = d.d2s * y1 + d.w_slow * d.rho_slow * x[h + i]
    let m = (1.0 - d.mix) * u[i] + d.mix * y
    out[i] = m
    z = z + m
    nx1[i] = y1
    nx2[i] = n2
  }
  if z > 0.0 {
    for i in 0..<h {
      out[i] = out[i] / z
    }
  }
  d.xf = nx1
  d.xs = nx2
  out
}

///|
/// 串聯等價殘差：以 series 系統（2H 狀態）之 C·X + D·u 輸出
/// 對照兩層直接遞推 y = d2s·y₁ + w₂ρ₂·x₂；回傳最大差（應 ≈ 0）。
pub fn state_series_residual(
  d : StateDyn,
  inputs : Array[Array[Double]],
) -> Double {
  let h = d.hsz
  let nh = 2 * h
  let mut x1 = zeros_v(h)
  let mut x2 = zeros_v(h)
  let mut mx = 0.0
  let cs = 1.0 - d.rho_slow
  for t in 0..<inputs.length() {
    let u = inputs[t]
    // 串聯系統輸出 y = C·X + D·u（舊狀態 X）
    let ys = zeros_v(h)
    for i in 0..<h {
      let mut acc = 0.0
      for j in 0..<h {
        acc = acc +
          d.series.c[i * nh + j] * x1[j] +
          d.series.c[i * nh + h + j] * x2[j] +
          d.series.d[i * h + j] * u[j]
      }
      ys[i] = acc
    }
    // 直接兩層遞推（與 state_step 同式）
    let y1 = zeros_v(h)
    let y2 = zeros_v(h)
    for i in 0..<h {
      let mut acc1 = 0.0
      let mut acc2 = 0.0
      for j in 0..<h {
        acc1 = acc1 + d.s1.a[i * h + j] * x1[j]
        acc2 = acc2 + d.s2.a[i * h + j] * x2[j]
      }
      y1[i] = acc1 + (1.0 - d.rho) * u[i]
      y2[i] = acc2 + cs * y1[i]
    }
    for i in 0..<h {
      let yd = d.d2s * y1[i] + d.w_slow * d.rho_slow * x2[i]
      let e = (ys[i] - yd).abs()
      if e > mx || e.is_nan() {
        mx = e
      }
    }
    x1 = y1
    x2 = y2
  }
  mx
}

///|
/// BSR 審計：(塊數, 非零值數, 是否省存儲)。供診斷輸出。
pub fn state_bsr_audit(d : StateDyn) -> (Int32, Int32, Bool) {
  let n = 2 * d.hsz
  let nblk = d.ab.col_idx.length()
  let vals = d.ab.vals.length()
  let saves = vals + nblk + d.ab.row_ptr.length() < n * n
  (nblk, vals, saves)
}
