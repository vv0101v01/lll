///|
/// ================================================================
/// 快學慢存（fast–slow consolidation）· 融合層的兩時間尺度動力學
/// ---------------------------------------------------------------
/// 快變量 f 直接看資料譜 a；慢變量 s 是張量網絡儲存，只從 f 吸收，且只存
/// 前 r 個模態（序參數，r = bond 維度）。s 反過來以彈性 γ ≥ 0 充當 f 的先驗：
///
///   i < r :  ḟ_i = α_f (a_i − f_i) − γ (f_i − s_i),   ṡ_i = α_s (f_i − s_i)
///   i ≥ r :  ḟ_i = α_f (a_i − f_i),                   s_i ≡ 0（商空間截斷）
///
/// 資料只經由 f 進入 s，故瞬時雜訊先被 f 吸收，s 看到的是低通後的訊號。
///
/// 記 e_f = f − a、e_s = s − a、A = α_f + γ、g = γ/A ∈ [0,1)。每個序參數模態是
/// 2×2 線性系統 ė = M e，M = [[−A, γ], [α_s, −α_s]]，特徵值 −λ₁、−λ₂ 皆為負實數：
///   λ₂ = ½(A + α_s + √((A − α_s)² + 4γα_s))，λ₁ = α_f α_s/λ₂，
///   λ₂ ≥ max(A, α_s)，λ₁ ≤ α_f α_s/A ≤ α_s。
///
/// 定理（T-ntf-2ts-*）：
///   1【精確流】一步 = e^{Mh}（Cayley–Hamilton 閉式），故與步長無關：
///     走兩次 h/2 等於走一次 h；係數皆非負，冷啟動時 f、s 單調逼近 a、不過衝。
///   2【快學慢存】冷啟動且 a_i ≠ 0 時 |f_i − a_i| < |s_i − a_i| 恆成立（t > 0）；
///     γ = 0 時 f − a = e^{−α_f t}(f₀ − a)。
///   3【全域 Lyapunov】V = [α_s‖e_f‖² + A‖e_s‖²]/(2(A + α_s)) 滿足
///         V̇ = −α_s A/(A + α_s) · Σ_{i<r}[e_f² − (1+g)e_f e_s + e_s²] − …，
///     方括號的最小特徵值為 (1−g)/2 > 0，於是 V(t) ≤ V(0)·e^{−ct}，
///     c = α_s α_f/(α_f + γ)。二次、徑向無界，故 (f, s) = (a, Πa) 全域指數穩定。
///     精確流使此界對任意步長成立；顯式歐拉則須 h < 2/λ₂。
///   4【序參數歸屬】未進儲存的能量佔比 = `bond_tail_ratio(σ, r)` ≤ δ。
///   5【不變流形】e_f = κ e_s、κ = γ/(A − λ₁) 是精確的慢流形（非 O(ε) 近似），
///     偏離量以 e^{−λ₂ t} 衰減。
/// 對應 eDSL：Slave（fep/edsl.mbt）。

///|
/// 兩時間尺度系統狀態。
pub struct SlaveSys {
  a : Array[Double] // 資料譜（觀測）
  fast : Array[Double] // 快變量 f（自由能學習）
  slow : Array[Double] // 慢變量 s（張量網絡儲存；i ≥ r 恆為 0）
  r : Int32 // 序參數個數（= bond 維度）
  af : Double // 學習率 α_f
  as_ : Double // 吸收率 α_s
  gamma : Double // 儲存對 f 的先驗彈性 γ
  dt : Double // 步長（精確流：只決定取樣間隔）
}

///|
/// 初始化：f = s = 0（冷啟動），序參數個數 r，速率 α_f ≥ α_s。
pub fn SlaveSys::SlaveSys(
  a : Array[Double],
  rank~ : Int32,
  fast~ : Double,
  slow~ : Double,
  dt~ : Double,
  prior~ : Double = 0.0,
) -> SlaveSys {
  let n = a.length()
  if rank < 0 || rank > n {
    abort("SlaveSys: rank must be 0..|a|")
  }
  if !(slow >= 0.0 && fast >= slow && fast > 0.0) {
    abort("SlaveSys: need fast >= slow >= 0 and fast > 0")
  }
  if !(dt > 0.0 && prior >= 0.0) {
    abort("SlaveSys: need dt > 0 and prior >= 0")
  }
  {
    a: a.copy(),
    fast: Array::make(n, 0.0),
    slow: Array::make(n, 0.0),
    r: rank,
    af: fast,
    as_: slow,
    gamma: prior,
    dt,
  }
}

///|
/// 換上新的觀測 `a`、快變量 `fast` 或取樣間隔 `dt`；儲存 s 一律沿用（資料是流進來的）。
pub fn SlaveSys::renew(
  self : SlaveSys,
  a~ : Array[Double] = self.a,
  fast~ : Array[Double] = self.fast,
  dt~ : Double = self.dt,
) -> SlaveSys {
  let n = self.a.length()
  if a.length() != n || fast.length() != n || !(dt > 0.0) {
    abort("SlaveSys::renew: need matching lengths and dt > 0")
  }
  { ..self, a: a.copy(), fast: fast.copy(), dt, }
}

///|
/// 衰減率 (λ₁, λ₂)，λ₁ ≤ λ₂。λ₁ 由乘積 λ₁λ₂ = α_f α_s 求得，避開相減的消去誤差。
pub fn slave_rates(st : SlaveSys) -> (Double, Double) {
  let a = st.af + st.gamma
  let gap = a - st.as_
  let l2 = 0.5 * (a + st.as_ + (gap * gap + 4.0 * st.gamma * st.as_).sqrt())
  (st.af * st.as_ / l2, l2)
}

///|
/// 一步精確流 e^{Mh}（T-ntf-2ts-1）。
pub fn slave_step(st : SlaveSys) -> SlaveSys {
  let (l1, l2) = slave_rates(st)
  let h = st.dt
  let decay = @math.exp(-l2 * h)
  // φ = (e^{−λ₁h} − e^{−λ₂h})/(λ₂ − λ₁)；重根時取極限 h·e^{−λ₁h}
  let gap = l2 - l1
  let phi = @math.exp(-l1 * h) *
    (if gap * h > 0.0 { -@math.expm1(-gap * h) / gap } else { h })
  let ff = decay + phi * (l2 - (st.af + st.gamma))
  let fs = phi * st.gamma
  let sf = phi * st.as_
  let ss = decay + phi * (l2 - st.as_)
  let free = @math.exp(-st.af * h)
  let f = st.fast.copy()
  let s = st.slow.copy()
  for i, a in st.a {
    let ef = st.fast[i] - a
    if i < st.r {
      let es = st.slow[i] - a
      f[i] = a + ff * ef + fs * es
      s[i] = a + sf * ef + ss * es
    } else {
      f[i] = a + free * ef
    }
  }
  { ..st, fast: f, slow: s, }
}

///|
/// 連續執行 steps 步。
pub fn slave_run(st : SlaveSys, steps : Int32) -> SlaveSys {
  let mut cur = st
  for _ in 0..<steps {
    cur = slave_step(cur)
  }
  cur
}

///|
/// 學習誤差 |f − a|_∞（全部模態）。
pub fn slave_learn_error(st : SlaveSys) -> Double {
  let mut m = 0.0
  for i, a in st.a {
    m = @markov.max_err(m, (st.fast[i] - a).abs())
  }
  m
}

///|
/// 儲存誤差 |s − a|_∞（僅序參數模態；其餘不進儲存）。
pub fn slave_store_error(st : SlaveSys) -> Double {
  let mut m = 0.0
  for i in 0..<st.r {
    m = @markov.max_err(m, (st.slow[i] - st.a[i]).abs())
  }
  m
}

///|
/// T-ntf-2ts-3 Lyapunov 函數 V（見檔頭；平衡點處為 0，其餘為正）。
pub fn slave_free_energy(st : SlaveSys) -> Double {
  let a = st.af + st.gamma
  let mut ef2 = 0.0
  let mut es2 = 0.0
  for i, x in st.a {
    let e = st.fast[i] - x
    ef2 = ef2 + e * e
    if i < st.r {
      let d = st.slow[i] - x
      es2 = es2 + d * d
    }
  }
  0.5 * (st.as_ * ef2 + a * es2) / (a + st.as_)
}

///|
/// T-ntf-2ts-3 保證的指數衰減率 c = α_s α_f/(α_f + γ)。
pub fn slave_decay_rate(st : SlaveSys) -> Double {
  st.as_ * st.af / (st.af + st.gamma)
}

///|
/// T-ntf-2ts-3 一步的違反量 max(0, V(t+h) − e^{−ch}·V(t))。
pub fn slave_lyapunov_violation(st : SlaveSys) -> Double {
  let bound = slave_free_energy(st) * @math.exp(-slave_decay_rate(st) * st.dt)
  @markov.max_err(0.0, slave_free_energy(slave_step(st)) - bound)
}

///|
/// T-ntf-2ts-5 慢流形偏離量 |e_f − κ e_s|_∞，κ = γ/(α_f + γ − λ₁)。
pub fn slave_manifold_residual(st : SlaveSys) -> Double {
  let (l1, _) = slave_rates(st)
  // γ = 0 時慢流形為 e_f = 0；此時 A − λ₁ 可能為 0（α_f = α_s），不可相除
  let kappa = if st.gamma > 0.0 {
    st.gamma / (st.af + st.gamma - l1)
  } else {
    0.0
  }
  let mut m = 0.0
  for i in 0..<st.r {
    let ef = st.fast[i] - st.a[i]
    let es = st.slow[i] - st.a[i]
    m = @markov.max_err(m, (ef - kappa * es).abs())
  }
  m
}

///|
/// 由融合層啟動兩時間尺度學習：資料譜 = 層譜，序參數個數 r（夾在 0..=模態數）。
/// 回傳 (系統、未進儲存的能量佔比)。
pub fn slave_from_layer(
  layer : NtfLayer,
  r : Int32,
  af : Double,
  as_ : Double,
  dt : Double,
) -> (SlaveSys, Double) {
  let n = layer.sigma.length()
  let rr = if r < 0 { 0 } else if r > n { n } else { r }
  let st = SlaveSys(layer.sigma, rank=rr, fast=af, slow=as_, dt~)
  (st, bond_tail_ratio(layer.sigma, rr))
}
