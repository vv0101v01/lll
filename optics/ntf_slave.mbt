///|
/// ================================================================
/// 快慢奴役學習（fast–slow slaving）· 模態分解的兩時間尺度擴展
/// ---------------------------------------------------------------
/// 觀察（本專案前幾輪已量測）：兩條通道解决同一件事，但速度與容量相反——
///   * **自由能最小化**（範疇3）：把每個模態朝資料譜 a 拉，速率快（α_f），
///     但收縮使容量不足（T-ntf-4）；
///   * **張量網絡儲存**（範疇1，正交投影 + bond 截斷）：容量守恆、無損，
///     但只能以慢速率（α_s）吸收，且**只儲存 r 個序參數**。
/// 於是做模態分解：前 r 個模態是**慢變量（序參數 order parameters）**，
/// 其餘模態是**快變量**——它們沒有自己的長期動力學，被序參數「役使」
/// （synergetics: slaving principle）。融合層因此擴展為兩時間尺度系統：
///
///   i < r（序參數，慢）:  ds_i/dt = −α_s (s_i − a_i)          … 張量網絡儲存
///                         df_i/dt = −α_f (f_i − s_i)          … 自由能被儲存役使
///   i ≥ r（被役使，快）:  ds_i/dt = 0        （不進儲存 = 商空間截斷，A3）
///                         df_i/dt = −α_f f_i                   … 自由能學習（衰減）
///
/// 定理（T-ntf-2ts-*）：
///   1【指數收斂】固定 s 時 e(t) = f(t) − s = e₀(1−α_f dt)^t / e^{−α_f t}，
///     故快變量以速率 α_f 收斂（測試以比對解析衰減核對）。
///   2【絕熱消去與誤差界】準穩態誤差
///         |f − s|_∞ ≤ (α_s/α_f)·‖s − a‖_∞ = O(ε)，ε := α_s/α_f；
///     即快變量「被慢變量役使」到 O(ε) 精度，α_f 加倍 ⇒ 誤差減半。
///   3【Lyapunov 下降】F(f,s) = ½Σ_{i<r}(f_i−s_i)² + ½Σ_{i<r}(s_i−a_i)²
///         + ½Σ_{i≥r} f_i² 滿足 dF/dt = −α_f[Σ_{i<r}(f−s)² + Σ_{i≥r}f²]
///         − α_s Σ_{i<r}(s−a)² ≤ 0（Euler 小步長下離散亦單調不增）。
///   4【序參數歸屬】被役使模態之能量佔比 Σ_{i≥r}σ_i²/Σσ_i² ≤ δ
///     （即 δ-截斷所保證之界），故「序參數個數 r = bond 維度」有譜依據。
///   5【吸引流形】絕熱流形 M_ε = { f_i = s_i + (α_s/α_f)(s_i − a_i) , i < r }
///     為吸引集：實際一步後之偏離 ≤ |α_s²/α_f|·|s−a|·dt + O(dt²)。
/// 對應 eDSL：e_ntf_slave（fep/edsl3.mbt 語法十八，高階）。

///|
/// 兩時間尺度系統狀態。
pub struct SlaveSys {
  a : Array[Double] // 資料譜（觀測）
  fast : Array[Double] // 快變量 f（自由能學習）
  slow : Array[Double] // 慢變量 s（張量網絡儲存；i ≥ r 恆為 0）
  r : Int32 // 序參數個數（= bond 維度）
  af : Double // 快速率 α_f
  as_ : Double // 慢速率 α_s
  dt : Double // 步長
}

///|
/// 初始化：f = s = 0（全冷啟動），序參數個數 r，速率 α_f ≫ α_s。
pub fn SlaveSys::SlaveSys(
  a : Array[Double],
  rank~ : Int32,
  fast~ : Double,
  slow~ : Double,
  dt~ : Double,
) -> SlaveSys {
  let n = a.length()
  if rank < 0 || rank > n {
    abort("SlaveSys: rank must be 0..|a|")
  }
  if !(slow >= 0.0 && fast >= slow && dt > 0.0) {
    abort("SlaveSys: need fast >= slow >= 0 and dt > 0")
  }
  {
    a: a.copy(),
    fast: Array::make(n, 0.0),
    slow: Array::make(n, 0.0),
    r: rank,
    af: fast,
    as_: slow,
    dt,
  }
}

///|
/// 設定初始快變量（測試與實驗用；慢變量與資料譜不動）。
pub fn slave_seed(st : SlaveSys, fast0 : Array[Double]) -> SlaveSys {
  if fast0.length() != st.a.length() {
    abort("slave_seed: length mismatch")
  }
  SlaveSys::{
    a: st.a,
    fast: Array::makei(fast0.length(), fn(i) { fast0[i] }),
    slow: st.slow,
    r: st.r,
    af: st.af,
    as_: st.as_,
    dt: st.dt,
  }
}

///|
/// 一步顯式歐拉（兩時間尺度耦合）。
pub fn slave_step(st : SlaveSys) -> SlaveSys {
  let n = st.a.length()
  let f = Array::makei(n, fn(i) { st.fast[i] })
  let s = Array::makei(n, fn(i) { st.slow[i] })
  for i in 0..<n {
    if i < st.r {
      // 慢：張量儲存以 α_s 吸收資料；快：自由能被儲存役使
      s[i] = s[i] + st.dt * (-st.as_ * (s[i] - st.a[i]))
      f[i] = f[i] + st.dt * (-st.af * (f[i] - s[i]))
    } else {
      // 被役使模態：不進儲存（商空間截斷），自由能使其衰減
      f[i] = f[i] + st.dt * (-st.af * f[i])
    }
  }
  SlaveSys::{
    a: st.a,
    fast: f,
    slow: s,
    r: st.r,
    af: st.af,
    as_: st.as_,
    dt: st.dt,
  }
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
/// T-ntf-2ts-3 Lyapunov 泛函 F（見檔頭定理 3）。
pub fn slave_free_energy(st : SlaveSys) -> Double {
  let n = st.a.length()
  let mut f_sum = 0.0
  for i in 0..<n {
    if i < st.r {
      let e = st.fast[i] - st.slow[i]
      let g = st.slow[i] - st.a[i]
      f_sum = f_sum + 0.5 * e * e + 0.5 * g * g
    } else {
      f_sum = f_sum + 0.5 * st.fast[i] * st.fast[i]
    }
  }
  f_sum
}

///|
/// T-ntf-2ts-3 一步之 Lyapunov 違反量 max(0, F' − F)。
pub fn slave_lyapunov_violation(st : SlaveSys) -> Double {
  let f0 = slave_free_energy(st)
  let f1 = slave_free_energy(slave_step(st))
  if f1 > f0 {
    f1 - f0
  } else {
    0.0
  }
}

///|
/// 役使誤差 |f − s|_∞（僅序參數模態；被役使模態之 s 恆為 0）。
pub fn slave_error(st : SlaveSys) -> Double {
  let mut m = 0.0
  for i in 0..<st.r {
    let e = (st.fast[i] - st.slow[i]).abs()
    if e > m || e.is_nan() {
      m = e
    }
  }
  m
}

///|
/// T-ntf-2ts-2 絕熱消去誤差界 ε·‖s − a‖_∞，ε = α_s/α_f。
pub fn slave_adiabatic_bound(st : SlaveSys) -> Double {
  if st.af <= 0.0 {
    return 1.0e300
  }
  let mut m = 0.0
  for i in 0..<st.r {
    let d = (st.slow[i] - st.a[i]).abs()
    if d > m || d.is_nan() {
      m = d
    }
  }
  st.as_ / st.af * m
}

///|
/// T-ntf-2ts-5 吸引流形 M_ε 之偏離量：
/// |f − s − ε(s − a)|_∞（ε = α_s/α_f）；準穩態時應 ≤ O(dt)。
pub fn slave_manifold_residual(st : SlaveSys) -> Double {
  if st.af <= 0.0 {
    return 1.0e300
  }
  let eps = st.as_ / st.af
  let mut m = 0.0
  for i in 0..<st.r {
    let pred = st.slow[i] + eps * (st.slow[i] - st.a[i])
    let d = (st.fast[i] - pred).abs()
    if d > m || d.is_nan() {
      m = d
    }
  }
  m
}

///|
/// T-ntf-2ts-4 被役使模態之能量佔比 Σ_{i≥r}σ_i²/Σσ_i²（0 當總能量為 0）。
pub fn slaved_energy_share(sigma : Array[Double], r : Int32) -> Double {
  let n = sigma.length()
  let mut tot = 0.0
  let mut tail = 0.0
  for i in 0..<n {
    let e = sigma[i] * sigma[i]
    tot = tot + e
    if i >= r {
      tail = tail + e
    }
  }
  if tot <= 0.0 {
    0.0
  } else {
    tail / tot
  }
}

///|
/// 由融合層啟動兩時間尺度學習：資料譜 = 層譜（含幾何尾巴）。
/// `r` 為**序參數個數**（≤ 層模態數）。常見取法為取較少之序參數
/// （例如 bond 維度的一半）以觀察其餘模態被役使；取 r = n 則無役使
/// （`slaved_energy_share` = 0），此為退化情形，勿誤讀為「無需奴役」。
/// 回傳 (系統、被役使能量佔比)。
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
  (st, slaved_energy_share(layer.sigma, rr))
}
