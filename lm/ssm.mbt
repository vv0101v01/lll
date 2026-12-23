///|
/// ================================================================
/// ⑧ 驚奇度門控 SSM × 慢層粗粒化槽庫 × 多層 BSR 殘差堆疊（第五輪）
/// ---------------------------------------------------------------
/// 第四輪的 leaky 狀態使用了「固定遺忘因子 ρ」。第五輪廢除固定值，
/// 改為三層結構（Ssm5）：
///   (1) 驚奇度門控（快層動態門控）：
///         s̄_t = ema·s̄_{t−1} + (1−ema)·surp_t      （驚奇度平滑）
///         g_t = σ((s̄_t − s0)/τ_s)                   （門：高驚奇 → 開）
///         ρ_t = ρ_min + (ρ_max − ρ_min)·(1 − g_t)   （動態遺忘）
///       surp_t = −ln p(tok_t | μ_{t−1})（@fep.surprisal 之同式；
///       以混合似然評估，見 pretrain 的 pass B）。
///       每層狀態以 `state_step_rho`（@sheaf.bsr 稀疏 matvec＋動態 ρ 修正）
///       遞推：與 v4 `state_step` 在 ρ_t ≡ ρ 時逐位等價。
///   (2) 慢層粗粒化槽庫（SlotBank）：
///         分割 π : {0..H−1} → {0..K−1}（@ops.mk_partition）
///         商核 Ḡ = @ops.coarsen_kernel(T, π)（K×K）
///         粗粒化缺陷 r(T, π) = @ops.coarsening_residual(T, π)（lumpability 審計）
///         每步：z = π_*(μ)（槽質量）→ 駐留 m ← λ·m + (1−λ)·z
///               → 槽預測 z' = m·Ḡ（@markov.pushforward）
///               → 提升 lift[h] = z'[π(h)] / |π(h)|
///               → μ ← (1−w_slot)·μ + w_slot·lift
///   (3) 多層 BSR 殘差堆疊（L = 2..4 層；ResNet 式）：
///         z_1 = u；acc = u
///         for l in 0..<L:
///           h_l = state_step_rho(layer_l, z_l, ρ_t)
///           r_l = h_l − z_l（層殘差）；acc += r_l（@fep.axpy_into 就地）；
///           z_{l+1} ← h_l（下一層輸入=前一層輸出，機率分佈、非負）
///         μ = normalize(acc)
///       ∑r_l 有界（|r_l|₁ ≤ 2）→ 不爆炸。L=1、w_slot=0 時堆疊退化
///       為單層（與 v4 等價）。層間緩衝（z/acc/r）跨步重用（zero-copy：
///       `physical_equal` 見證，步內以 @fep.axpy_into 就地累加）。
/// 不變量（ssm_test.mbt）：
///   T-lm-ssm-1 動態 ρ：ρ_t ∈ [ρ_min, ρ_max]，驚奇度升高 ⇒ ρ_t 下降（單調）。
///   T-lm-ssm-2 靜態極限：state_step_rho(d,u,ρ) == state_step(d,u)（<1e-15）。
///   T-lm-ssm-3 堆疊退化：L=1、bank=None 時 ssm5_step == 單層 v4 遞推。
///   T-lm-ssm-4 槽庫：質量守恆、defect = @ops.coarsening_residual 一致、edsl 快慢等價。
///   T-lm-ssm-5 zero-copy：緩衝跨步不重新配置（physical_equal）。
/// ================================================================

///|
/// 驚奇度門控參數（快層動態遺忘）。
pub struct GateCfg {
  rho_min : Double // 高驚奇（g→1）時遺忘下限
  rho_max : Double // 低驚奇（g→0）時遺忘上限
  s0 : Double // 驚奇門檻（nats）
  tau_s : Double // 門寬
  ema : Double // 驚奇度 EMA 平滑係數
}

///|
/// 省略的參數取預設值；不合法的組合即中止。
pub fn GateCfg::GateCfg(
  rho_min~ : Double = 0.02,
  rho_max~ : Double = 0.25,
  s0~ : Double = 3.0,
  tau_s~ : Double = 0.75,
  ema~ : Double = 0.9,
) -> GateCfg {
  guard 0.0 <= rho_min && rho_min <= rho_max && rho_max <= 1.0 else {
    abort("GateCfg: need 0 <= rho_min <= rho_max <= 1")
  }
  guard tau_s > 0.0 && ema >= 0.0 && ema <= 1.0 else {
    abort("GateCfg: need tau_s > 0 and ema in [0, 1]")
  }
  { rho_min, rho_max, s0, tau_s, ema, }
}

///|
fn sigmoid_d(x : Double) -> Double {
  let e = @math.exp(-x)
  1.0 / (1.0 + e)
}

///|
/// 驚奇度門：給定平滑驚奇度 s̄ 回傳 (g, ρ_t)。
pub fn surprise_gate(gc : GateCfg, sbar : Double) -> (Double, Double) {
  let g = sigmoid_d((sbar - gc.s0) / gc.tau_s)
  let rho = gc.rho_min + (gc.rho_max - gc.rho_min) * (1.0 - g)
  (g, rho)
}

///|
/// 非負化＋歸一（總和 ≤ 0 時退回均勻）；含 NaN 時整列 NaN。
fn norm_mu(v : Array[Double]) -> Array[Double] {
  let n = v.length()
  let out = Array::make(n, 0.0)
  let mut z = 0.0
  for i in 0..<n {
    let x = if v[i] <= 0.0 { 0.0 } else { v[i] }
    out[i] = x
    z = z + x
  }
  if z <= 1.0e-300 {
    let u = 1.0 / n.to_double()
    for i in 0..<n {
      out[i] = u
    }
  } else {
    for i in 0..<n {
      out[i] = out[i] / z
    }
  }
  out
}

///|
/// 一步狀態遞推（動態遺忘 ρ_t）：與 v4 `state_step` 同式，但 ρ → ρ_t。
/// 修正項：A₁(ρ_t) = A₁(ρ) + (ρ_t−ρ)I；C₁ 與 B₂C₁ 隨 c₁ = 1−ρ_t 變動。
/// ρ_t = d.rho 時與 `state_step` 逐位等價（T-lm-ssm-2）。
pub fn state_step_rho(
  d : StateDyn,
  u : Array[Double],
  rho_t : Double,
) -> Array[Double] {
  let h = d.hsz
  if u.length() != h {
    abort("state_step_rho: input dim mismatch")
  }
  let x = zeros_v(2 * h)
  for i in 0..<h {
    x[i] = d.xf[i]
    x[h + i] = d.xs[i]
  }
  let ax = @sheaf.bsr_matvec(d.ab, x)
  let drho = rho_t - d.rho
  let c1 = 1.0 - rho_t
  let cs = 1.0 - d.rho_slow
  let out = zeros_v(h)
  let nx1 = zeros_v(h)
  let nx2 = zeros_v(h)
  let mut z = 0.0
  for i in 0..<h {
    let y1 = ax[i] + drho * d.xf[i] + c1 * u[i]
    let n2 = ax[h + i] + cs * drho * d.xf[i] + cs * c1 * u[i]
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
/// 慢層粗粒化槽庫：H 狀態 → K 槽（分割 π）、商核 Ḡ、駐留質量。
pub struct SlotBank {
  hsz : Int32
  k : Int32
  part : @ops.Partition // 分割 π（@ops.mk_partition）
  gbar : @markov.Kernel // 商核 Ḡ = @ops.coarsen_kernel(T, π)
  defect : Double // 粗粒化缺陷 @ops.coarsening_residual(T, π)
  inv_sz : Array[Double] // 1/|c|（槽大小倒數）
  lam : Double // 槽質量遺忘
  w_slot : Double // 槽回憶混合權
  mut mass : Array[Double] // K 槽駐留質量
}

///|
/// 建槽庫：class_of（H 長）定義槽分割；tk 為 H×H 過渡核（行隨機）。
pub fn slot_bank_new(
  hsz : Int32,
  k : Int32,
  class_of : Array[Int32],
  tk : @markov.Kernel,
  lam : Double,
  w_slot : Double,
) -> SlotBank {
  if tk.rows != hsz || tk.cols != hsz {
    abort("slot_bank_new: tk must be hsz×hsz")
  }
  let part = @ops.Partition(class_of)
  let gbar = @ops.coarsen_kernel(tk, part)
  let defect = @ops.coarsening_residual(tk, part)
  let inv_sz = Array::make(k, 0.0)
  for c in 0..<k {
    let sz = @ops.class_size(part, c)
    inv_sz[c] = if sz > 0 { 1.0 / sz.to_double() } else { 0.0 }
  }
  let mass = Array::make(k, 1.0 / k.to_double())
  SlotBank::{ hsz, k, part, gbar, defect, inv_sz, lam, w_slot, mass, }
}

///|
/// 槽質量推前 π_*(μ)（快路徑：O(H)）。
pub fn slot_push(sb : SlotBank, mu : Array[Double]) -> Array[Double] {
  let z = Array::make(sb.k, 0.0)
  for h in 0..<sb.hsz {
    let c = sb.part.class_of[h]
    z[c] = z[c] + mu[h]
  }
  z
}

///|
/// 槽步（快路徑）：回傳 (lift: H 維, 槽預測: K 維)。
pub fn slot_bank_step(sb : SlotBank, mu : Array[Double]) -> Array[Double] {
  let z = slot_push(sb, mu)
  let m_new = Array::make(sb.k, 0.0)
  let mut mz = 0.0
  for c in 0..<sb.k {
    let v = sb.lam * sb.mass[c] + (1.0 - sb.lam) * z[c]
    m_new[c] = v
    mz = mz + v
  }
  if mz > 0.0 {
    for c in 0..<sb.k {
      m_new[c] = m_new[c] / mz
    }
  }
  sb.mass = m_new
  // 槽預測 z'[c2] = Σ_c m[c]·Ḡ(c, c2)（列向量 × 商核）
  let pred = Array::make(sb.k, 0.0)
  for c2 in 0..<sb.k {
    let mut acc = 0.0
    for c in 0..<sb.k {
      acc = acc + m_new[c] * @markov.at(sb.gbar, c, c2)
    }
    pred[c2] = acc
  }
  // 提升 lift[h] = pred[π(h)] / |π(h)|
  let lift = Array::make(sb.hsz, 0.0)
  for h in 0..<sb.hsz {
    let c = sb.part.class_of[h]
    lift[h] = pred[c] * sb.inv_sz[c]
  }
  lift
}

///|
/// 槽步（eDSL 見證路徑）：以 @ops.push_partition 與 @markov.pushforward
/// 重算同一語意，供與快路徑等值審計（T-lm-ssm-4）。
pub fn slot_bank_step_edsl(sb : SlotBank, mu : Array[Double]) -> Array[Double] {
  let mu_k = @markov.Kernel::flat(
    rows=1,
    cols=sb.hsz,
    Array::makei(sb.hsz, fn(i) { mu[i] }),
  )
  let z = @ops.push_partition(mu_k, sb.part)
  let m_new = Array::make(sb.k, 0.0)
  let mut mz = 0.0
  for c in 0..<sb.k {
    let v = sb.lam * sb.mass[c] + (1.0 - sb.lam) * @markov.at(z, 0, c)
    m_new[c] = v
    mz = mz + v
  }
  if mz > 0.0 {
    for c in 0..<sb.k {
      m_new[c] = m_new[c] / mz
    }
  }
  let mm = @markov.Kernel::flat(
    rows=1,
    cols=sb.k,
    Array::makei(sb.k, fn(c) { m_new[c] }),
  )
  let pred = @markov.pushforward(mm, sb.gbar)
  let lift = Array::make(sb.hsz, 0.0)
  for h in 0..<sb.hsz {
    let c = sb.part.class_of[h]
    lift[h] = @markov.at(pred, 0, c) * sb.inv_sz[c]
  }
  lift
}

///|
pub fn slot_bank_reset(sb : SlotBank) -> Unit {
  for c in 0..<sb.k {
    sb.mass[c] = 1.0 / sb.k.to_double()
  }
}

///|
/// 決定性 k-means 分槽：對 hsz 個中心向量（cent_flat: hsz×dim）聚成 k 槽。
/// 初始＝最遠點（farthest-point：首中心 0，次中心取與已選集合最大 cos 最小者）；
/// 每輪指派（cos 最大＋平手 jitter）→ 重算質心；5 輪。
pub fn slot_partition_kmeans(
  cent_flat : Array[Double],
  hsz : Int32,
  dim : Int32,
  k : Int32,
) -> Array[Int32] {
  let kk = if k > hsz { hsz } else { k }
  // 最遠點初始中心（確定性）
  let maxsim = Array::make(hsz, -1.0e300)
  let init_idx = Array::make(kk, 0)
  for c in 0..<kk {
    let mut pick = 0
    if c == 0 {
      pick = 0
    } else {
      let mut best = -1.0e300
      for h in 0..<hsz {
        let score = -maxsim[h]
        if score > best {
          best = score
          pick = h
        }
      }
    }
    init_idx[c] = pick
    for h in 0..<hsz {
      let mut ip = 0.0
      for j in 0..<dim {
        ip = ip + cent_flat[h * dim + j] * cent_flat[pick * dim + j]
      }
      if ip > maxsim[h] {
        maxsim[h] = ip
      }
    }
  }
  let cent = Array::makei(kk, fn(c) {
    Array::makei(dim, fn(j) { cent_flat[init_idx[c] * dim + j] })
  })
  let assign = Array::make(hsz, 0)
  for _it in 0..<5 {
    for h in 0..<hsz {
      let mut bi = 0
      let mut bs = -1.0e300
      for c in 0..<kk {
        let mut ip = 0.0
        for j in 0..<dim {
          ip = ip + cent_flat[h * dim + j] * cent[c][j]
        }
        let jit = ((h * 131 + c * 17) % 997).to_double() * 1.0e-9
        let s = ip + jit
        if s > bs {
          bs = s
          bi = c
        }
      }
      assign[h] = bi
    }
    for c in 0..<kk {
      let acc = Array::make(dim, 0.0)
      let mut cnt = 0
      for h in 0..<hsz {
        if assign[h] == c {
          cnt = cnt + 1
          for j in 0..<dim {
            acc[j] = acc[j] + cent_flat[h * dim + j]
          }
        }
      }
      if cnt > 0 {
        let mut n2 = 0.0
        for j in 0..<dim {
          n2 = n2 + acc[j] * acc[j]
        }
        let nn = n2.sqrt()
        if nn > 1.0e-12 {
          for j in 0..<dim {
            cent[c][j] = acc[j] / nn
          }
        }
      }
    }
  }
  assign
}

///|
/// 由 Tᵀ（tt）建槽庫：以每狀態的過渡分佈（T 的列，H 維）做 k-means 分 K 槽，
/// 槽間核 ＝ @ops.coarsen_kernel(T, π)（商核）；缺陷 ＝ @ops.coarsening_residual。
/// tt[j*hsz+i] = T[i][j]（v4 佈局）。K 大於 hsz 時夾到 hsz（避免空槽分走質量）。
pub fn slot_bank_from_tt(
  hsz : Int32,
  k : Int32,
  tt : Array[Double],
  lam : Double,
  w_slot : Double,
) -> SlotBank? {
  if tt.length() != hsz * hsz || k < 1 {
    return None
  }
  // T 的列（每狀態的過渡分佈）作特徵（dim = hsz）
  let cent_flat = Array::make(hsz * hsz, 0.0)
  for i in 0..<hsz {
    for j in 0..<hsz {
      cent_flat[i * hsz + j] = tt[j * hsz + i]
    }
  }
  let kk = if k > hsz { hsz } else { k }
  let class_of = slot_partition_kmeans(cent_flat, hsz, hsz, kk)
  let tk = @markov.Kernel::flat(rows=hsz, cols=hsz, cent_flat)
  Some(slot_bank_new(hsz, kk, class_of, tk, lam, w_slot))
}

///|
/// 多層 BSR 殘差堆疊＋驚奇度門控＋慢層槽庫（第五輪狀態機）。
pub struct Ssm5 {
  hsz : Int32
  l : Int32 // 層數（2..4 常態；1 = 單層）
  gc : GateCfg
  layers : Array[StateDyn] // L 層 StateDyn（各含 BSR）
  bank : SlotBank? // 慢層槽庫（可無）
  mut surp_ema : Double
  mut rho_last : Double
  mut steps : Int32
  mut last_res : Double // 層殘差（最近一步）：½‖acc − u‖₁（正規化前）
  acc : Array[Double] // 層殘差累加緩衝（zero-copy 重用）
  zbuf : Array[Double] // 層輸入殘差緩衝
  rbuf : Array[Double] // 層殘差緩衝
}

///|
/// 建 Ssm5：L 層以同一 Tᵀ（tt）與 (rho_slow, w_slow, mix, gamma) 建立；
/// 初始 ρ 取 gc.rho_max（實際由門控動態覆蓋）。
pub fn ssm5_new(
  hsz : Int32,
  l : Int32,
  gc : GateCfg,
  rho_slow : Double,
  w_slow : Double,
  mix : Double,
  gamma : Double,
  tt : Array[Double],
  bs_hint : Int32,
  bank : SlotBank?,
) -> Ssm5 {
  let ll = if l < 1 { 1 } else { l }
  let layers : Array[StateDyn] = []
  for _li in 0..<ll {
    layers.push(
      state_dyn_new(hsz, gc.rho_max, rho_slow, w_slow, mix, gamma, tt, bs_hint),
    )
  }
  let zeros = Array::make(hsz, 0.0)
  Ssm5::{
    hsz,
    l: ll,
    gc,
    layers,
    bank,
    surp_ema: gc.s0,
    rho_last: gc.rho_max,
    steps: 0,
    last_res: 0.0,
    acc: Array::makei(hsz, fn(i) { zeros[i] }),
    zbuf: Array::makei(hsz, fn(i) { zeros[i] }),
    rbuf: Array::makei(hsz, fn(i) { zeros[i] }),
  }
}

///|
/// 一步 Ssm5：u（H 維輸入分佈）＋ surp（驚奇度）→ μ（H 維歸一）。
/// 快層動態 ρ_t；L 層殘差堆疊；槽庫（若有）。
pub fn ssm5_step(d : Ssm5, u : Array[Double], surp : Double) -> Array[Double] {
  let h = d.hsz
  if u.length() != h {
    abort("ssm5_step: input dim mismatch")
  }
  // 驚奇度 EMA → 門 → 動態 ρ_t
  d.surp_ema = d.gc.ema * d.surp_ema + (1.0 - d.gc.ema) * surp
  let (_g, rho_t) = surprise_gate(d.gc, d.surp_ema)
  d.rho_last = rho_t
  d.steps = d.steps + 1
  // 殘差堆疊（zero-copy：zbuf/acc/rbuf 重用）
  for i in 0..<h {
    d.zbuf[i] = u[i]
    d.acc[i] = u[i]
  }
  // 層殘差堆疊：第 l 層輸入 = 前一層輸出（機率分佈、非負），
  // 層殘差 r_l = h_l − z_l 累加進 acc（@fep.axpy_into 就地）；z_{l+1} ← h_l。
  // 與 ResNet 同構；∑r_l 有界（|r_l|₁ ≤ 2）→ 不爆炸。
  for li in 0..<d.l {
    let hl = state_step_rho(d.layers[li], d.zbuf, rho_t)
    for i in 0..<h {
      d.rbuf[i] = hl[i] - d.zbuf[i]
    }
    @fep.axpy_into(1.0, d.rbuf, d.acc)
    for i in 0..<h {
      d.zbuf[i] = hl[i]
    }
  }
  // 層殘差量：½‖acc − u‖₁（= 堆疊改寫輸入的質量；有界 [0, L]）
  let mut rd = 0.0
  for i in 0..<h {
    rd = rd + (d.acc[i] - u[i]).abs()
  }
  d.last_res = rd * 0.5
  let mut out = norm_mu(d.acc)
  match d.bank {
    Some(sb) =>
      if sb.w_slot > 0.0 {
        let lift = slot_bank_step(sb, out)
        let mixv = Array::make(h, 0.0)
        for i in 0..<h {
          mixv[i] = (1.0 - sb.w_slot) * out[i] + sb.w_slot * lift[i]
        }
        out = norm_mu(mixv)
      }
    None => ()
  }
  out
}

///|
/// 重設 Ssm5（層、槽庫、EMA、計數）。
pub fn ssm5_reset(d : Ssm5) -> Unit {
  for li in 0..<d.l {
    state_reset(d.layers[li])
  }
  match d.bank {
    Some(sb) => slot_bank_reset(sb)
    None => ()
  }
  d.surp_ema = d.gc.s0
  d.rho_last = d.gc.rho_max
  d.steps = 0
  d.last_res = 0.0
  for i in 0..<d.hsz {
    d.acc[i] = 0.0
    d.zbuf[i] = 0.0
    d.rbuf[i] = 0.0
  }
}

///|
/// 複製 Ssm5（狀態向量獨立；矩陣/BSR/槽庫分割共享唯讀；槽庫質量複製）。
pub fn ssm5_clone(d : Ssm5) -> Ssm5 {
  let layers = Array::makei(d.l, fn(li) { state_dyn_clone(d.layers[li]) })
  let bank = match d.bank {
    Some(sb) => {
      let m2 = Array::makei(sb.k, fn(c) { sb.mass[c] })
      Some(SlotBank::{
        hsz: sb.hsz,
        k: sb.k,
        part: sb.part,
        gbar: sb.gbar,
        defect: sb.defect,
        inv_sz: sb.inv_sz,
        lam: sb.lam,
        w_slot: sb.w_slot,
        mass: m2,
      })
    }
    None => None
  }
  Ssm5::{
    hsz: d.hsz,
    l: d.l,
    gc: d.gc,
    layers,
    bank,
    surp_ema: d.surp_ema,
    rho_last: d.rho_last,
    steps: d.steps,
    last_res: d.last_res,
    acc: Array::makei(d.hsz, fn(i) { d.acc[i] }),
    zbuf: Array::makei(d.hsz, fn(i) { d.zbuf[i] }),
    rbuf: Array::makei(d.hsz, fn(i) { d.rbuf[i] }),
  }
}

///|
/// 堆疊審計：回傳 (每層 BSR 殘差最大值, 層間串聯結合律殘差 @ops.series_associative_residual,
/// zero-copy 視圖殘差 @sheaf.ZView)。
pub fn ssm5_audit(d : Ssm5) -> (Double, Double, Double) {
  let n = 2 * d.hsz
  let x = Array::makei(n, fn(i) { 1.0 / (i + 1).to_double() })
  let mut bsr_max = 0.0
  for li in 0..<d.l {
    let r = @sheaf.bsr_residual(d.layers[li].series.a, n, d.layers[li].ab.bs, x)
    if r > bsr_max || r.is_nan() {
      bsr_max = r
    }
  }
  // 層間結合律（@ops.series_associative_residual）：以第 0 層的 (s1,s2) 與第 1 層 s1 見證
  let od = if d.l >= 2 {
    @ops.series_associative_residual(
      d.layers[0].s1,
      d.layers[0].s2,
      d.layers[1].s1,
    )
  } else {
    @ops.series_associative_residual(
      d.layers[0].s1,
      d.layers[0].s2,
      d.layers[0].s1,
    )
  }
  // zero-copy 視圖（@sheaf.ZView）：acc 緩衝上的偏移視圖
  let zv = @sheaf.ZView(d.acc, off=0, len=d.hsz)
  let zr = @sheaf.zview_readslice_residual(zv).max(
    @sheaf.zview_compose_residual(zv, 0, if d.hsz > 1 { d.hsz - 1 } else { 1 }),
  )
  (bsr_max, od, zr)
}
