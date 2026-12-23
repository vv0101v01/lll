///|
/// ---------------- 範疇2：拉回預測誤差與散度反饋（動態系統反饋） ----------------
/// 反饋環：先驗 μ、似然 o、後驗提案 q；橋接路徑
///     p_τ(x|y) ∝ p(x|y)^τ · q(x)^(1−τ)，τ ∈ [0,1]（τ=0 為 q、τ=1 為後驗）。
/// 定理：
///   T2-fb-1 τ=1 橋接 = 精確後驗（與 T2-ex 精確性閉環）。
///   T2-fb-2 橋恆等式：E_{y∼ν}[KL(p_y‖q)] = H(μ) + KL(μ‖q) − H(X|Y)（散度反饋守恆）。
///   T2-fb-3 τ↑1 收斂：橋接 → 精確後驗（拉回誤差 → 0；τ=1 精確）。

///|
pub struct FeedbackLoop {
  d : ExactBayes
  q : @markov.Kernel // 1×X 提案（τ<1 時零支撐以 eps 下限保護）
}

///|
pub fn FeedbackLoop::FeedbackLoop(
  d : ExactBayes,
  guess~ : @markov.Kernel,
) -> FeedbackLoop {
  if guess.rows != 1 || guess.cols != d.x || !@markov.is_stochastic(guess) {
    abort("FeedbackLoop: guess must be a Dist on X")
  }
  { d, q: guess, }
}

///|
/// 橋接分佈 p_τ(·|y)（1×X）；以對數權重穩定歸一化。
pub fn fb_post_tau(l : FeedbackLoop, tau : Double, y : Int32) -> @markov.Kernel {
  let p = ex_post(l.d, y)
  let eps = 1.0e-300
  let mut m = -1.0e300
  let raw = Array::make(l.d.x, 0.0)
  for x in 0..<l.d.x {
    let px = @markov.at(p, 0, x)
    let qx = @markov.at(l.q, 0, x)
    let lw = tau * @math.ln(if px <= eps { eps } else { px }) +
      (1.0 - tau) * @math.ln(if qx <= eps { eps } else { qx })
    raw[x] = lw
    if lw > m {
      m = lw
    }
  }
  let mut z = 0.0
  for x in 0..<l.d.x {
    raw[x] = @math.exp(raw[x] - m)
    z = z + raw[x]
  }
  @markov.Kernel::dist(l.d.x, fn(x) { raw[x] / z })
}

///|
/// T2-fb-1：‖p_τ=1(·|y) − 後驗(·|y)‖（應為 0）。
pub fn fb_bridge_residual(l : FeedbackLoop, y : Int32) -> Double {
  fb_pullback_residual(l, 1.0, y)
}

///|
/// 橋恆等式右式：H(μ) + KL(μ‖q) − H(X|Y)。
pub fn fb_bridge_rhs(l : FeedbackLoop) -> Double {
  let o = l.d.o
  let nu = ex_predict(l.d)
  let mut hxy = 0.0
  for x in 0..<l.d.x {
    for y in 0..<l.d.y {
      let w = @markov.at(l.d.mu, 0, x) * @markov.at(o, x, y)
      if w > 1.0e-300 || w.is_nan() {
        hxy = hxy -
          w *
          @math.ln(
            @markov.at(l.d.mu, 0, x) *
            @markov.at(o, x, y) /
            @markov.at(nu, 0, y),
          )
      }
    }
  }
  let mut hmu = 0.0
  for x in 0..<l.d.x {
    let mx = @markov.at(l.d.mu, 0, x)
    if mx > 1.0e-300 || mx.is_nan() {
      hmu = hmu - mx * @math.ln(mx)
    }
  }
  hmu + @markov.kl(l.d.mu, l.q) - hxy
}

///|
/// 橋恆等式左式：E_{y∼ν}[KL(p_y‖q)]。
pub fn fb_bridge_lhs(l : FeedbackLoop) -> Double {
  let nu = ex_predict(l.d)
  let mut acc = 0.0
  for y in 0..<l.d.y {
    let w = @markov.at(nu, 0, y)
    if w.is_nan() {
      return w // ex_post 無法在 NaN 質量上建分佈
    }
    if w > 1.0e-300 {
      acc = acc + w * @markov.kl(ex_post(l.d, y), l.q)
    }
  }
  acc
}

///|
/// T2-fb-3 殘差：‖p_τ(·|y) − 後驗(·|y)‖（τ ↑ 1 → 0）。
pub fn fb_pullback_residual(
  l : FeedbackLoop,
  tau : Double,
  y : Int32,
) -> Double {
  @markov.max_diff(fb_post_tau(l, tau, y), ex_post(l.d, y))
}

///|
/// ===== 三空間特化（普適定理置換：T2-fb-1..3 → 正交／對偶／商） =====
///   [正交空間] T2-fb-4 `fb_orth_check`：條件期望算子 E[·|Y]、E[·|X] 於
///     聯合 L²(μ·o) 上為正交投影——冪等、自伴、殘差 ⊥ 像（投影定理）。
///   [對偶空間] T2-fb-5 `fb_dual_check`：塔性配對 E_y⟨p_y, f⟩ = ⟨μ, f⟩、
///     推前配對 ⟨ν, g⟩ = ⟨μ, o·g⟩，與橋恆等式（左＝右）三則。
///   [商空間]   T2-fb-6 `fb_quot_check`：τ=1 橋接商去提案——
///     任意 q₁, q₂ 同值（q 等價類良定）且 = 精確後驗；τ<1 依賴見證。

///|
/// 聯合分佈表 p(x,y) = μ(x)·o(x,y)（1×(x·y) 主序）。
fn joint_table(mu : @markov.Kernel, o : @markov.Kernel) -> Array[Double] {
  Array::makei(mu.cols * o.cols, fn(t) {
    @markov.at(mu, 0, t / o.cols) * @markov.at(o, t / o.cols, t % o.cols)
  })
}

///|
/// E[f|Y]：posterior 加權（回傳 x·y 主序表）。
fn cond_exp_y(d : ExactBayes, f : Array[Double]) -> Array[Double] {
  let ysz = d.y
  Array::makei(d.x * ysz, fn(t) {
    let y = t % ysz
    let mut s = 0.0
    for x2 in 0..<d.x {
      s = s + f[x2 * ysz + y] * @markov.at(ex_post(d, y), 0, x2)
    }
    s
  })
}

///|
/// E[f|X]：似然加權（回傳 x·y 主序表）。
fn cond_exp_x(d : ExactBayes, f : Array[Double]) -> Array[Double] {
  let ysz = d.y
  Array::makei(d.x * ysz, fn(t) {
    let x = t / ysz
    let mut s = 0.0
    for y2 in 0..<ysz {
      s = s + f[x * ysz + y2] * @markov.at(d.o, x, y2)
    }
    s
  })
}

///|
/// 加權內積 ⟨f, g⟩_p（p 為聯合表）。
fn joint_ip(p : Array[Double], f : Array[Double], g : Array[Double]) -> Double {
  let mut s = 0.0
  for t in 0..<p.length() {
    s = s + p[t] * f[t] * g[t]
  }
  s
}

///|
/// T2-fb-4 正交特化：條件期望 = L² 正交投影（冪等／自伴／正交）。
pub fn fb_orth_check() -> Bool {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.25, 0.25, 0.25, 0.25][x] })
  let o = @markov.random_kernel(4, 3, 371)
  let d = ExactBayes(prior=mu, likelihood=o)
  let p = joint_table(mu, o)
  let f = Array::makei(12, fn(t) { (t * 5 % 7).to_double() * 0.3 - 0.9 })
  let g = Array::makei(12, fn(t) { (t * 3 % 11).to_double() * 0.25 - 1.1 })
  let mut ok = true
  for which in 0..<2 {
    let pe = fn(x : Array[Double]) -> Array[Double] {
      if which == 0 {
        cond_exp_y(d, x)
      } else {
        cond_exp_x(d, x)
      }
    }
    let pf = pe(f)
    let ppf = pe(pf)
    let pg = pe(g)
    // 冪等
    for t in 0..<12 {
      if (pf[t] - ppf[t]).abs() > 1.0e-12 || pf[t].is_nan() {
        ok = false
      }
    }
    // 自伴：⟨Pf, g⟩ = ⟨f, Pg⟩
    let lhs = joint_ip(p, pf, g)
    let rhs = joint_ip(p, f, pg)
    if !((lhs - rhs).abs() <= 1.0e-12) {
      ok = false
    }
    // 正交：⟨f − Pf, Pg⟩ = 0
    let resid = Array::makei(12, fn(t) { f[t] - pf[t] })
    let orth = joint_ip(p, resid, pg)
    if !(orth.abs() <= 1.0e-12) {
      ok = false
    }
  }
  ok
}

///|
/// T2-fb-5 對偶特化：塔性配對＋推前配對＋橋恆等式。
pub fn fb_dual_check() -> Bool {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.25, 0.25, 0.25, 0.25][x] })
  let o = @markov.random_kernel(4, 3, 371)
  let d = ExactBayes(prior=mu, likelihood=o)
  let nu = ex_predict(d)
  let mut ok = true
  // 塔性：E_y[E[f|y]] = E[f]（f 為確定性樣板）
  let f = Array::makei(4, fn(x) { (x * 7 % 5).to_double() * 0.5 - 1.0 })
  let mut lhs = 0.0
  for y in 0..<d.y {
    let w = @markov.at(nu, 0, y)
    let mut py = 0.0
    for x in 0..<d.x {
      py = py + f[x] * @markov.at(ex_post(d, y), 0, x)
    }
    lhs = lhs + w * py
  }
  let mut rhs = 0.0
  for x in 0..<d.x {
    rhs = rhs + @markov.at(mu, 0, x) * f[x]
  }
  if !((lhs - rhs).abs() <= 1.0e-12) {
    ok = false
  }
  // 推前配對：⟨ν, g⟩ = ⟨μ, o·g⟩
  let g = Array::makei(d.y, fn(y) { (y * 3 % 4).to_double() * 0.6 - 0.8 })
  let mut l2 = 0.0
  for y in 0..<d.y {
    l2 = l2 + @markov.at(nu, 0, y) * g[y]
  }
  let mut r2 = 0.0
  for x in 0..<d.x {
    let mut s = 0.0
    for y in 0..<d.y {
      s = s + @markov.at(o, x, y) * g[y]
    }
    r2 = r2 + @markov.at(mu, 0, x) * s
  }
  if !((l2 - r2).abs() <= 1.0e-12) {
    ok = false
  }
  // 推前對象一致：ex_predict = pushforward
  if !(@markov.max_diff(nu, @markov.pushforward(mu, o)) <= 1.0e-12) {
    ok = false
  }
  // 橋恆等式（配對面的錨）
  let q = @markov.Kernel::dist(4, fn(x) { [0.7, 0.1, 0.1, 0.1][x] })
  let l = FeedbackLoop(d, guess=q)
  if !((fb_bridge_lhs(l) - fb_bridge_rhs(l)).abs() <= 1.0e-9) {
    ok = false
  }
  ok
}

///|
/// T2-fb-6 商特化：τ=1 商去提案依賴（q 等價類良定）。
pub fn fb_quot_check() -> Bool {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.25, 0.25, 0.25, 0.25][x] })
  let o = @markov.random_kernel(4, 3, 371)
  let d = ExactBayes(prior=mu, likelihood=o)
  let q1 = @markov.Kernel::dist(4, fn(x) { [0.7, 0.1, 0.1, 0.1][x] })
  let q2 = @markov.Kernel::dist(4, fn(x) { [0.1, 0.4, 0.3, 0.2][x] })
  let l1 = FeedbackLoop(d, guess=q1)
  let l2 = FeedbackLoop(d, guess=q2)
  let mut ok = true
  for y in 0..<d.y {
    let a = fb_post_tau(l1, 1.0, y)
    let b = fb_post_tau(l2, 1.0, y)
    if !(@markov.max_diff(a, b) <= 1.0e-12) {
      ok = false
    }
    if !(@markov.max_diff(a, ex_post(d, y)) <= 1.0e-12) {
      ok = false
    }
  }
  // τ<1：提案依賴見證
  let mut differs = false
  for y in 0..<d.y {
    let a = fb_post_tau(l1, 0.5, y)
    let b = fb_post_tau(l2, 0.5, y)
    if @markov.max_diff(a, b) > 1.0e-6 {
      differs = true
    }
  }
  ok && differs
}
