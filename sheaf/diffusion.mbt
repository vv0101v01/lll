///|
/// ---------------- 範疇4：任意圖上的精度加權層擴散 ----------------
/// 頂點 v 的莖 R^{d_v}；連結 e = (u, v) 帶限制映射 F_u、F_v、對角精度 Γ_e ≥ 0 與
/// 目標 b_e，主張 F_u x_u − F_v x_v = b_e。單端連結（證據）主張 x_u = b_e。
///   能量 E(x) = ½ Σ_e ‖F_u x_u − F_v x_v − b_e‖²_{Γ_e}，流 ẋ = −∇E = −δᵀΓ(δx − b)。
/// 非對角精度 Γ = WᵀW 等價於以 W 左乘 F_u、F_v、b_e 後取 Γ = I。
/// `CellSheaf` 是帶 2-胞腔的三角形特例（F_u = α、F_v = −β、Γ = I）。
/// 定理：
///   T4-dif-1 【隱式步無條件穩定】y = (I + hL)⁻¹(x + hδᵀΓb)，L = δᵀΓδ，滿足恆等式
///             E(x) − E(y) = ‖x − y‖²/h + ½‖δ(x − y)‖²_Γ，任意 h > 0 皆成立。
///             （顯式步須 h < 2/λ_max，精度愈高步長愈小；此處沒有這個限制。）
///             證：E 為二次式，在 y 展開並代入 ∇E(y) = (x − y)/h。
///   T4-dif-2 【極限】x(t) → x₀ − L⁺∇E(x₀)：E 的極小集上離 x₀ 最近的點；
///             x₀ 在 ker L（整體截面）上的分量守恆。
///   T4-dif-3 【高斯等價】p(x) ∝ e^{−E(x)} 的眾數與均值即極限；單一頂點時
///             x* = ΣΓb/ΣΓ，即 T3-prec-1 的最優精度加權。
///   T4-dif-4 【障礙即憑證】設 ω = Γ(δx* − b)，則 δᵀω = 0 且 −⟨ω, b⟩ = 2E*。
///             故 E* > 0 時不存在滿足所有主張的截面（弗雷德霍姆二擇一），而
///             ω 的支撐本身已是一組互相矛盾的連結。
///   T4-dif-5 【矛盾與精度無關】{x : δx = b} 是否為空只看 δ 與 b，不看 Γ > 0 的大小，
///             故以 Γ = 1 判定。此時 E*/E(0) = sin²∠(b, im δ) ∈ [0, 1] 無量綱：
///             b 整體縮放不改變它，門檻因而不必隨資料的單位調整。

///|
/// 一條連結。v = −1 表示單端證據。
pub struct Link {
  u : Int32
  v : Int32
  fu : @markov.Kernel
  fv : @markov.Kernel
  prec : Array[Double]
  want : Array[Double]
}

///|
/// 主張 fu·x_u − fv·x_v = want（預設 0），各分量精度為 prec。
pub fn Link::Link(
  u : Int32,
  fu : @markov.Kernel,
  v : Int32,
  fv : @markov.Kernel,
  prec~ : Array[Double],
  want~ : Array[Double] = Array::make(prec.length(), 0.0),
) -> Link {
  let e = prec.length()
  guard u >= 0 && v >= 0 && u != v else { abort("Link: need two vertices") }
  guard fu.rows == e && fv.rows == e && want.length() == e else {
    abort("Link: edge stalk dimension mismatch")
  }
  guard prec.all(p => p >= 0.0) else {
    abort("Link: precision must be non-negative")
  }
  { u, v, fu, fv, prec, want, }
}

///|
/// 證據 x_u = value，精度 prec。
pub fn Link::pin(
  u : Int32,
  value : Array[Double],
  prec~ : Array[Double],
) -> Link {
  guard u >= 0 && value.length() == prec.length() else {
    abort("Link::pin: one precision per component")
  }
  guard prec.all(p => p >= 0.0) else {
    abort("Link: precision must be non-negative")
  }
  let id = @markov.idn(value.length())
  { u, v: -1, fu: id, fv: id, prec, want: value, }
}

///|
/// 圖上的胞腔層：頂點莖的維數與連結。
pub struct GraphSheaf {
  base : Array[Int32] // 頂點 v 的座標佔 base[v]..<base[v+1]
  links : Array[Link]
}

///|
pub fn GraphSheaf::GraphSheaf(
  dims : Array[Int32],
  links : Array[Link],
) -> GraphSheaf {
  let base = [0]
  for d in dims {
    guard d >= 0 else { abort("GraphSheaf: negative stalk dimension") }
    base.push(base[base.length() - 1] + d)
  }
  for e in links {
    guard e.u < dims.length() &&
      e.v < dims.length() &&
      e.fu.cols == dims[e.u] &&
      (e.v < 0 || e.fv.cols == dims[e.v]) else {
      abort("GraphSheaf: restriction map does not match the stalks")
    }
  }
  { base, links, }
}

///|
/// 頂點 v 的分量。
pub fn GraphSheaf::stalk(
  self : GraphSheaf,
  x : Array[Double],
  v : Int32,
) -> Array[Double] {
  x[self.base[v]:self.base[v + 1]].to_owned()
}

///|
/// y ← y + c·m·x[at..]。
fn push_map(
  m : @markov.Kernel,
  x : Array[Double],
  at : Int32,
  c : Double,
  y : Array[Double],
) -> Unit {
  for i in 0..<m.rows {
    let mut s = 0.0
    for j in 0..<m.cols {
      s += @markov.at(m, i, j) * x[at + j]
    }
    y[i] += c * s
  }
}

///|
/// δx：每條連結上兩端推送之差。
fn GraphSheaf::coboundary(
  self : GraphSheaf,
  x : Array[Double],
) -> Array[Array[Double]] {
  guard x.length() == self.base[self.base.length() - 1] else {
    abort("GraphSheaf: section length mismatch")
  }
  self.links.map(e => {
    let y = Array::make(e.prec.length(), 0.0)
    push_map(e.fu, x, self.base[e.u], 1.0, y)
    if e.v >= 0 {
      push_map(e.fv, x, self.base[e.v], -1.0, y)
    }
    y
  })
}

///|
/// 每條連結的殘差 δx − b。
pub fn GraphSheaf::tension(
  self : GraphSheaf,
  x : Array[Double],
) -> Array[Array[Double]] {
  self.coboundary(x).mapi((k, y) => y.mapi((i, a) => a - self.links[k].want[i]))
}

///|
/// δᵀω。
pub fn GraphSheaf::adjoint(
  self : GraphSheaf,
  flow : Array[Array[Double]],
) -> Array[Double] {
  let out = Array::make(self.base[self.base.length() - 1], 0.0)
  let pull = (m : @markov.Kernel, w : Array[Double], at, c) => {
    for i, a in w {
      for j in 0..<m.cols {
        out[at + j] += c * a * @markov.at(m, i, j)
      }
    }
  }
  for k, e in self.links {
    pull(e.fu, flow[k], self.base[e.u], 1.0)
    if e.v >= 0 {
      pull(e.fv, flow[k], self.base[e.v], -1.0)
    }
  }
  out
}

///|
/// Γ·y，逐連結。
fn GraphSheaf::weigh(
  self : GraphSheaf,
  y : Array[Array[Double]],
) -> Array[Array[Double]] {
  y.mapi((k, r) => r.mapi((i, a) => self.links[k].prec[i] * a))
}

///|
/// ½⟨y, Γy⟩。
fn GraphSheaf::half_norm(self : GraphSheaf, y : Array[Array[Double]]) -> Double {
  let mut s = 0.0
  for k, r in y {
    for i, a in r {
      s += self.links[k].prec[i] * a * a
    }
  }
  0.5 * s
}

///|
/// E(x)。
pub fn GraphSheaf::energy(self : GraphSheaf, x : Array[Double]) -> Double {
  self.half_norm(self.tension(x))
}

///|
/// ∇E(x) = δᵀΓ(δx − b)。
pub fn GraphSheaf::gradient(
  self : GraphSheaf,
  x : Array[Double],
) -> Array[Double] {
  self.adjoint(self.weigh(self.tension(x)))
}

///|
fn dot(a : Array[Double], b : Array[Double]) -> Double {
  a.foldi(init=0.0, (i, s, x) => s + x * b[i])
}

///|
/// 逐分量改寫精度。
fn GraphSheaf::reweigh(self : GraphSheaf, f : (Double) -> Double) -> GraphSheaf {
  { ..self, links: self.links.map(e => { ..e, prec: e.prec.map(f), }), }
}

///|
/// 稀疏矩陣 shift·I + hL（逐列，行號 → 值；對角恆在）。
fn GraphSheaf::implicit(
  self : GraphSheaf,
  h : Double,
  shift~ : Double = 1.0,
) -> Array[Map[Int32, Double]] {
  let rows = Array::makei(self.base[self.base.length() - 1], i => {
    Map([(i, shift)])
  })
  for e in self.links {
    // δ 的第 i 列：頂點 u 的 fu[i, ·] 與頂點 v 的 −fv[i, ·]
    for i, p in e.prec {
      let line = [
        for j in 0..<e.fu.cols => (self.base[e.u] + j, @markov.at(e.fu, i, j))
      ]
      if e.v >= 0 {
        for j in 0..<e.fv.cols {
          line.push((self.base[e.v] + j, -@markov.at(e.fv, i, j)))
        }
      }
      for a in line {
        for b in line {
          let w = h * p * a.1 * b.1
          if w != 0.0 {
            rows[a.0][b.0] = rows[a.0].get(b.0).unwrap_or(0.0) + w
          }
        }
      }
    }
  }
  rows
}

///|
/// 以既有分解 `solver` = LDLᵀ(I + hL) 走一個隱式步：解 (x − y) − h∇E(y) = 0。
/// 首輪即直接解；其後在新點重算殘差：剛性分量已沉降，h∇E(y) 的捨入隨之變小，
/// ker L 上的守恆量因而得以修正回來。
fn GraphSheaf::advance(
  self : GraphSheaf,
  solver : @edsl_low.Ldl,
  x : Array[Double],
  h : Double,
) -> Array[Double] {
  let y = x.copy()
  for _ in 0..<3 {
    let g = self.gradient(y)
    let d = solver.solve(y.mapi((i, a) => x[i] - a - h * g[i]))
    for i, a in d {
      y[i] += a
    }
  }
  y
}

///|
/// T4-dif-1 隱式歐拉一步，任意步長 h > 0。
pub fn GraphSheaf::step(
  self : GraphSheaf,
  x : Array[Double],
  h : Double,
) -> Array[Double] {
  guard h > 0.0 else { abort("GraphSheaf::step: h must be positive") }
  self.advance(@edsl_low.Ldl(self.implicit(h)), x, h)
}

///|
/// T4-dif-1 恆等式殘差：|E(x) − E(y) − ‖x−y‖²/h − ½‖δ(x−y)‖²_Γ|。
pub fn GraphSheaf::dissipation_residual(
  self : GraphSheaf,
  x : Array[Double],
  h : Double,
) -> Double {
  let y = self.step(x, h)
  let d = x.mapi((i, a) => a - y[i])
  let lost = dot(d, d) / h + self.half_norm(self.coboundary(d))
  (self.energy(x) - self.energy(y) - lost).abs()
}

///|
/// T4-dif-2 流的極限 x₀ − L⁺∇E(x₀)。
///
/// 極限與 Γ 的整體倍數無關，故先令 L 的最大對角元為 1，再取 h = 1e12，一次分解重複
/// 使用：特徵值 λ 的分量每個隱式步縮小為 1/(1 + hλ)。
/// 有矛盾時張力不歸零，h∇E 的捨入會讓 ker L 分量漂移；故最後以齊次流（b = 0，
/// 張力必歸零）求出 x₀ − y 的核分量補回。
pub fn GraphSheaf::settle(
  self : GraphSheaf,
  x : Array[Double],
) -> Array[Double] {
  let stiff = self
    .implicit(1.0, shift=0.0)
    .foldi(init=0.0, (i, m, row) => @markov.max_err(m, row[i]))
  if !(stiff > 0.0) {
    return x.copy()
  }
  let flow = self.reweigh(p => p / stiff)
  let h = 1.0e12
  let solver = @edsl_low.Ldl(flow.implicit(h))
  let relax = (g : GraphSheaf, from : Array[Double]) => {
    let mut y = from
    let floor = 1.0e-28 * g.energy(from)
    for _ in 0..<200 {
      let next = g.advance(solver, y, h)
      let moved = y.mapi((i, a) => a - next[i])
      y = next
      // 以能量計步幅，看不見 ker L 的雜訊
      if !(g.half_norm(g.coboundary(moved)) > floor) {
        break
      }
    }
    y
  }
  let y = relax(flow, x)
  let free = {
    ..flow,
    links: flow.links.map(e => { ..e, want: e.want.map(_ => 0.0), }),
  }
  let lost = relax(free, x.mapi((i, a) => a - y[i]))
  y.mapi((i, a) => a + lost[i])
}

///|
/// T4-dif-4 極小能量 E* 與障礙 ω = Γ(δx* − b)。
pub fn GraphSheaf::obstruction(
  self : GraphSheaf,
) -> (Double, Array[Array[Double]]) {
  let x = self.settle(Array::make(self.base[self.base.length() - 1], 0.0))
  let r = self.tension(x)
  (self.half_norm(r), self.weigh(r))
}

///|
/// 同一組主張，每個有精度的分量改以精度 1 計（T4-dif-5）。
fn GraphSheaf::claims(self : GraphSheaf) -> GraphSheaf {
  self.reweigh(p => if p > 0.0 { 1.0 } else { 0.0 })
}

///|
/// T4-dif-5 判定編號為 ids 的連結能否同時滿足。不可滿足的比例 E*/E(0) 不超過 `tol`
/// （夾角 1e-10）者視為捨入；分母取全體連結的 E(0)，判定才對取子集封閉。
fn GraphSheaf::consistent(
  self : GraphSheaf,
  tol~ : Double = 1.0e-20,
) -> (Array[Int32]) -> Bool {
  let claim = self.claims()
  let zero = Array::make(self.base[self.base.length() - 1], 0.0)
  let floor = tol * claim.energy(zero)
  ids => {
    let part = { ..claim, links: ids.map(k => claim.links[k]), }
    part.obstruction().0 <= floor
  }
}

///|
/// T4-dif-4 極小的互相矛盾的連結集（連結編號）；沒有矛盾時回 `None`。
/// 去掉其中任一條，其餘主張即可同時滿足。
pub fn GraphSheaf::conflict(self : GraphSheaf) -> Array[Int32]? {
  let (_, omega) = self.claims().obstruction()
  let peak = omega.fold(init=0.0, (m, w) => {
    w.fold(init=m, (m, a) => @markov.max_err(m, a.abs()))
  })
  let all = Array::makei(omega.length(), k => k)
  let hot = all.filter(k => omega[k].any(a => a.abs() > 1.0e-9 * peak))
  @markov.conflict_core(all, hint=hot, self.consistent())
}

///|
/// T-fk-3 撤回代價最小、其餘主張即可同時滿足的連結集；沒有矛盾時為空。
/// 代價預設每條為 1；以精度為代價即「寧可撤回不可靠的證據」。
pub fn GraphSheaf::repair(
  self : GraphSheaf,
  cost~ : Array[Double] = Array::make(self.links.length(), 1.0),
) -> Array[Int32] {
  guard cost.length() == self.links.length() else {
    abort("GraphSheaf::repair: one cost per link")
  }
  // 沒有主張時任何截面都滿足，故修復必存在
  @markov.cheapest_repair(cost, self.consistent()).unwrap()
}
