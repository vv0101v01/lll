///|
/// ---------------- 範疇2：殘差物件 / 上下文記憶 ----------------
/// 上下文 Ctx = (先驗 μ, 似然 f)：記憶保留似然、以先驗為狀態；
/// update 以觀測重加權先驗（後驗），似然不變（記憶充分性）。
/// 定理：
///   T2-rs-1 全概率復原（記憶充分）：Σ_y ν(y)·後驗_y = μ。
///   T2-rs-2 貝氏恆等式逐點（與範疇1 T-bayes-1 跨模組閉環）。

///|
pub(all) struct Ctx {
  mu : @markov.Kernel // 1×X 先驗
  f : @markov.Kernel // X→Y 似然（記憶主體）
}

///|
pub fn remember(mu : @markov.Kernel, f : @markov.Kernel) -> Ctx {
  if mu.rows != 1 || mu.cols != f.rows {
    abort("remember: mu must be a Dist on the domain of f")
  }
  Ctx::{ mu, f, }
}

///|
pub fn recall(c : Ctx) -> @markov.Kernel {
  c.mu
}

///|
/// 預測分佈 ν = μf（1×Y）。
pub fn predict(c : Ctx) -> @markov.Kernel {
  @markov.pushforward(c.mu, c.f)
}

///|
/// 上下文更新：給定觀測 y，先驗 → 後驗（似然 f 保留 = 上下文記憶）。
pub fn update(c : Ctx, y : Int32) -> Ctx {
  if y < 0 || y >= c.f.cols {
    abort("update: observation out of range")
  }
  let mut z = 0.0
  for x in 0..<c.f.rows {
    z = z + @markov.at(c.mu, 0, x) * @markov.at(c.f, x, y)
  }
  if z <= 1.0e-15 {
    abort("update: impossible observation (zero likelihood mass)")
  }
  let mu2 = @markov.mk_dist(c.f.rows, fn(x) {
    @markov.at(c.mu, 0, x) * @markov.at(c.f, x, y) / z
  })
  Ctx::{ mu: mu2, f: c.f, }
}

///|
/// T2-rs-1：加權後驗復原先驗的殘差 ‖Σ_y ν(y)·update(y).μ − μ‖。
pub fn total_probability_residual(c : Ctx) -> Double {
  let nu = predict(c)
  let x = c.f.rows
  let acc = @markov.mk_kernel(1, x, fn(_, j) {
    let mut s = 0.0
    for y in 0..<c.f.cols {
      let w = @markov.at(nu, 0, y)
      if w > 1.0e-15 {
        // 後驗_y(j) ∝ μ(j)f(j,y)/ν(y) ⇒ w·後驗 = μ(j)f(j,y)
        s = s +
          w *
          (
            @markov.at(c.mu, 0, j) *
            @markov.at(c.f, j, y) /
            (if w > 1.0e-15 { w } else { 1.0 })
          )
      }
    }
    s
  })
  @markov.max_diff(acc, c.mu)
}

///|
/// T2-rs-2：逐點貝氏恆等式殘差：max |ν(y)·post_y(x) − μ(x)f(x,y)|。
pub fn bayes_identity_residual(c : Ctx) -> Double {
  let nu = predict(c)
  let mut d = 0.0
  for y in 0..<c.f.cols {
    let w = @markov.at(nu, 0, y)
    if w > 1.0e-15 {
      let post = update(c, y)
      for x in 0..<c.f.rows {
        let e = (w * @markov.at(post.mu, 0, x) -
        @markov.at(c.mu, 0, x) * @markov.at(c.f, x, y)).abs()
        if e > d {
          d = e
        }
      }
    }
  }
  d
}
