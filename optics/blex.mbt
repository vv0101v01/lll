///|
/// ---------------- 範疇2：精確貝氏透鏡（exact Bayes lens） ----------------
/// 狀態 = 先驗 μ（1×X）；get = 預測 ν = μ∘o；put(ν′) = 混合後驗 Σ_y ν′(y)·post_y。
/// 定理：
///   T2-ex-1 精確性（GetPut/全概率）：put(get(μ)) = μ（零質量 y 無貢獻）。
///   T2-ex-2 反證法：確定觀測下 PutGet 殘差 = 0；噪聲觀測下殘差 > 1e-3
///           ——若假設 PutGet 成立則與計算矛盾，故噪聲下律不成立。

///|
pub struct ExactBayes {
  x : Int32
  y : Int32
  mu : @markov.Kernel // 1×X
  o : @markov.Kernel // X→Y
}

///|
pub fn ExactBayes::ExactBayes(
  prior~ : @markov.Kernel,
  likelihood~ : @markov.Kernel,
) -> ExactBayes {
  if prior.rows != 1 || prior.cols != likelihood.rows {
    abort("ExactBayes: prior must be a Dist on the domain of likelihood")
  }
  { x: likelihood.rows, y: likelihood.cols, mu: prior, o: likelihood, }
}

///|
/// 預測 ν = μ∘o（1×Y）。
pub fn ex_predict(d : ExactBayes) -> @markov.Kernel {
  @markov.pushforward(d.mu, d.o)
}

///|
/// 後驗行 post(·|y)（1×X）；零質量觀測以均勻約定（與解體一致）。
pub fn ex_post(d : ExactBayes, yy : Int32) -> @markov.Kernel {
  if yy < 0 || yy >= d.y {
    abort("ex_post: observation out of range")
  }
  let mut z = 0.0
  for x in 0..<d.x {
    z = z + @markov.at(d.mu, 0, x) * @markov.at(d.o, x, yy)
  }
  if z <= 1.0e-15 {
    @markov.uniform(d.x)
  } else {
    @markov.Kernel::dist(d.x, fn(x) {
      @markov.at(d.mu, 0, x) * @markov.at(d.o, x, yy) / z
    })
  }
}

///|
/// put：給定觀測分佈 nu（1×Y），回傳混合後驗 Σ_y nu(y)·post_y（1×X）。
pub fn ex_put_dist(d : ExactBayes, nu : @markov.Kernel) -> @markov.Kernel {
  if nu.rows != 1 || nu.cols != d.y {
    abort("ex_put_dist: nu must be a Dist on Y")
  }
  // 預計算各觀測後驗（避免逐元素重複構建 Kernel）
  let posts = Array::makei(d.y, fn(yy) { ex_post(d, yy) })
  @markov.Kernel::dist(d.x, fn(x) {
    let mut s = 0.0
    for yy in 0..<d.y {
      let w = @markov.at(nu, 0, yy)
      if w > 1.0e-15 {
        s = s + w * @markov.at(posts[yy], 0, x)
      }
    }
    s
  })
}

///|
/// T2-ex-1 殘差：‖put(get(μ)) − μ‖（精確性 = GetPut）。
pub fn ex_getput_residual(d : ExactBayes) -> Double {
  @markov.max_diff(ex_put_dist(d, ex_predict(d)), d.mu)
}

///|
/// T2-ex-2 殘差：max_y [1 − ν_y(put(δ_y))]（PutGet；確定觀測 ≈ 0，噪聲 > 0）。
pub fn ex_putget_residual(d : ExactBayes) -> Double {
  let nu = ex_predict(d)
  let mut m = 0.0
  for yy in 0..<d.y {
    let w = @markov.at(nu, 0, yy)
    if w > 1.0e-9 {
      let pred2 = @markov.pushforward(ex_post(d, yy), d.o)
      let e = 1.0 - @markov.at(pred2, 0, yy)
      if e > m || e.is_nan() {
        m = e
      }
    }
  }
  m
}
