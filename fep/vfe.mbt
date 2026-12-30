///|
/// ---------------- 範疇3：變分自由能 / 負證據下界、複雜度與準確度 ----------------
/// 變分自由能（給定觀測 y、變分分佈 q）：
///     F(q; y) = E_q[ln q − ln p(x,y)] = E_q[ln q − ln μ(x) − ln o(x,y)]。
/// 恆等式（本模組核心）：
///     F(q; y) = KL(q‖post_y) − ln ν(y) ≥ −ln ν(y)   （變分下界；q = post 等號）
///     F(q; y) = 複雜度 C(q) − 準確度 A(q; y)
///       C = KL(q‖μ)、A = E_q[ln o(x,y)]。
/// 定理：
///   T3-vfe-1 下界與取小：F = KL(q‖post) − ln ν ≥ −ln ν，q = post 時等號。
///   T3-vfe-2 分解：F = C − A（複雜度減準確度）。

///|
pub struct VarFree {
  x : Int32
  y : Int32
  mu : @markov.Kernel // 1×X 先驗
  o : @markov.Kernel // X→Y 似然
}

///|
/// 建構：mu（1×x）與 o（x×y）打包進單一共享緩衝（mu ⧺ o）並以零複製視圖
/// （`Kernel::view`）分別引用——之後 iface_release 可整體零拷貝交還。
pub fn VarFree::VarFree(
  prior~ : @markov.Kernel,
  likelihood~ : @markov.Kernel,
) -> VarFree {
  if prior.rows != 1 || prior.cols != likelihood.rows {
    abort("VarFree: prior must be a Dist on the domain of likelihood")
  }
  let x = likelihood.rows
  let y = likelihood.cols
  let buf = Array::makei(x + x * y, t => {
    if t < x {
      @markov.at(prior, 0, t)
    } else {
      @markov.at(likelihood, (t - x) / y, (t - x) % y)
    }
  })
  {
    x,
    y,
    mu: @markov.Kernel::view(rows=1, cols=x, buf),
    o: @markov.Kernel::view(rows=x, cols=y, off=x, buf),
  }
}

///|
/// 先驗 μ（1×X）；回傳共享緩衝的零拷貝視圖，與 `iface_release` 的包裝一致。
pub fn VarFree::prior(self : VarFree) -> @markov.Kernel {
  self.mu
}

///|
/// 證據分佈 ν = μ∘o（1×Y）。
pub fn vfe_predict(v : VarFree) -> @markov.Kernel {
  @markov.pushforward(v.mu, v.o)
}

///|
/// 精確後驗 post(·|y)（1×X）；零證據觀測 abort（下界對其無意義）。
pub fn vfe_post(v : VarFree, yy : Int32) -> @markov.Kernel {
  if yy < 0 || yy >= v.y {
    abort("vfe_post: observation out of range")
  }
  let mut z = 0.0
  for x in 0..<v.x {
    z = z + @markov.at(v.mu, 0, x) * @markov.at(v.o, x, yy)
  }
  if z <= 1.0e-300 {
    abort("vfe_post: zero evidence for this observation")
  }
  @markov.Kernel::dist(v.x, fn(x) {
    @markov.at(v.mu, 0, x) * @markov.at(v.o, x, yy) / z
  })
}

///|
/// 變分自由能 F(q; y)。q(x)>0 而 p(x,y)=0 時以 +1e300 計（ln 0 的有限替身）。
pub fn vfe(v : VarFree, q : @markov.Kernel, yy : Int32) -> Double {
  if q.rows != 1 || q.cols != v.x || !@markov.is_stochastic(q) {
    abort("vfe: q must be a Dist on X")
  }
  if yy < 0 || yy >= v.y {
    abort("vfe: observation out of range")
  }
  let mut acc = 0.0
  for x in 0..<v.x {
    let qx = @markov.at(q, 0, x)
    if qx > 0.0 {
      let mx = @markov.at(v.mu, 0, x)
      let ox = @markov.at(v.o, x, yy)
      if mx <= 0.0 || ox <= 0.0 {
        return 1.0e300
      }
      acc = acc + qx * (@math.ln(qx) - @math.ln(mx) - @math.ln(ox))
    }
  }
  acc
}

///|
/// ELBO（邊際似然下界）：ELBO = −F(q;y) = ln ν(y) − KL(q‖post_y) ≤ ln ν(y)
/// （log 為證據上界；q = post_y 時取等）。舊實作 lnν − F = 2lnν − KL 為誤，已修正。
pub fn elbo_vfe(v : VarFree, q : @markov.Kernel, yy : Int32) -> Double {
  let nu = vfe_predict(v)
  let w = @markov.at(nu, 0, yy)
  if w <= 1.0e-300 {
    abort("elbo_vfe: zero marginal evidence")
  }
  // −F；恆等檢查：= ln ν − KL(q‖post)
  -vfe(v, q, yy)
}

///|
/// 複雜度 C(q) = KL(q‖μ)。
pub fn complexity(v : VarFree, q : @markov.Kernel) -> Double {
  if q.rows != 1 || q.cols != v.x {
    abort("complexity: q must be 1×X")
  }
  let mut acc = 0.0
  for x in 0..<v.x {
    let qx = @markov.at(q, 0, x)
    if qx > 0.0 {
      let mx = @markov.at(v.mu, 0, x)
      if mx <= 0.0 {
        return 1.0e300
      }
      acc = acc + qx * @math.ln(qx / mx)
    }
  }
  acc
}

///|
/// 準確度 A(q; y) = E_q[ln o(x,y)]（越大越好）。
/// q 支撐上出現零似然 → abort（對數 −∞ 不可有限表示）。
pub fn accuracy(v : VarFree, q : @markov.Kernel, yy : Int32) -> Double {
  if q.rows != 1 || q.cols != v.x {
    abort("accuracy: q must be 1×X")
  }
  if yy < 0 || yy >= v.y {
    abort("accuracy: observation out of range")
  }
  let mut acc = 0.0
  for x in 0..<v.x {
    let qx = @markov.at(q, 0, x)
    if qx > 0.0 {
      let ox = @markov.at(v.o, x, yy)
      if ox <= 0.0 {
        abort("accuracy: zero likelihood on q-support")
      }
      acc = acc + qx * @math.ln(ox)
    }
  }
  acc
}

///|
/// T3-vfe-1 殘差：|F − (KL(q‖post) − ln ν)|。
pub fn vfe_bound_residual(
  v : VarFree,
  q : @markov.Kernel,
  yy : Int32,
) -> Double {
  let nu = vfe_predict(v)
  let w = @markov.at(nu, 0, yy)
  if w <= 1.0e-300 {
    abort("vfe_bound_residual: zero marginal evidence")
  }
  let p = vfe_post(v, yy)
  let mut kl = 0.0
  for x in 0..<v.x {
    let qx = @markov.at(q, 0, x)
    if qx > 0.0 {
      let px = @markov.at(p, 0, x)
      if px <= 0.0 {
        return 1.0e300
      }
      kl = kl + qx * @math.ln(qx / px)
    }
  }
  (vfe(v, q, yy) - (kl - @math.ln(w))).abs()
}

///|
/// T3-vfe-2 殘差：|F − (C − A)|。
pub fn vfe_decomp_residual(
  v : VarFree,
  q : @markov.Kernel,
  yy : Int32,
) -> Double {
  (vfe(v, q, yy) - (complexity(v, q) - accuracy(v, q, yy))).abs()
}
