///|
/// ---------------- 範疇2：作用範疇（actions / equivariant morphisms） ----------------
/// 作用 (X,σ)：σ : X→X 為自態射；態射 f : (X,σ)→(Y,τ) 等變 iff f∘σ = τ∘f。
/// 定理：
///   T2-ac-1 等變態射對合成封閉（由結合律推導、計算驗證）。
///   T2-ac-2 等變態射與迭代交換 f∘σⁿ = τⁿ∘f（數學上由歸納法；此處逐 n 計算驗證，n ≤ 8）。

///|
/// f : X→Y 是否為作用態射 (X,σ)→(Y,τ)（殘差 ≤ eps）。
pub fn is_action_hom(
  f : @markov.Kernel,
  sigma : @markov.Kernel,
  tau : @markov.Kernel,
) -> Bool {
  if f.rows != sigma.rows ||
    sigma.cols != sigma.rows ||
    f.cols != tau.rows ||
    tau.cols != tau.rows {
    abort("is_action_hom: shape mismatch (f:X→Y, sigma:X→X, tau:Y→Y)")
  }
  @markov.max_diff(@markov.compose(f, sigma), @markov.compose(tau, f)) <= 1.0e-9
}

///|
/// 作用態射與 n 步迭代的交換殘差 ‖f∘σⁿ − τⁿ∘f‖（T2-ac-2：應 ≈ 0）。
pub fn action_iter_residual(
  f : @markov.Kernel,
  sigma : @markov.Kernel,
  tau : @markov.Kernel,
  n : Int32,
) -> Double {
  if n < 0 {
    abort("action_iter_residual: n must be >= 0")
  }
  let mut lhs = f
  let mut rhs = f
  let mut k = 0
  while k < n {
    lhs = @markov.compose(lhs, sigma) // f∘σⁿ
    rhs = @markov.compose(tau, rhs) // τⁿ∘f
    k = k + 1
  }
  @markov.max_diff(lhs, rhs)
}

///|
/// 由共軛構造等變態射：給定同構 p : X→Y，取 τ := p∘σ∘p⁻¹，則 p 等變。
pub fn conjugate_action(
  sigma : @markov.Kernel,
  p : @markov.Kernel,
) -> @markov.Kernel {
  if !@markov.is_stochastic_iso(p) ||
    p.rows != sigma.rows ||
    p.cols != sigma.cols {
    abort("conjugate_action: p must be a permutation of the same size as sigma")
  }
  let pinv = @markov.dagger_iso(p)
  @markov.compose(@markov.compose(p, sigma), pinv)
}

///|
/// 等變態射的定量殘差：max ‖f∘σ − τ∘f‖（0 ⇔ 等變，供 eDSL 回報）。
pub fn action_hom_residual(
  sigma : @markov.Kernel,
  tau : @markov.Kernel,
  f : @markov.Kernel,
) -> Double {
  if sigma.rows != sigma.cols ||
    tau.rows != tau.cols ||
    f.rows != sigma.rows ||
    f.cols != tau.rows {
    abort(
      "action_hom_residual: shape mismatch (f : X→Y, σ : X→X, τ : Y→Y)",
    )
  }
  @markov.max_diff(@markov.compose(f, sigma), @markov.compose(tau, f))
}
