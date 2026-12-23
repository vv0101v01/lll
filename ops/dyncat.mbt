///|
/// ---------------- 範疇5.9：動力系統雙範疇與跨範疇等變纏繞子（DynCat）----------------
/// 實作結構：
///   - 連續定量纏繞子殘差 `intertwiner_residual(s, a, b, n) = ‖S·A − B·S‖_max`
///     （修正舊版二元 0/1 跳變缺陷，反映實際矩陣交換偏離度）；
///   - `interchange_law_residual` 直接委派 `typed.mbt::interchange_residual`（零重複）；
///   - **範疇2 橋接** `intertwiner_action_bridge_residual`：
///     證明在隨機核上 `intertwiner_residual(f, τ, σ) == @optics.action_hom_residual(σ, τ, f)`；
///   - **範疇3 橋接** `intertwiner_sync_bridge_residual`：
///     證明對置換矩陣 `H`，`intertwiner_residual(H, Q, P) == @fep.sync_residual(h, P, Q)`！
///
/// 定理：
///   T5-dyncat-1 2-胞垂直複合封閉與單位 2-胞（定量殘差）。
///   T5-dyncat-2 2-胞水平張量封閉與雙範疇交換律（委派 `TypedOp` 交換律）。
///   T5-dyncat-3 範疇2/3↔5 橋接：纏繞子 ≡ `@optics` 作用等變態射 ≡ `@fep` 同步共軛。

///|
/// 連續定量纏繞子殘差：‖S·A − B·S‖_max（0 ⇔ S : A ⇒ B 為精確 2-胞）。
pub fn intertwiner_residual(
  s : Array[Double],
  a : Array[Double],
  b : Array[Double],
  n : Int32,
) -> Double {
  let sa = mat_mul_flat(s, n, n, a, n, n)
  let bs = mat_mul_flat(b, n, n, s, n, n)
  vec_max_diff(sa, bs)
}

///|
/// 判定：S 為 A ⇒ B 之 2-胞（‖S·A − B·S‖ ≤ 1e-9）。
pub fn is_intertwiner(
  s : Array[Double],
  a : Array[Double],
  b : Array[Double],
  n : Int32,
) -> Bool {
  let r = intertwiner_residual(s, a, b, n)
  !r.is_nan() && r <= 1.0e-9
}

///|
/// T5-dyncat-1(a) 垂直複合定量殘差：
/// max(‖S·A − B·S‖, ‖T·B − C·T‖, ‖(T·S)·A − C·(T·S)‖)。
pub fn intertwiner_vertical_residual(
  s : Array[Double],
  t : Array[Double],
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
  n : Int32,
) -> Double {
  let e1 = intertwiner_residual(s, a, b, n)
  let e2 = intertwiner_residual(t, b, c, n)
  let ts = mat_mul_flat(t, n, n, s, n, n)
  let e3 = intertwiner_residual(ts, a, c, n)
  @markov.max_err(@markov.max_err(e1, e2), e3)
}

///|
/// T5-dyncat-1(b) 單位 2-胞定量殘差：‖I·A − A·I‖。
pub fn intertwiner_identity_residual(a : Array[Double], n : Int32) -> Double {
  intertwiner_residual(mat_identity_flat(n), a, a, n)
}

///|
/// T5-dyncat-2(a) 水平張量複合定量殘差：
/// max(‖S·A₁ − B₁·S‖, ‖T·A₂ − B₂·T‖, ‖(S⊗T)(A₁⊗A₂) − (B₁⊗B₂)(S⊗T)‖)。
pub fn intertwiner_horizontal_residual(
  s : Array[Double],
  t : Array[Double],
  a1 : Array[Double],
  b1 : Array[Double],
  a2 : Array[Double],
  b2 : Array[Double],
  n1 : Int32,
  n2 : Int32,
) -> Double {
  let e1 = intertwiner_residual(s, a1, b1, n1)
  let e2 = intertwiner_residual(t, a2, b2, n2)
  let st = @markov.contiguous_buf(
    op_tensor(TypedOp(inn=n1, out=n1, s), TypedOp(inn=n2, out=n2, t)).m,
  )
  let a12 = @markov.contiguous_buf(
    op_tensor(TypedOp(inn=n1, out=n1, a1), TypedOp(inn=n2, out=n2, a2)).m,
  )
  let b12 = @markov.contiguous_buf(
    op_tensor(TypedOp(inn=n1, out=n1, b1), TypedOp(inn=n2, out=n2, b2)).m,
  )
  let e3 = intertwiner_residual(st, a12, b12, n1 * n2)
  @markov.max_err(@markov.max_err(e1, e2), e3)
}

///|
/// T5-dyncat-2(b) 交換律殘差（直接委派 `typed.mbt::interchange_residual` 消除重複）：
///   ‖(S₂⊗T₂)∘(S₁⊗T₁) − (S₂∘S₁)⊗(T₂∘T₁)‖。
pub fn interchange_law_residual(
  s1 : Array[Double],
  s2 : Array[Double],
  t1 : Array[Double],
  t2 : Array[Double],
  n1 : Int32,
  n2 : Int32,
) -> Double {
  interchange_residual(
    TypedOp(inn=n1, out=n1, s1),
    TypedOp(inn=n2, out=n2, t1),
    TypedOp(inn=n1, out=n1, s2),
    TypedOp(inn=n2, out=n2, t2),
  )
}

///|
/// T5-dyncat-3(a) 範疇2↔5 橋接殘差：
/// 證明 `intertwiner_residual(f, τ, σ, n)` 與 `@optics.action_hom_residual(σ, τ, f)` 逐位等值。
pub fn intertwiner_action_bridge_residual(
  sigma : @markov.Kernel,
  tau : @markov.Kernel,
  f : @markov.Kernel,
) -> Double {
  guard sigma.rows == sigma.cols &&
    tau.rows == sigma.rows &&
    tau.cols == sigma.rows &&
    f.rows == sigma.rows &&
    f.cols == sigma.rows else {
    abort("intertwiner_action_bridge_residual: require matching square kernels")
  }
  let n = sigma.rows
  let r_ops = intertwiner_residual(
    @markov.contiguous_buf(f),
    @markov.contiguous_buf(tau),
    @markov.contiguous_buf(sigma),
    n,
  )
  let r_opt = @optics.action_hom_residual(sigma, tau, f)
  (r_ops - r_opt).abs()
}

///|
/// T5-dyncat-3(b) 範疇3↔5 橋接殘差：
/// 對任意雙射置換 h，`H = E_h†`（`H[i, h(i)] = 1`，直接重用 `org_embedding_op(h, n).adjoint()`）
/// 滿足 `intertwiner_residual(H, Q, P, n) == @fep.sync_residual(h, P, Q)`。
pub fn intertwiner_sync_bridge_residual(
  h : Array[Int32],
  p : @markov.Kernel,
  q : @markov.Kernel,
) -> Double {
  let n = p.rows
  guard p.cols == n && q.rows == n && q.cols == n && is_injective_map(h, n) else {
    abort("intertwiner_sync_bridge_residual: invalid bijection or shapes")
  }
  let hmat = @markov.contiguous_buf(org_embedding_op(h, n).adjoint().m)
  let r_ops = intertwiner_residual(
    hmat,
    @markov.contiguous_buf(q),
    @markov.contiguous_buf(p),
    n,
  )
  let r_fep = @fep.sync_residual(h, p, q)
  (r_ops - r_fep).abs()
}
