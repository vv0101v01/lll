///|
/// ---------------- 範疇5.4：有跡單範疇與線性回饋（Traced / Feedback）----------------
/// 實作結構：
///   1) 偏跡（部分跡）`partial_trace_op : TypedOp(a·x → b·x) → TypedOp(a → b)`，
///      在 `TypedOp` 上直接滿足 JSV（Joyal–Street–Verity）有跡單範疇公理；
///   2) 一般線性反自然性 `trace_dinaturality_op`（對任意線性算子 `g : Y → X` 成立）；
///   3) Elgot／Conway 矩陣回饋跡 `feedback_trace(A, B, C, D) = A + B·(I − D)⁻¹·C`
///      （以範疇1 `@markov.invert_square` 求精確閉迴路解）與守衛延遲 Neumann 疊代
///      `feedback_iter`（當 `‖D‖ < 1` 時指數收斂至精確回饋跡）。
///
/// 定理：
///   T5-trace-1 拉直律（Yanking）：Tr^X(σ_{X,X}) = id_X。
///   T5-trace-2 消失律 II（Vanishing）：Tr^X(Tr^Y(f)) = Tr^{X⊗Y}(f)（真兩次偏跡複合）。
///   T5-trace-3 反自然性（Dinaturality）：Tr^X((I_B ⊗ g)∘f) = Tr^Y(f∘(I_A ⊗ g))。
///   T5-trace-4 守衛延遲收斂（純量與矩陣 Neumann 級數）：|b|<1 / ‖D‖<1 收斂；無守衛發散。
///   T5-trace-5 三空間特化：`trace_orth_check`、`trace_dual_check`、`trace_quot_check`。

///|
/// 矩陣偏跡 Tr^X(f)：輸入 f 為 (b·x) × (a·x) 平面列主序矩陣，回傳 b × a 平面矩陣：
///   (Tr^X f)[j, i] = Σ_{k=0}^{x-1} f[j·x + k, i·x + k]。
pub fn partial_trace(
  f : Array[Double],
  a : Int32,
  b : Int32,
  x : Int32,
) -> Array[Double] {
  guard a >= 1 && b >= 1 && x >= 1 else {
    abort("partial_trace: sizes must be >= 1")
  }
  guard f.length() == b * x * (a * x) else {
    abort("partial_trace: shape mismatch")
  }
  let cols = a * x
  [
    for t in 0..<(b * a) => {
      let j = t / a
      let i = t % a
      let mut s = 0.0
      for k in 0..<x {
        s = s + f[(j * x + k) * cols + (i * x + k)]
      }
      s
    }
  ]
}

///|
/// `TypedOp` 層級偏跡算子：將 `f : (a·x) → (b·x)` 沿尾端 `x` 條回饋線取偏跡得 `a → b`。
pub fn partial_trace_op(
  f : TypedOp,
  a : Int32,
  b : Int32,
  x : Int32,
) -> TypedOp {
  guard f.inn == a * x && f.out == b * x else {
    abort("partial_trace_op: shape mismatch")
  }
  let flat = @markov.contiguous_buf(f.m)
  TypedOp(inn=a, out=b, partial_trace(flat, a, b, x))
}

///|
/// T5-trace-1 拉直律殘差：‖Tr^X(σ_{X,X}) − id_X‖。
pub fn trace_yanking_residual(x : Int32) -> Double {
  guard x >= 1 else { abort("trace_yanking_residual: x must be >= 1") }
  let tr = partial_trace_op(op_swap(x, x), x, x, x)
  op_max_diff(tr, op_id(x))
}

///|
/// T5-trace-2 消失律 II 殘差：‖Tr^X(Tr^Y(f)) − Tr^{X⊗Y}(f)‖。
/// 直接依序套用兩次真正 `partial_trace`（絕不清零非對角項）。
pub fn trace_vanishing_residual(
  f : Array[Double],
  a : Int32,
  b : Int32,
  x : Int32,
  y : Int32,
) -> Double {
  guard a >= 1 && b >= 1 && x >= 1 && y >= 1 else {
    abort("trace_vanishing_residual: sizes must be >= 1")
  }
  guard f.length() == b * x * y * (a * x * y) else {
    abort("trace_vanishing_residual: shape mismatch")
  }
  let tr_y = partial_trace(f, a * x, b * x, y)
  let lhs = partial_trace(tr_y, a, b, x)
  let rhs = partial_trace(f, a, b, x * y)
  mat_max_diff(lhs, rhs)
}

///|
/// T5-trace-3 一般線性反自然性殘差（任意 `TypedOp` `g : Y → X`）：
///   ‖Tr^X((I_b ⊗ g) ∘ f) − Tr^Y(f ∘ (I_a ⊗ g))‖，
/// 其中 `f : (a·x) → (b·y)`、`g : y → x`。
pub fn trace_dinaturality_op(
  f : TypedOp,
  g : TypedOp,
  a : Int32,
  b : Int32,
  x : Int32,
  y : Int32,
) -> Double {
  guard f.inn == a * x && f.out == b * y && g.inn == y && g.out == x else {
    abort("trace_dinaturality_op: shape mismatch")
  }
  let lhs_full = op_compose(op_tensor(op_id(b), g), f)
  let rhs_full = op_compose(f, op_tensor(op_id(a), g))
  let lhs = partial_trace_op(lhs_full, a, b, x)
  let rhs = partial_trace_op(rhs_full, a, b, y)
  op_max_diff(lhs, rhs)
}

///|
/// T5-trace-3 確定性映射反自然性殘差（向後相容接口：`g : {0..y-1} → {0..x-1}`）。
pub fn trace_dinaturality_residual(
  f : Array[Double],
  g : Array[Int32],
  a : Int32,
  b : Int32,
  x : Int32,
  y : Int32,
) -> Double {
  guard g.length() == y else {
    abort("trace_dinaturality_residual: g length != y")
  }
  let g_mat = Array::make(x * y, 0.0)
  for l in 0..<y {
    let k = g[l]
    guard k >= 0 && k < x else {
      abort("trace_dinaturality_residual: g value out of range")
    }
    g_mat[k * y + l] = 1.0
  }
  trace_dinaturality_op(
    TypedOp(inn=a * x, out=b * y, f),
    TypedOp(inn=y, out=x, g_mat),
    a,
    b,
    x,
    y,
  )
}

///|
/// ---------------- Elgot / Conway 線性矩陣回饋跡演算法 ----------------
/// 對分塊線性系統 `y = A·x + B·u, u = C·x + D·u`：
///   `feedback_trace = A + B · (I − D)⁻¹ · C`（以範疇1 `@markov.invert_square` 精確求解）。
pub fn feedback_trace(
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
  d : Array[Double],
  nx : Int32,
  ny : Int32,
  nu : Int32,
) -> Array[Double] {
  guard nx >= 1 && ny >= 1 && nu >= 1 else {
    abort("feedback_trace: dimensions must be >= 1")
  }
  guard a.length() == ny * nx &&
    b.length() == ny * nu &&
    c.length() == nu * nx &&
    d.length() == nu * nu else {
    abort("feedback_trace: shape mismatch")
  }
  let i_minus_d = mat_sub_flat(mat_identity_flat(nu), d)
  let inv = @markov.contiguous_buf(
    @markov.invert_square(@markov.Kernel::flat(rows=nu, cols=nu, i_minus_d)),
  )
  let inv_c = mat_mul_flat(inv, nu, nu, c, nu, nx)
  let b_inv_c = mat_mul_flat(b, ny, nu, inv_c, nu, nx)
  mat_add_flat(a, b_inv_c)
}

///|
/// 守衛延遲 Neumann 回饋疊代：`A + B · (Σ_{k=0}^{steps-1} D^k) · C`。
/// 當 `‖D‖_∞ < 1` 時幾何收斂至 `feedback_trace(A, B, C, D)`。
pub fn feedback_iter(
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
  d : Array[Double],
  nx : Int32,
  ny : Int32,
  nu : Int32,
  steps : Int32,
) -> Array[Double] {
  guard steps >= 1 else { abort("feedback_iter: steps must be >= 1") }
  guard a.length() == ny * nx &&
    b.length() == ny * nu &&
    c.length() == nu * nx &&
    d.length() == nu * nu else {
    abort("feedback_iter: shape mismatch")
  }
  let mut pow_d = mat_identity_flat(nu)
  let mut sum_d = Array::make(nu * nu, 0.0)
  for _s in 0..<steps {
    sum_d = mat_add_flat(sum_d, pow_d)
    pow_d = mat_mul_flat(pow_d, nu, nu, d, nu, nu)
  }
  let sum_c = mat_mul_flat(sum_d, nu, nu, c, nu, nx)
  mat_add_flat(a, mat_mul_flat(b, ny, nu, sum_c, nu, nx))
}

///|
/// 矩陣 Neumann 回饋收斂殘差：‖feedback_iter(steps) − feedback_trace‖。
pub fn feedback_neumann_residual(
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
  d : Array[Double],
  nx : Int32,
  ny : Int32,
  nu : Int32,
  steps : Int32,
) -> Double {
  let exact = feedback_trace(a, b, c, d, nx, ny, nu)
  let approx = feedback_iter(a, b, c, d, nx, ny, nu, steps)
  mat_max_diff(exact, approx)
}

///|
/// 純量守衛延遲疊代：y₀ = 0, y_{t+1} = a + b · y_t（1×1 回饋跡特例）。
pub fn guarded_iter(a : Double, b : Double, steps : Int32) -> Double {
  guard steps >= 0 else { abort("guarded_iter: steps must be >= 0") }
  let mut y = 0.0
  for _ in 0..<steps {
    y = a + b * y
  }
  y
}

///|
/// T5-trace-4(a) 守衛收斂殘差（|b| < 1）：|y_T − a/(1−b)|。
pub fn guarded_converge_residual(
  a : Double,
  b : Double,
  steps : Int32,
) -> Double {
  guard b.abs() < 1.0 else {
    abort("guarded_converge_residual: need |b| < 1 (guarded contraction)")
  }
  (guarded_iter(a, b, steps) - a / (1.0 - b)).abs()
}

///|
/// T5-trace-4(b) 無守衛反例（|b| ≥ 1）：|y_T| / T（b = 1 時線性成長比 = 1.0）。
pub fn unguarded_growth_ratio(b : Double, steps : Int32) -> Double {
  guard steps >= 1 else { abort("unguarded_growth_ratio: steps must be >= 1") }
  guarded_iter(1.0, b, steps).abs() / steps.to_double()
}

///|
/// ---------------- 三空間特化（T5-trace-5）----------------
/// [正交空間] 正交投影之跡等於秩（Tr(QᵀQ) = rank(Q)）且跡具循環不變性 Tr(AB) = Tr(BA)。
pub fn trace_orth_check() -> Bool {
  let op = TypedOp(inn=4, out=3, [
    1.0, 2.0, 0.0, 1.0, 0.0, 1.0, 1.0, 2.0, 1.0, 3.0, 1.0, 3.0,
  ])
  let p = op_orth_projector(op)
  let r = @markov.rank_k(op.m)
  let tr_p = partial_trace(@markov.contiguous_buf(p.m), 1, 1, 4)[0]
  let a = TypedOp(inn=3, out=2, [1.0, -0.5, 2.0, 0.5, 1.5, -1.0])
  let b = TypedOp(inn=2, out=3, [0.5, 1.0, -1.0, 2.0, 1.5, 0.5])
  let tr_ab = partial_trace(@markov.contiguous_buf(op_compose(a, b).m), 1, 1, 2)[0]
  let tr_ba = partial_trace(@markov.contiguous_buf(op_compose(b, a).m), 1, 1, 3)[0]
  (tr_p - r.to_double()).abs() < 1.0e-10 && (tr_ab - tr_ba).abs() < 1.0e-10
}

///|
/// [對偶空間] 偏跡與伴隨交換：Tr^X(f†) = (Tr^X(f))†，且 (Tr_fb(M))† = Tr_fb(M†)。
pub fn trace_dual_check() -> Bool {
  let f = TypedOp(
    inn=4,
    out=6,
    [
      for idx in 0..<24 => ((idx * 7 + 3) % 11 - 5).to_double() * 0.25
    ],
  )
  let lhs = partial_trace_op(op_adjoint(f), 3, 2, 2)
  let rhs = op_adjoint(partial_trace_op(f, 2, 3, 2))
  let e1 = op_max_diff(lhs, rhs)
  // 回饋對偶：(A + B(I-D)^{-1}C)^T = A^T + C^T(I-D^T)^{-1}B^T
  let a = [0.2, 0.1, -0.3, 0.4]
  let b = [0.5, -0.2, 0.1, 0.3]
  let c = [0.4, 0.0, -0.1, 0.2]
  let d = [0.2, 0.1, -0.1, 0.3]
  let fb_t = mat_transpose_flat(feedback_trace(a, b, c, d, 2, 2, 2), 2, 2)
  let dual_fb = feedback_trace(
    mat_transpose_flat(a, 2, 2),
    mat_transpose_flat(c, 2, 2),
    mat_transpose_flat(b, 2, 2),
    mat_transpose_flat(d, 2, 2),
    2,
    2,
    2,
  )
  let e2 = mat_max_diff(fb_t, dual_fb)
  e1 < 1.0e-12 && e2 < 1.0e-12
}

///|
/// [商空間] 矩陣回饋 Neumann 疊代指數收斂至精確閉迴路，且對回饋空間相似變換不變。
pub fn trace_quot_check() -> Bool {
  let a = [0.5, 0.1, 0.0, 0.3]
  let b = [0.4, 0.2, -0.1, 0.5]
  let c = [0.3, -0.2, 0.2, 0.4]
  let d = [0.25, 0.1, -0.1, 0.2]
  let e_neumann = feedback_neumann_residual(a, b, c, d, 2, 2, 2, 40)
  // 相似變換 P（回饋子空間座標變換不改寫外部 I/O 算子）
  let p = [2.0, 1.0, 0.5, 1.5]
  let pinv = @markov.contiguous_buf(
    @markov.invert_square(@markov.Kernel::flat(rows=2, cols=2, p)),
  )
  let b2 = mat_mul_flat(b, 2, 2, pinv, 2, 2)
  let c2 = mat_mul_flat(p, 2, 2, c, 2, 2)
  let d2 = mat_mul_flat(mat_mul_flat(p, 2, 2, d, 2, 2), 2, 2, pinv, 2, 2)
  let e_sim = mat_max_diff(
    feedback_trace(a, b, c, d, 2, 2, 2),
    feedback_trace(a, b2, c2, d2, 2, 2, 2),
  )
  e_neumann < 1.0e-11 && e_sim < 1.0e-12
}
