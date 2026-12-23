///|
/// ---------------- 範疇5.3：馬可夫子操作元與伴隨代數（OpAlg）----------------
/// 建構於範疇1 `@markov` 隨機性與伴隨結構（零重複實作）：
///   - `is_markov_op` 直接委派 `@markov.is_stochastic(op.m)`；
///   - `is_col_stochastic_op` 對應 `op_from_markov(k)` 之行隨機影像；
///   - `markov_projector` 為完備圖均勻投影 `J_n / n`（同時為列隨機、行隨機、對稱正交投影）；
///   - 伴隨三律（對合／反同態／張量相容）直接銜接 `@markov.dual_adjoint`。
///
/// 定理：
///   T5-opalg-1 馬可夫子操作元封閉性（複合與張量積仍為隨機核）。
///   T5-opalg-2 馬可夫投影冪等性：P ∘ P = P。
///   T5-opalg-3 伴隨對合、反同態與張量相容性。

///|
/// 將非負權重（n×n 平面列主序）逐列歸一為列隨機 `TypedOp`。
pub fn markov_op(weights : Array[Double], n : Int32) -> TypedOp {
  guard n >= 1 && weights.length() == n * n else {
    abort("markov_op: shape mismatch")
  }
  let vals = Array::make(n * n, 0.0)
  for r in 0..<n {
    let mut s = 0.0
    for c in 0..<n {
      let w = weights[r * n + c]
      guard !w.is_nan() && w >= 0.0 else {
        abort("markov_op: weights must be non-negative")
      }
      s = s + w
    }
    guard s > 0.0 && !s.is_inf() else {
      abort("markov_op: each row needs a positive finite weight sum")
    }
    for c in 0..<n {
      vals[r * n + c] = weights[r * n + c] / s
    }
  }
  TypedOp(inn=n, out=n, vals)
}

///|
/// 檢查 `op` 是否為列隨機算子（直接委派範疇1 `@markov.is_stochastic`）。
pub fn is_markov_op(op : TypedOp) -> Bool {
  @markov.is_stochastic(op.m)
}

///|
/// 檢查 `op` 是否為行隨機算子（即 `op_from_markov(k)` 之像，每行和 = 1）。
pub fn is_col_stochastic_op(op : TypedOp) -> Bool {
  @markov.is_stochastic(@markov.transpose(op.m))
}

///|
/// 列隨機偏離度（0 ⇔ 精確列隨機；非負違規／NaN 皆反映於殘差）。
fn row_stochastic_defect(op : TypedOp) -> Double {
  let mut err = 0.0
  for r in 0..<op.out {
    let mut s = 0.0
    for c in 0..<op.inn {
      let v = op_at(op, r, c)
      if v.is_nan() {
        return v
      }
      if v < 0.0 {
        let neg = -v
        if neg > err {
          err = neg
        }
      }
      s = s + v
    }
    let e = (s - 1.0).abs()
    if e > err {
      err = e
    }
  }
  err
}

///|
/// T5-opalg-1 馬可夫子操作元封閉性殘差：
/// 對 ops = [p₁, ..., p_k]（皆列隨機），檢查順序複合與前兩項張量積之列隨機偏離度。
pub fn markov_closure_residual(ops : Array[TypedOp]) -> Double {
  guard ops.length() >= 1 else {
    abort("markov_closure_residual: non-empty ops required")
  }
  let n0 = ops[0].inn
  let comp = chain_semantics(n0, ops)
  let mut err = row_stochastic_defect(comp)
  if ops.length() >= 2 {
    err = @markov.max_err(err, row_stochastic_defect(op_tensor(ops[0], ops[1])))
  }
  err
}

///|
/// 均勻馬可夫投影 P_n = (1/n)·𝟏𝟏ᵀ（同時為正交投影、列隨機、行隨機）。
fn markov_projector(n : Int32) -> TypedOp {
  guard n >= 1 else { abort("markov_projector: n must be >= 1") }
  let w = 1.0 / n.to_double()
  TypedOp(inn=n, out=n, Array::make(n * n, w))
}

///|
/// T5-opalg-2 馬可夫投影冪等殘差：‖P_n ∘ P_n − P_n‖。
pub fn markov_projector_idempotent_residual(n : Int32) -> Double {
  let p = markov_projector(n)
  op_max_diff(op_compose(p, p), p)
}

///|
/// T5-opalg-3(a) 伴隨對合殘差：‖(f†)† − f‖。
pub fn adjoint_involution_residual(f : TypedOp) -> Double {
  op_max_diff(f.adjoint().adjoint(), f)
}

///|
/// T5-opalg-3(b) 伴隨反同態殘差：‖(f∘g)† − g†∘f†‖。
pub fn adjoint_compose_residual(f : TypedOp, g : TypedOp) -> Double {
  op_max_diff(op_compose(f, g).adjoint(), op_compose(g.adjoint(), f.adjoint()))
}

///|
/// T5-opalg-3(c) 伴隨張量相容殘差：‖(f⊗g)† − f†⊗g†‖。
pub fn adjoint_tensor_residual(f : TypedOp, g : TypedOp) -> Double {
  op_max_diff(op_tensor(f, g).adjoint(), op_tensor(f.adjoint(), g.adjoint()))
}
