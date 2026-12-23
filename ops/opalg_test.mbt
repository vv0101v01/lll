// 操作元代數與跡么半範疇

// —— 操作元代數 ——

///|
fn markov_p() -> @ops.TypedOp {
  // 3 狀態馬可夫核
  @ops.markov_op([0.7, 0.2, 0.1, 0.1, 0.8, 0.1, 0.2, 0.2, 0.6], 3)
}

///|
fn markov_q() -> @ops.TypedOp {
  @ops.markov_op([0.5, 0.5, 0.0, 0.3, 0.4, 0.3, 0.0, 0.6, 0.4], 3)
}

///|
test "T5-opalg-1 馬可夫算子複合封閉" {
  close5(@ops.markov_closure_residual([markov_p(), markov_q()]), 0.0, 1.0e-9)
}

///|
test "T5-opalg-2 伴隨反同態 + 張量相容 + 對合" {
  let f = @ops.TypedOp(inn=2, out=3, [1.0, 0.5, 0.0, 2.0, 1.0, 0.0])
  let g = @ops.TypedOp(inn=3, out=2, [1.0, 0.0, 0.0, 1.0, 2.0, 0.0])
  close5(@ops.adjoint_compose_residual(f, g), 0.0, 1.0e-12)
  close5(
    @ops.adjoint_tensor_residual(
      f,
      @ops.TypedOp(inn=2, out=2, [0.0, 1.0, 1.0, 0.0]),
    ),
    0.0,
    1.0e-12,
  )
  close5(@ops.adjoint_involution_residual(f), 0.0, 1.0e-12)
}

///|
test "T5-opalg-2 秩一馬可夫投影冪等" {
  close5(@ops.markov_projector_idempotent_residual(3), 0.0, 1.0e-12)
}

// —— 跡么半範疇與延遲保護 ——

///|
test "T5-trace-1 曳尾 Tr(τ) = id" {
  close5(@ops.trace_yanking_residual(3), 0.0, 1.0e-12)
}

///|
test "T5-trace-2 消去 II：Tr^{X⊗Y} = Tr^X∘Tr^Y" {
  // f : A⊗X⊗Y → B⊗X⊗Y，a=b=x=y=2 → 8×8 = 64 元
  let f = Array::makei(64, fn(t) { ((t * 7 + 13) % 17).to_double() / 17.0 })
  close5(@ops.trace_vanishing_residual(f, 2, 2, 2, 2), 0.0, 1.0e-12)
}

///|
test "T5-trace-3 自然性（dinaturality）" {
  // f : A⊗X → B⊗Y（(b·y)×(a·x) = 4×4 = 16 元）、g : Y→X
  let f = Array::makei(16, fn(t) { ((t * 5 + 3) % 11).to_double() / 11.0 })
  let g : Array[Int32] = [1, 0]
  close5(@ops.trace_dinaturality_residual(f, g, 2, 2, 2, 2), 0.0, 1.0e-12)
}

///|
test "T5-trace-4 延遲保護：|b|<1 收斂；b=1 線性發散見證" {
  close5(@ops.guarded_converge_residual(1.0, 0.5, 60), 0.0, 1.0e-9)
  close5(@ops.guarded_converge_residual(2.0, -0.25, 60), 0.0, 1.0e-9)
  // 無守衛（b=1）：y_n = n·a → y_n/(n·|a|) = 1（無有限不動點）
  close5(@ops.unguarded_growth_ratio(1.0, 100), 1.0, 1.0e-12)
}

///|
test "panic T5-opalg 回歸：markov_op 拒絕負權重" {
  let _ = @ops.markov_op([1.5, -0.5, 0.5, 0.5], 2)
}

///|
test "panic T5-opalg 回歸：markov_op 拒絕全零列（否則非馬可夫算子）" {
  let _ = @ops.markov_op([1.0, 0.0, 0.0, 0.0], 2)
}
