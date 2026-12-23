// 範疇5 黑盒輔助

///|
fn close5(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() < eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

// —— 有型操作元 / 對稱多範疇 ——

///|
fn f_ab() -> @ops.TypedOp {
  @ops.TypedOp(inn=2, out=3, [1.0, 0.5, 0.0, 2.0, 1.0, 0.0])
}

///|
fn g_cd() -> @ops.TypedOp {
  @ops.TypedOp(inn=2, out=2, [0.0, 1.0, 1.0, 0.0])
}

///|
fn fp_be() -> @ops.TypedOp {
  @ops.TypedOp(inn=3, out=2, [1.0, 0.0, 0.0, 1.0, 2.0, 0.0])
}

///|
fn gp_df() -> @ops.TypedOp {
  @ops.TypedOp(inn=2, out=4, [1.0, 0.0, 0.0, 1.0, 0.5, 0.0, 0.0, 2.0])
}

///|
test "T5-typed-1 交換律 (f'⊗g')∘(f⊗g) = (f'∘f)⊗(g'∘g)" {
  close5(
    @ops.interchange_residual(f_ab(), g_cd(), fp_be(), gp_df()),
    0.0,
    1.0e-12,
  )
}

///|
test "T5-typed-2 對稱：對合 + 自然性 + 單位律" {
  close5(@ops.swap_involution_residual(2, 3), 0.0, 1.0e-12)
  close5(@ops.swap_natural_residual(f_ab(), g_cd()), 0.0, 1.0e-12)
  close5(@ops.unital_residual(f_ab()), 0.0, 1.0e-12)
}

// —— 線路圖操作元 ——

///|
test "T5-circuit-1 串聯融合重寫不變語意" {
  let a = [f_ab()] // 2→3
  let b = [fp_be(), gp_df()] // 3→2→4
  close5(@ops.fuse_rewrite_residual(a, b), 0.0, 1.0e-12)
}

///|
test "T5-circuit-2 恆等線插入語意不變（頭/中/尾）" {
  let ops = [f_ab(), fp_be(), gp_df()] // 2→3→2→4
  close5(@ops.id_wire_residual(ops, 0), 0.0, 1.0e-12)
  close5(@ops.id_wire_residual(ops, 1), 0.0, 1.0e-12)
  close5(@ops.id_wire_residual(ops, 3), 0.0, 1.0e-12)
}

///|
test "T5-circuit-2 層語意：張量層與單鏈一致（單元素層退化）" {
  let base = 2
  let layers = [[f_ab()], [fp_be()]] // 每層單算子 = 鏈
  let chain = [f_ab(), fp_be()]
  close5(
    @ops.op_max_diff(
      @ops.layer_semantics(base, layers),
      @ops.chain_semantics(base, chain),
    ),
    0.0,
    1.0e-12,
  )
}
