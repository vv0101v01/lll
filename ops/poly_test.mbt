// 多項式函子範疇

///|
fn poly_p() -> @ops.Poly {
  @ops.mk_poly([2, 1])
}

///|
fn poly_q() -> @ops.Poly {
  @ops.mk_poly([1, 1])
}

///|
fn poly_r() -> @ops.Poly {
  @ops.mk_poly([2])
}

///|
test "T5-poly-1 恆等律：P∘1 ≅ P ≅ 1∘P" {
  assert_true(
    @ops.poly_equiv(@ops.poly_compose(poly_p(), @ops.poly_unit()), poly_p()),
    msg="P∘1 ≅ P",
  )
  assert_true(
    @ops.poly_equiv(@ops.poly_compose(@ops.poly_unit(), poly_p()), poly_p()),
    msg="1∘P ≅ P",
  )
}

///|
test "T5-poly-2 結合律：P∘(Q∘R) ≅ (P∘Q)∘R" {
  let left = @ops.poly_compose(poly_p(), @ops.poly_compose(poly_q(), poly_r()))
  let right = @ops.poly_compose(@ops.poly_compose(poly_p(), poly_q()), poly_r())
  assert_true(
    @ops.poly_equiv(left, right),
    msg="結合律（arity 多重集相等）",
  )
}

///|
test "T5-poly-3 涵子性：map(id)、map(g∘f) = map(g)∘map(f)" {
  let data : Array[Array[Double]] = [[1.0, 2.0], [3.0]]
  close5(@ops.poly_map_id_residual(poly_p(), data), 0.0, 1.0e-12)
  let f = fn(x : Double) -> Double { 2.0 * x + 1.0 }
  let g = fn(x : Double) -> Double { x * x }
  close5(@ops.poly_map_compose_residual(poly_p(), data, f, g), 0.0, 1.0e-12)
}
