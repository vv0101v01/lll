// 範疇2 · 神經張量融合層 eDSL 計數與可調用性（T-ntf-edsl-1）

///|
test "T-ntf-edsl-1 範疇2 神經張量 eDSL：5 種語法全部可調用（22–26）" {
  assert_eq(@optics.ntf_edsl_export(), 5)
  let k = @markov.random_kernel(4, 4, 611)
  let layer = @optics.e_ntf_fill(k, 0.0, 1.0e-3, 1.0e-9, 0.0)
  assert_true(
    @optics.ntf_layer_params(layer) > 0,
    msg="融合層句柄有參數",
  )
  let p = @optics.e_ntf_project(k, 2)
  assert_true(@markov.max_diff(p, p) < 1.0e-12, msg="投影儲存可調用")
  let (_, _, cons) = @optics.e_ntf_tail(
    k, 0.0, 1.0e-3, 1.0e-9, 0.0, 1.0, 1.0e-30,
  )
  assert_true(cons.abs() < 1.0e-6, msg="幾何尾巴守恆可調用")
  let (res, ratio) = @optics.e_ntf_tcore(layer, [1.0, 0.0, 0.0, 0.0], [
    0.0, 1.0, 0.0, 0.0,
  ])
  assert_true(res.abs() < 1.0e-9 && ratio > 0.0, msg="tcore 不物化可調用")
}
