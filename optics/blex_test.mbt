// 精確貝氏透鏡（T2-ex-1..2）

///|
test "T2-ex-1 精確性：put(get(μ)) = μ（全概率/GetPut）" {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
  let o = @markov.random_kernel(3, 4, 351)
  let d = @optics.ExactBayes(prior=mu, likelihood=o)
  check_close2(@optics.ex_getput_residual(d), 0.0, 1.0e-9)
}

///|
test "T2-ex-2 反證法：確定觀測 PutGet=0、噪聲觀測 PutGet>0（矛盾見證）" {
  // 確定觀測：h 為滿射
  let mu = @markov.Kernel::dist(4, fn(x) { [0.1, 0.2, 0.3, 0.4][x] })
  let o_det = @markov.Kernel::det([0, 1, 0, 1], cod=2)
  let d_det = @optics.ExactBayes(prior=mu, likelihood=o_det)
  check_close2(@optics.ex_putget_residual(d_det), 0.0, 1.0e-9)
  // 噪聲觀測：PutGet 殘差 > 0 —— 假設 PutGet 成立 ⇒ 殘差 = 0，與計算矛盾
  let o_noisy = @markov.random_kernel(4, 2, 352)
  let d_noisy = @optics.ExactBayes(prior=mu, likelihood=o_noisy)
  assert_true(
    @optics.ex_putget_residual(d_noisy) > 1.0e-3,
    msg="噪聲破壞 PutGet（反證法）",
  )
}
