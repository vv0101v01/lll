// 變分／近似貝氏（T2-vb-1..2）

///|
test "T2-vb-1 ELBO 落界恒等式：ln ν − ELBO = KL(p‖q) ≥ 0；q=p 等號" {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let o = @markov.random_kernel(3, 2, 361)
  let eb = @optics.ExactBayes(prior=mu, likelihood=o)
  let p = @optics.ex_post(eb, 0)
  let q = @markov.Kernel::dist(3, fn(x) { [0.5, 0.25, 0.25][x] })
  let gap = @optics.elbo_gap(mu, o, 0, q)
  check_close2(gap, @optics.kl_q_post(mu, o, 0, q), 1.0e-9)
  assert_true(gap >= -1.0e-9, msg="ELBO 落界")
  // q = p：等號
  check_close2(@optics.elbo_gap(mu, o, 0, p), 0.0, 1.0e-9)
}

///|
test "T2-vb-2 機率法：真子族上存在嚴格次優 q（由投影見證）" {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.4, 0.3, 0.2, 0.1][x] })
  let o = @markov.random_kernel(4, 2, 362)
  let eb = @optics.ExactBayes(prior=mu, likelihood=o)
  let p = @optics.ex_post(eb, 1)
  // 族 Q_S：S 缺少 x=3（p 在其上有質量 ⇒ 嚴格 gap）
  let s_mask = 0b0111
  assert_true(
    @markov.at(p, 0, 3) > 1.0e-6,
    msg="後驗在 S 外有質量（隨機實例）",
  )
  let q = @optics.project_to_support(p, s_mask)
  let gap = @optics.elbo_gap(mu, o, 1, q)
  assert_true(gap > 1.0e-4, msg="存在嚴格次優 q（gap > 0 見證）")
  check_close2(gap, @optics.kl_q_post(mu, o, 1, q), 1.0e-9)
}

///|
test "T2-vb-3/4/5 三空間特化：q* 嚴格極小、Fenchel 配對、support 投影" {
  assert_true(@optics.vb_orth_check(), msg="vb_orth 正交")
  assert_true(@optics.vb_dual_check(), msg="vb_dual 對偶")
  assert_true(@optics.vb_quot_check(), msg="vb_quot 商")
}
