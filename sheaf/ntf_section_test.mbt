// 範疇4 · 部分張量之截面黏合（T-ntf-sec-1..3）

///|
test "T-ntf-sec-1 限制—黏合律：λ = 0 時 restrict_r(glue(s)) = s" {
  // 秩 1 截面（遮罩取全）
  let k = @markov.Kernel(rows=3, cols=3, fn(i, j) {
    let ui = if i == 0 { 1.0 } else if i == 1 { 2.0 } else { 0.5 }
    let vj = if j == 0 { 1.0 } else if j == 1 { 2.0 } else { 0.5 }
    1.5 * ui * vj
  })
  let s = @sheaf.ntf_section_mask(k, Array::make(9, true))
  let r = @sheaf.ntf_section_rank(s, 1.0e-9)
  assert_eq(r, 1)
  assert_true(
    @sheaf.ntf_section_restrict_residual(s, 0.0, 1.0e-3, 1.0e-9, r) < 1.0e-10,
    msg="λ = 0 之黏合為限制之左逆",
  )
  // λ > 0：收縮使限制—黏合律帶有守恆誤差（> 0，且受收縮量控制）
  let resid = @sheaf.ntf_section_restrict_residual(s, 0.5, 1.0e-3, 1.0e-9, r)
  assert_true(resid > 0.0, msg="自由能收縮下截面被壓低")
  // 部分遮罩：截面秩下降，黏合仍以層座標保持前 r 模態
  let mask = Array::makei(9, fn(t) { t % 2 == 0 })
  let s2 = @sheaf.ntf_section_mask(k, mask)
  let r2 = @sheaf.ntf_section_rank(s2, 1.0e-6)
  assert_true(
    @sheaf.ntf_section_restrict_residual(s2, 0.0, 1.0e-3, 1.0e-6, r2) < 1.0e-8,
    msg="部分截面亦滿足限制—黏合律",
  )
}

///|
test "T-ntf-sec-2 容量單調：黏合只增能量" {
  let k = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    (i.to_double() + 1.0) * (j.to_double() - 2.0)
  })
  let s = @sheaf.ntf_section_mask(k, Array::make(16, true))
  let gain = @sheaf.ntf_section_capacity_gain(s, 0.0, 1.0e-3, 1.0e-9)
  assert_true(gain > 0.0, msg="補全須嚴格增加容量")
  // λ 大使譜收縮：增益可轉負（自由能權衡），此即容量—精度取捨
  let gain_lam = @sheaf.ntf_section_capacity_gain(s, 5.0, 1.0e-3, 1.0e-9)
  assert_true(gain_lam < gain, msg="高溫使容量增益下降")
}

///|
test "T-ntf-sec-3 模態計數：r_obs 與滿維黏合" {
  let k = @markov.Kernel(rows=3, cols=4, fn(i, j) {
    (i + 1).to_double() * (j + 1).to_double() +
    (1.0 - i.to_double()) * (j.to_double() + 0.5)
  })
  let r = @sheaf.ntf_section_rank(k, 1.0e-9)
  assert_eq(r, 2)
  let layer = @sheaf.ntf_section_glue(k, 0.0, 1.0e-3, 1.0e-9)
  // 期望張量只含觀測模態；min(3, 4) − 2 = 1 個模態記入預算 σ̄²
  assert_eq(layer.sigma.length(), 2)
  close4(@markov.max_diff(@optics.ntf_read(layer), k), 0.0, 1.0e-10)
  let mean = (layer.sigma[0] + layer.sigma[1]) / 2.0
  close4(layer.slack, mean * mean, 1.0e-9)
  // eDSL 語法回報 (限制—黏合殘差, 容量增益)
  let (res, gain) = @sheaf.NtfSection(k, rank=2, fe=FreeEnergy(tau=1.0e-9)).run()
  assert_true(res < 1.0e-10, msg="eDSL 限制—黏合律成立")
  assert_true(gain > 0.0, msg="eDSL 容量增益為正")
}
