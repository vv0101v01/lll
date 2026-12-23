// 範疇2 · 神經張量融合層之雙向光學（T-ntf-lens-1..2）

///|
test "T-ntf-lens-1 put∘get = id：r ≥ rank K 時往返無損" {
  // 秩 2 之 3×4 張量：Q 張滿列空間時 put(get(K)) = K
  let k = @markov.Kernel(rows=3, cols=4, fn(i, j) {
    (i + 1).to_double() * (j + 2).to_double() +
    (2.0 - i.to_double()) * (j.to_double() - 1.0)
  })
  let (_, q) = @optics.ntf_project_store(k, 2)
  check_close2(@optics.ntf_lens_roundtrip_residual(k, q), 0.0, 1.0e-10)
  // 座標維度 = r；讀出座標 shape 正確
  let c = @optics.ntf_lens_get(k, q)
  assert_eq(c.rows, 3)
  assert_eq(c.cols, 2)
  // r < rank 時往返有損（透鏡資訊被商掉）
  let (_, q1) = @optics.ntf_project_store(k, 1)
  assert_true(
    @optics.ntf_lens_roundtrip_residual(k, q1) > 1.0e-3,
    msg="r < rank 時往返必有損",
  )
}

///|
test "T-ntf-lens-2 自由能收縮律：ρ ≤ 1、λ = 0 時 ρ = 1" {
  let k = @markov.random_kernel(4, 4, 911)
  check_close2(@optics.ntf_lens_shrink_residual(k, 0.0, 1.0e-3), 0.0, 1.0e-12)
  check_close2(@optics.ntf_lens_shrink_ratio(k, 0.0, 1.0e-3), 1.0, 1.0e-12)
  // λ > 0：嚴格收縮
  let rho = @optics.ntf_lens_shrink_ratio(k, 0.05, 1.0e-3)
  assert_true(rho < 1.0, msg="λ > 0 必收縮")
  assert_true(rho > 0.5, msg="小 λ 只輕微收縮")
  // 寫回張量之能量比與譜公式一致
  let (out, rho2) = @optics.ntf_fe_store(k, 0.05, 1.0e-3)
  check_close2(rho2, @markov.fro2(out) / @markov.fro2(k), 1.0e-9)
  // eDSL 語法：滿秩讀取往返無損；收縮律殘差 = |ρ − 1|
  let (r1, r2) = @optics.NtfLens(
    k,
    read=@optics.ntf_project_store(k, 4).1,
    fe=FreeEnergy(lambda=0.05),
  ).run()
  check_close2(r1, 0.0, 1.0e-10)
  assert_true(r2 < 1.0e-12, msg="收縮律殘差 \{r2}")
}
