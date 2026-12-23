// 範疇3 · 融合層之對偶空間自由能步（T-ntf-free-1..3）

///|
test "T-ntf-free-1 配對恆等式 ⟨PE,E⟩ = ‖PE‖²" {
  let k = @markov.random_kernel(4, 5, 921)
  let (_, q) = @optics.ntf_project_store(k, 2)
  close3(@fep.ntf_free_pairing_residual(k, q), 0.0, 1.0e-12)
  // 以「誤差」而非觀測作輸入亦成立（伴隨步對任何張量皆自伴）
  let e = @markov.Kernel(rows=4, cols=5, fn(i, j) {
    (i.to_double() - 0.5) * (j.to_double() + 0.25)
  })
  close3(@fep.ntf_free_pairing_residual(e, q), 0.0, 1.0e-12)
}

///|
test "T-ntf-free-2 單調下降與一步歸零" {
  let k = @markov.random_kernel(4, 5, 922)
  let (_, q) = @optics.ntf_project_store(k, 2)
  let zero = @markov.Kernel(rows=4, cols=5, fn(_, _) { 0.0 })
  let ratio = @fep.ntf_free_descent_ratio(k, zero, q)
  assert_true(ratio < 1.0, msg="殘差須嚴格下降")
  assert_true(ratio > 0.0, msg="部分投影不可一步歸零")
  // E ∈ range(P)：q 張滿列空間（r = rank）⇒ 一步歸零
  let (_, qf) = @optics.ntf_project_store(k, 4)
  close3(@fep.ntf_free_descent_ratio(k, zero, qf), 0.0, 1.0e-12)
  // 更新後之儲存滿足自由能極小（誤差範數為 0）
  let (t2, _, after) = @fep.ntf_free_step(k, zero, qf)
  close3(after, 0.0, 1.0e-10)
  close3(@markov.max_diff(t2, k), 0.0, 1.0e-10)
}

///|
test "T-ntf-free-3 最優步長：η* 使二次型取極小" {
  let k = @markov.random_kernel(3, 4, 923)
  let (_, q) = @optics.ntf_project_store(k, 2)
  let e = k
  let eta = @fep.ntf_free_optimal_eta(e, q)
  assert_true(eta > 0.0, msg="步長為正")
  // 對 η 之兩側擾動皆使 ‖E − ηPE‖² 上升
  let p = @markov.matmul(@markov.transpose(q), q)
  let pe = @markov.matmul(e, p)
  let f = fn(x : Double) {
    let r = @markov.Kernel(rows=3, cols=4, fn(i, j) {
      @markov.at(e, i, j) - x * @markov.at(pe, i, j)
    })
    @optics.fro2(r)
  }
  assert_true(f(eta) <= f(eta * 0.5), msg="η* 為極小（左）")
  assert_true(f(eta) <= f(eta * 1.5), msg="η* 為極小（右）")
  // eDSL 語法
  let (_, before, after) = @fep.NtfFree(
    k,
    store=@markov.Kernel(rows=3, cols=4, fn(_, _) { 0.0 }),
    onto=q,
  ).run()
  assert_true(after <= before, msg="eDSL 對偶步單調")
}
