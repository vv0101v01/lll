// TCore · 雙緩衝 · 不物化 V128 FMA（T-ntf-tcore-1..4）

///|
test "T-ntf-tcore-1 不物化等值：二次型與能量皆等於物化參考" {
  let k = @markov.random_kernel(5, 4, 1511)
  let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 1.0e-6)
  let t = layer.core()
  let x = [0.5, -1.25, 2.0, 0.75, -0.5]
  let y = [1.0, -0.25, 0.5, 2.0]
  check_close(
    @edsl_low.tcore_quad_residual(t, @optics.ntf_read(layer), x, y),
    0.0,
    1.0e-12,
  )
  check_close(
    @edsl_low.tcore_energy_residual(t, @optics.ntf_read(layer)),
    0.0,
    1.0e-12,
  )
  // 帶偏移內積與純量版等值（含奇數長度之尾段）
  let buf = @edsl_low.tcore_active(t)
  let n = t.n
  let s = @edsl_low.dot_range_v128(buf, 0, buf, 0, n)
  let mut scalar = 0.0
  for i in 0..<n {
    scalar = scalar + buf[i] * buf[i]
  }
  check_close(
    (s - scalar).abs() / (if scalar > 1.0 { scalar } else { 1.0 }),
    0.0,
    1.0e-14,
  )
}

///|
test "T-ntf-tcore-2 雙緩衝：staging 不可見、swap 生效、swap² = id" {
  let k = @markov.Kernel(rows=3, cols=3, fn(i, j) {
    (i + 1).to_double() * (j + 1).to_double()
  })
  let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 1.0e-9)
  let t = layer.core()
  let e0 = @edsl_low.tcore_energy(t)
  // staged 寫入不影響作用中量測
  let staged = @edsl_low.tcore_stage_sigma(t, 0, 99.0)
  assert_true(
    (@edsl_low.tcore_energy(staged) - e0).abs() <= 0.0,
    msg="staging 不得改變作用中讀數",
  )
  // swap 後反映新值
  let sw = @edsl_low.tcore_swap(staged)
  assert_true(@edsl_low.tcore_energy(sw) > e0, msg="swap 後須看到新值")
  // swap 兩次回到原狀態
  let back = @edsl_low.tcore_swap(sw)
  assert_true(
    (@edsl_low.tcore_energy(back) - e0).abs() <= 0.0,
    msg="swap² 須逐位回到原狀態",
  )
  // 二次型於換手後與物化參考仍等值（緩衝內容一致）
  let x = [1.0, 0.5, -1.0]
  let y = [0.25, 2.0, -0.5]
  check_close(
    @edsl_low.tcore_quad_residual(
      @edsl_low.tcore_swap(@edsl_low.tcore_swap(t)),
      @optics.ntf_read(layer),
      x,
      y,
    ),
    0.0,
    1.0e-12,
  )
}

///|
test "T-ntf-tcore-3 搬運節省：打包長度 < 稠密張量、無物化寫入" {
  let k = @markov.random_kernel(8, 8, 1512)
  // 低秩：r = 2（tau < 0 停用補全，δ 極小 ⇒ 取數值秩）
  let lowrank = @markov.Kernel(rows=8, cols=8, fn(i, j) {
    (i.to_double() + 1.0) * (j.to_double() - 1.0) +
    (2.0 - i.to_double()) * (j.to_double() + 0.5)
  })
  let layer = @optics.ntf_fuse(lowrank, 0.0, 1.0e-3, -1.0, 1.0e-12)
  let t = layer.core()
  assert_true(
    @edsl_low.tcore_traffic(t) < @edsl_low.tcore_dense_traffic(t),
    msg="打包長度須小於稠密張量",
  )
  assert_true(@edsl_low.tcore_traffic_ratio(t) < 1.0, msg="流量比 < 1")
  // 滿秩時亦正確（僅不節省）
  let full = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 0.0)
  check_close(
    @edsl_low.tcore_energy_residual(full.core(), @optics.ntf_read(full)),
    0.0,
    1.0e-12,
  )
}

///|
test "T-ntf-tcore-4 下溢截斷：沖零計數與能量損失受界" {
  let k = @markov.random_kernel(4, 4, 1513)
  let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, 1.0e-9, 0.0) // 含補全之小譜
  let t = layer.core()
  let e0 = @edsl_low.tcore_energy(t)
  let (t2, cnt) = @edsl_low.tcore_flush_underflow(t, 1.0e-6)
  let e1 = @edsl_low.tcore_energy(t2)
  assert_true(cnt >= 0 && cnt <= t.n, msg="沖零數不超過模態數")
  assert_true(e1 <= e0 + 1.0e-18, msg="沖零不增能量")
  assert_true(
    e0 - e1 <= 1.0e-12 * t.n.to_double() + 1.0e-18,
    msg="能量損失受 uf²·n 界控",
  )
  // 沖零後所有譜值 ≥ uf 或恰為 0
  let buf = @edsl_low.tcore_active(t2)
  for i in 0..<t2.n {
    assert_true(
      buf[i] == 0.0 || buf[i] >= 1.0e-6,
      msg="沖零後無亞門檻值",
    )
  }
}

///|
test "T-ntf-tcore-5 NtfTcore 端到端（不物化等值＋流量比）" {
  let k = @markov.random_kernel(6, 5, 1503)
  let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 1.0e-6)
  let x = [0.5, -1.0, 2.0, 0.25, -0.75, 1.5]
  let y = [1.0, -0.5, 0.25, 2.0, -1.5]
  let (quad_res, traffic_hi) = @edsl_low.NtfTcore(layer.core(), x~, y~).run()
  check_close(quad_res, 0.0, 1.0e-12)
  // 流量比由秩決定：全秩核 > 1（無節省）、低秩核 < 1（有節省）
  assert_true(traffic_hi > 1.0, msg="全秩核流量比應 > 1（實測 2.0）")
  let lowrank = @markov.Kernel(rows=6, cols=5, fn(i, j) {
    (i.to_double() + 1.0) * (j.to_double() - 1.0) +
    (2.0 - i.to_double()) * (j.to_double() + 0.5)
  })
  let l2 = @optics.ntf_fuse(lowrank, 0.0, 1.0e-3, -1.0, 1.0e-12)
  let (quad_res2, traffic) = @edsl_low.NtfTcore(l2.core(), x~, y~).run()
  check_close(quad_res2, 0.0, 1.0e-12)
  assert_true(
    traffic > 0.0 && traffic < 1.0,
    msg="低秩時流量應較稠密小",
  )
  // 打包後不物化能量亦等值（獨立路徑）
  let t = layer.core()
  check_close(
    @edsl_low.tcore_energy_residual(t, @optics.ntf_read(layer)),
    0.0,
    1.0e-12,
  )
}

///|
test "T-ntf-tcore-2 回歸：連續 staging 累積，swap 一次全部發布" {
  let layer = @optics.ntf_fuse(
    @markov.random_kernel(4, 4, 1511),
    0.0,
    1.0e-3,
    -1.0,
    0.0,
  )
  let t = layer.core()
  assert_true(t.n >= 2, msg="需至少兩個模態")
  let s0 = @edsl_low.tcore_active(t)[0]
  let s1 = @edsl_low.tcore_active(t)[1]
  let a = @edsl_low.tcore_stage_sigma(t, 0, 99.0)
  let b = @edsl_low.tcore_stage_sigma(a, 1, 88.0)
  // 發布前：作用中緩衝不變
  assert_eq(@edsl_low.tcore_active(b)[0], s0)
  assert_eq(@edsl_low.tcore_active(b)[1], s1)
  // swap 後兩筆寫入都須可見
  let sw = @edsl_low.tcore_swap(b)
  assert_eq(@edsl_low.tcore_active(sw)[0], 99.0)
  assert_eq(@edsl_low.tcore_active(sw)[1], 88.0)
  // 下一輪 staging 以新的作用中內容為底
  let sw2 = @edsl_low.tcore_swap(@edsl_low.tcore_stage_sigma(sw, 0, 7.0))
  assert_eq(@edsl_low.tcore_active(sw2)[0], 7.0)
  assert_eq(@edsl_low.tcore_active(sw2)[1], 88.0)
  // 第三輪：不得沿用兩輪前殘留在非作用中緩衝的內容
  let sw3 = @edsl_low.tcore_swap(@edsl_low.tcore_stage_sigma(sw2, 1, 5.0))
  assert_eq(@edsl_low.tcore_active(sw3)[0], 7.0)
  assert_eq(@edsl_low.tcore_active(sw3)[1], 5.0)
}

///|
test "T-ntf-tcore-4 回歸：flush_underflow 不得丟棄未發布的暫存寫入" {
  let layer = @optics.ntf_fuse(
    @markov.random_kernel(4, 4, 1511),
    0.0,
    1.0e-3,
    -1.0,
    0.0,
  )
  let t = layer.core()
  let a = @edsl_low.tcore_stage_sigma(t, 0, 99.0)
  let b = @edsl_low.tcore_stage_sigma(a, 1, 1.0e-9)
  let (f, cnt) = @edsl_low.tcore_flush_underflow(b, 1.0e-6)
  assert_eq(cnt, 1)
  assert_eq(@edsl_low.tcore_active(f)[0], 99.0)
  assert_eq(@edsl_low.tcore_active(f)[1], 0.0)
}
