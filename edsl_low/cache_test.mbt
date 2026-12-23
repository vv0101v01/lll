// 底層優化（T2-pf-1..3）

///|
test "T2-pf-1 Cache Line：行主序命中率 > stride 遊走" {
  // 行主序：連續走 16 元素、4 條 line（每 line 4 元素）、窗口 4 → 高命中
  let row_major = Array::make(16, 0.0)
  for i in 0..<16 {
    row_major[i] = (i * 8).to_double()
  }
  let (rm_hit, rm_miss) = @edsl_low.cl_stats(row_major, 4, 4)
  assert_true(
    rm_hit + rm_miss > 0.999 && rm_hit + rm_miss < 1.001,
    msg="率和 = 1",
  )
  assert_true(rm_hit > 0.5, msg="行主序高命中")
  // stride=4（跨 line 遊走）、窗口 1 → 全未命中
  let strided = Array::make(8, 0.0)
  for i in 0..<8 {
    strided[i] = (i * 4 * 8).to_double()
  }
  let (st_hit, st_miss) = @edsl_low.cl_stats(strided, 4, 1)
  assert_true(
    st_hit < 1.0e-9 && st_miss > 0.999,
    msg="stride 跨 line 全未命中",
  )
  assert_true(rm_hit > st_hit, msg="行主序 > stride（模式比較）")
}

///|
test "T2-pf-2 DMA 分段：分段搬運 = 直接複製（等價性）" {
  let src = Array::make(17, 0.0)
  for i in 0..<17 {
    src[i] = (i * 3).to_double()
  }
  let staging = Array::make(5, -1.0)
  let out = @edsl_low.dma_stage(src, 3, 11, staging, 4)
  assert_true(out.length() == 11, msg="長度一致")
  let mut ok = true
  for i in 0..<11 {
    if out[i] != src[3 + i] {
      ok = false
    }
  }
  assert_true(ok, msg="分段 = 直接複製（無撕裂）")
}

///|
test "T2-pf-3 雙緩衝：front 寫入、swap 零拷貝切換" {
  let b = @edsl_low.DblBuf(4)
  @edsl_low.write_active(b, 0, 7.5)
  check_close(b.front[0], 7.5, 1.0e-12)
  check_close(b.back[0], 0.0, 1.0e-12)
  @edsl_low.swap_buf(b)
  // 切換後：舊 front 成為 back（值保留 = 引用交換、零拷貝）
  check_close(b.back[0], 7.5, 1.0e-12)
  check_close(b.front[0], 0.0, 1.0e-12)
  // 新活躍面寫入不影響背面
  @edsl_low.write_active(b, 1, 3.25)
  check_close(b.front[1], 3.25, 1.0e-12)
  check_close(b.back[1], 0.0, 1.0e-12)
}
