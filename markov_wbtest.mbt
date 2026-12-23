// 白箱測試：內部輔助與編碼不變量

///|
test "whitebox: normalize_rows 使任意非負表列隨機" {
  let raw = Kernel(rows=2, cols=3, fn(i, j) { (i + j + 1).to_double() })
  let n = normalize_rows(raw)
  assert_true(is_stochastic(n), msg="normalize 後列隨機")
}

///|
test "whitebox: 緊密 rank 打包工具（mask_size/rank_of/expand_key/mask_bits）" {
  // mask_size = 2^{|mask|}（緊密表大小；非全域位元編碼）
  assert_eq(mask_size(0), 1)
  assert_eq(mask_size(1), 2)
  assert_eq(mask_size(4), 2)
  assert_eq(mask_size(5), 4)
  assert_eq(mask_bits(5), [0, 2])
  assert_eq(rank_of(5, 5), 3) // bits 0,2 皆 set → rank 0+1
  assert_eq(rank_of(4, 6), 2) // mask {1,2}：bit2 為 rank1 → 2
  assert_eq(rank_of(2, 7), 2) // mask {0,1,2}：bit1 → rank1 → 2
  // 反函數：expand_key(rank_of(k, m), m) = k & m（逐一驗證全表）
  for k in 0..<8 {
    assert_eq(expand_key(rank_of(k, 0b101), 0b101), k & 0b101)
    assert_eq(expand_key(rank_of(k, 0b110), 0b110), k & 0b110)
  }
}

///|
test "whitebox: tab_at 邊界回 0" {
  let t = [1.0, 2.0]
  assert_eq(tab_at(t, 0), 1.0)
  assert_eq(tab_at(t, 5), 0.0)
}

///|
test "whitebox: is_idn_of / is_disc（重寫輔助）" {
  assert_true(is_idn_of(EId(3), 3), msg="EId(3) 是 id_3")
  assert_true(!is_idn_of(EId(2), 3), msg="尺寸不合")
  assert_true(is_disc(EDisc(2)), msg="EDisc")
  assert_true(!is_disc(EId(2)), msg="非 EDisc")
}

///|
test "回歸：越界的步長佈局不屬 STRIDED（套件外已無法偽造，白盒保留）" {
  let k = Kernel::flat(rows=2, cols=3, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
  let t = strided_to_kernel(strided_transpose(strided_of_kernel(k)))
  assert_true(kernel_has_tag(t, TAG_STRIDED))
  assert_false(kernel_has_tag({ ..t, off: 1, }, TAG_STRIDED))
}
