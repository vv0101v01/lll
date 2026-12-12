// 白箱測試：內部輔助與編碼不變量

///|
test "whitebox: normalize_rows 使任意非負表列隨機" {
  let raw = mk_kernel(2, 3, fn(i, j) { (i + j + 1).to_double() })
  let n = normalize_rows(raw)
  assert_true(is_stochastic(n), msg="normalize 後列隨機")
}

///|
test "whitebox: 遮罩編碼工具（mask_size/rank_of/mask_bits）" {
  assert_eq(mask_size(0), 1)
  assert_eq(mask_size(1), 2)
  assert_eq(mask_size(4), 8)
  assert_eq(mask_size(5), 8)
  assert_eq(mask_bits(5), [0, 2])
  assert_eq(rank_of(5, 5), 3) // bits 0,2 皆 set → rank 0+1
  assert_eq(rank_of(4, 6), 2) // mask {1,2}：bit2 為 rank1 → 2
  assert_eq(rank_of(2, 7), 2) // mask {0,1,2}：bit1 → rank1 → 2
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
