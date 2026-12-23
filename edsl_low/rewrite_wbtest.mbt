// 白箱測試：圖重寫的內部輔助

///|
test "whitebox: is_idn_of / is_disc（重寫輔助）" {
  assert_true(is_idn_of(EId(3), 3), msg="EId(3) 是 id_3")
  assert_true(!is_idn_of(EId(2), 3), msg="尺寸不合")
  assert_true(is_disc(EDisc(2)), msg="EDisc")
  assert_true(!is_disc(EId(2)), msg="非 EDisc")
}
