///|
test "T-lm-corpus-3 回歸：CRLF 清單不得把 \\r 帶進路徑" {
  assert_eq(list_lines("a.txt\r\n# 註解\r\n\r\nb/c.txt\r\n"), [
    "a.txt", "b/c.txt",
  ])
  assert_eq(list_lines("a.txt\nb/c.txt"), ["a.txt", "b/c.txt"])
}
