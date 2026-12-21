// ⑪ 語料 I/O 測試（T-lm-corpus-1..2）

///|
async test "T-lm-corpus-1 語料 gz 讀取：文字解壓一致（en_k8）" {
  // en_k8 含未核對授權之第三方讀本，不入版本庫；全新 clone 無此檔時跳過。
  if !@corpus.exists("lm/data/en_k8.txt.gz") {
    return
  }
  let s = @corpus.load_gzip_text("lm/data/en_k8.txt.gz")
  assert_true(s.char_length() > 20, msg="non-empty")
  assert_true(s.contains("the"), msg="contains sample text")
  assert_true(@corpus.exists("lm/data/en_k8.txt.gz"), msg="exists")
  assert_true(@corpus.size_of("lm/data/en_k8.txt.gz") > 0L, msg="size positive")
}

///|
async test "T-lm-corpus-2 缺檔行為：不存在的路徑抛出（不回傳空字串）" {
  let mut raised = false
  try {
    let _ = @corpus.load_gzip_text("lm/corpus/no_such_file_xyz.gz")
  } catch {
    _ => raised = true
  }
  assert_true(raised, msg="missing file raises")
}
