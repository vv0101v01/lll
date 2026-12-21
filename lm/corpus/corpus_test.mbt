// ⑪ 語料 I/O 測試（T-lm-corpus-1..3；第六輪：pool_a）

///|
async test "T-lm-corpus-1 語料 gz 讀取：文字解壓一致（supp_pd_science）" {
  // 第六輪起以 in-repo 的 supp_pd_science.txt.gz 驗 gz 路徑
  // （舊版指 en_k8——該檔不入庫，測試從未執行過，屬死測試，已修）。
  let s = @corpus.load_gzip_text("lm/data/supp_pd_science.txt.gz")
  assert_true(s.char_length() > 20, msg="non-empty")
  assert_true(s.contains("the"), msg="contains sample text")
  assert_true(@corpus.exists("lm/data/supp_pd_science.txt.gz"), msg="exists")
  assert_true(
    @corpus.size_of("lm/data/supp_pd_science.txt.gz") > 0L,
    msg="size positive",
  )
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

///|
async test "T-lm-corpus-3 pool_a 清單完整性：101 檔、split 93/8、總位元組 36,495,192" {
  let paths = @corpus.read_list("lm/data/pool_a_manifest.txt")
  assert_true(paths.length() == 101, msg="manifest 101 paths")
  let splits = @corpus.read_list("lm/data/pool_a_split.txt")
  let train = @corpus.filter_split(paths, splits, "train")
  let val = @corpus.filter_split(paths, splits, "val")
  assert_true(train.length() == 93, msg="train 93")
  assert_true(val.length() == 8, msg="val 8")
  assert_true(
    train.length() + val.length() == paths.length(),
    msg="partition covers manifest",
  )
  let mut total = 0L
  for p in paths {
    let full = "lm/data/pool_a/" + p
    assert_true(@corpus.exists(full), msg=p)
    total = total + @corpus.size_of(full)
  }
  assert_true(total == 36495192L, msg="total bytes 36,495,192")
  // load_text 煙霧測試：manifest 首檔可讀且非空
  let first = @corpus.load_text("lm/data/pool_a/" + paths[0])
  assert_true(first.char_length() > 0, msg="first file non-empty")
}
