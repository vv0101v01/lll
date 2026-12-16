///|
/// ================================================================
/// ⑪ 語料 I/O（第五輪：外部 50–100MB 小說／推理英語語料）
/// ---------------------------------------------------------------
/// Gutenberg 公版英語語料（80 本，解壓後約 77MB；gz 約 29MB）存於
/// lm/data/corpus.gz，每本書前後以 Project Gutenberg 檔頭檔尾標記分隔：
///   "***** BOOK <id> START *****" / "***** BOOK <id> END *****"
/// 本套件只提供 I/O（async fs + gzip + utf8）；純文字處理留在 lm。
/// 支援 wasm 與 native（async fs 之行取決於 core 支援）。
/// ================================================================

///|
/// 讀取 gzip 文字檔（UTF-8；容錯解碼）回傳字串。
pub async fn load_gzip_text(path : String) -> String {
  let gz = @fs.read_binary(path)
  let raw : Bytes = @gzip.decompress(gz)
  @utf8.decode_lossy(raw)
}

///|
/// 檔案是否存在。
pub async fn exists(path : String) -> Bool {
  @fs.exists(path)
}

///|
/// 檔案位元組大小。
pub async fn size_of(path : String) -> Int64 {
  @fs.file_size(path)
}
