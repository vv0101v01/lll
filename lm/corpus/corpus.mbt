///|
/// ================================================================
/// ⑪ 語料 I/O（第六輪：pool_a 入庫語料，2026-12-21 起）
/// ---------------------------------------------------------------
/// 語料：lm/data/pool_a/（101 檔、全 ASCII；PD 84 ＋ CC BY 13 ＋ CC BY-SA 4；
/// 本目錄僅收語言檔，MANIFEST.md／README.md 為元數據不入訓練）。
/// 清單（檔名序、確定性）：lm/data/pool_a_manifest.txt（101 路徑）。
/// 切分（逐 theme sha256 定案）：lm/data/pool_a_split.txt（train 93／val 8）。
/// 舊 en_k8.txt.gz（CKLA 第三方讀本 CC BY-NC-SA 非商業）已不入庫、不再讀取；
/// supp_pd_science.txt.gz（Gutenberg 公版）保留僅供 gz I/O 測試。
/// 本套件只提供 I/O（async fs + gzip + utf8 + 清單解析）；純文字處理留在 lm。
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
/// 讀取純文字檔（UTF-8；容錯解碼）回傳字串。pool_a 用。
pub async fn load_text(path : String) -> String {
  @utf8.decode_lossy(@fs.read_binary(path))
}

///|
/// 讀清單檔：逐行拆解；空行與 `#` 開頭行略過（用於 manifest／split）。
pub async fn read_list(path : String) -> Array[String] {
  list_lines(@utf8.decode_lossy(@fs.read_binary(path)))
}

///|
/// 清單文字 → 行陣列；行尾 `\r`（CRLF 檢出）一併去除。
fn list_lines(s : String) -> Array[String] {
  let out : Array[String] = []
  for view in s.split("\n") {
    let line = view.trim_end(chars="\r").to_owned()
    if line == "" || line.has_prefix("#") {
      continue
    }
    out.push(line)
  }
  out
}

///|
/// 依 split 清單篩選路徑（純函數，可測）：split 行格式 `train <rel>` / `val <rel>`；
/// 回傳 which 對應的 rel，序=manifest 序（確定性）。
pub fn filter_split(
  paths : Array[String],
  splits : Array[String],
  which : String,
) -> Array[String] {
  let sel : Array[String] = []
  for line in splits {
    let mut head = ""
    let mut rest = ""
    let mut n = 0
    for view in line.split(" ") {
      let t = view.to_owned()
      if n == 0 {
        head = t
      } else if n == 1 {
        rest = t
      }
      n = n + 1
    }
    if n >= 2 && head == which {
      sel.push(rest)
    }
  }
  let out : Array[String] = []
  for p in paths {
    let mut hit = false
    for s in sel {
      if s == p {
        hit = true
        break
      }
    }
    if hit {
      out.push(p)
    }
  }
  out
}

///|
/// 依路徑陣列串接語料：root + "/" + rel，檔間以 "\n\n" 分隔；
/// 檔序=給定序（manifest 序）→ 同輸入必同輸出（確定性）。
pub async fn load_texts(root : String, paths : Array[String]) -> String {
  let sb = StringBuilder()
  let mut first = true
  for p in paths {
    if !first {
      sb.write_string("\n\n")
    }
    first = false
    sb.write_string(load_text(root + "/" + p))
  }
  sb.to_string()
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
