///|
/// eDSL 目錄：由各套件的 `gallery()` 產生 Markdown，docs/catalog.md §1 直接取用。
/// 名稱、層級、模組、定理來自 `Sign`，記號來自 `Notation`，末欄是實際執行 `judge` 的結果。
fn cell(text : String) -> String {
  text.replace_all(old="|", new="\\|")
}

///|
/// 回傳（底層種數, 不成立的主張數）。
fn table(title : String, items : Array[&@markov.Syntax]) -> (Int32, Int32) {
  println("\n### \{title} · \{items.length()} 種\n")
  println("| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |")
  println("|---|---|---|---|---|---|")
  let mut low = 0
  let mut broken = 0
  for i, a in @markov.audit(items) {
    let star = match a.sign.tier {
      High => ""
      Low => {
        low += 1
        "*"
      }
    }
    let mark = if a.verdict.ok {
      "成立"
    } else {
      broken += 1
      "**不成立**"
    }
    println(
      "| \{i + 1} | `\{a.sign.name}`\{star} | \{a.sign.home} | \{a.sign.theorems} | \{cell(a.text)} | \{mark} |",
    )
  }
  (low, broken)
}

///|
fn main raise {
  let groups : Array[(String, Array[&@markov.Syntax])] = [
    ("範疇1 馬可夫範疇（`markov/`）", @markov.gallery()),
    ("範疇2 雙向光學（`optics/`）", @optics.gallery()),
    ("範疇3 自由能（`fep/`）", @fep.gallery()),
    ("範疇4 層論（`sheaf/`）", @sheaf.gallery()),
    ("範疇5 操作元（`ops/`）", @ops.gallery()),
    ("跨範疇黏合（`glue/`）", @glue.gallery()),
    ("底層（`edsl_low/`）", @edsl_low.gallery()),
  ]
  println("<!-- 以下由 `moon run cmd/catalog` 產生，請勿手改 -->")
  let mut total = 0
  let mut low = 0
  let mut broken = 0
  for g in groups {
    let (l, b) = table(g.0, g.1)
    low += l
    broken += b
    total += g.1.length()
  }
  println(
    "\n合計 \{total} 種：\{total - low} 種高階、\{low} 種底層（標 `*`）。",
  )
  // 以非零狀態結束，CI 才攔得到
  if broken > 0 {
    abort("eDSL 目錄：\{broken} 個主張不成立")
  }
}
