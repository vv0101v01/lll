///|
/// ================================================================
/// 工具呼叫與引用標記的語法硬遮罩（第六部份：ZDD 編碼，解碼時硬遮罩）
/// ---------------------------------------------------------------
/// 狀態 = 目前「開啟中」的括號家族集合，以位元遮罩表示（位元 i ＝ 家族 i）。
/// 合法狀態的族以 ZDD 編碼（`@markov.zdd_of_masks`）；每一步只允許讓
/// 下一狀態仍屬於該族的詞元，其餘詞元的 logit 硬設為負無限（不可取樣）。
/// 非括號詞元（一般文字、其他特殊 token）永遠允許。
///
/// 家族（位元）：0 工具呼叫、1 工具結果、2 搜尋、3 資訊、4 答案、5 思考、6 引用、
///   7 規劃、8 驗證、9 工具參數、10 工具錯誤。
/// 合法同時開啟組合（巢狀規則，共 13 種）：
///   ∅；{思考}；{思考,規劃}；{思考,驗證}；{思考,規劃,驗證}；
///   {工具呼叫}；{工具呼叫,工具參數}；{工具結果}；{工具結果,工具錯誤}；
///   {搜尋}；{搜尋,資訊}；{答案}；{答案,引用}
/// 規劃、驗證只能在思考內；思考不得與答案並開；引用只能在答案內。
/// 關閉詞元只在該家族已開啟時合法；否則步驟無效（視為不允許）。
/// ================================================================

///|
/// 家族數（ZDD 變數數）。
pub fn grammar_families() -> Int32 {
  11
}

///|
/// 詞元 → (家族位元, 是否開啟)。非括號詞元回傳 (-1, false)。
pub fn grammar_role(tok : String) -> (Int32, Bool) {
  match tok {
    "<|tool_call|>" => (0, true)
    "</tool_call>" => (0, false)
    "<|tool_result|>" => (1, true)
    "</tool_result>" => (1, false)
    "<|search|>" => (2, true)
    "</search>" => (2, false)
    "<|information|>" => (3, true)
    "</information>" => (3, false)
    "<|answer|>" => (4, true)
    "</answer>" => (4, false)
    "<|think|>" => (5, true)
    "</think>" => (5, false)
    "<|cite|>" => (6, true)
    "</cite>" => (6, false)
    "<|plan|>" => (7, true)
    "</plan>" => (7, false)
    "<|verify|>" => (8, true)
    "</verify>" => (8, false)
    "<|tool_args|>" => (9, true)
    "</tool_args>" => (9, false)
    "<|tool_error|>" => (10, true)
    "</tool_error>" => (10, false)
    _ => (-1, false)
  }
}

///|
/// 合法狀態族的遮罩清單（僅列出合法者；未列出者為非法）。
pub fn grammar_legal_masks() -> Array[Int32] {
  [
    0, // ∅
    1 << 5, // {思考}
    (1 << 5) | (1 << 7), // {思考,規劃}
    (1 << 5) | (1 << 8), // {思考,驗證}
    (1 << 5) | (1 << 7) | (1 << 8), // {思考,規劃,驗證}
    1 << 0, // {工具呼叫}
    (1 << 0) | (1 << 9), // {工具呼叫,工具參數}
    1 << 1, // {工具結果}
    (1 << 1) | (1 << 10), // {工具結果,工具錯誤}
    1 << 2, // {搜尋}
    (1 << 2) | (1 << 3), // {搜尋,資訊}
    1 << 4, // {答案}
    (1 << 4) | (1 << 6), // {答案,引用}
  ]
}

///|
/// 語法：ZDD 管理器與合法狀態族根（建立一次，重複使用）。
pub(all) struct Grammar {
  z : @markov.Zdd
  root : Int32
}

///|
/// 建立語法（ZDD 編碼合法狀態族）。
pub fn grammar_new() -> Grammar {
  let z = @markov.zdd_new(grammar_families())
  let root = @markov.zdd_of_masks(z, grammar_legal_masks())
  Grammar::{ z, root, }
}

///|
/// 單步轉移：回傳新狀態；非法（關閉未開啟的家族、或落在合法族外）回傳 -1。
pub fn grammar_step(g : Grammar, state : Int32, tok : String) -> Int32 {
  let (bit, opening) = grammar_role(tok)
  if bit < 0 {
    return state
  }
  let m = 1 << bit
  let next = if opening {
    if (state & m) != 0 {
      return -1 // 已開啟，不可重開
    }
    state | m
  } else {
    if (state & m) == 0 {
      return -1 // 未開啟即關閉
    }
    state & (-1 - m)
  }
  if @markov.zdd_member(g.z, g.root, next) {
    next
  } else {
    -1
  }
}

///|
/// 詞元 id 是否在目前狀態下允許（特殊 token 依字面；其他 id 永遠允許）。
pub fn grammar_allowed(
  g : Grammar,
  state : Int32,
  b : BpeModel,
  id : Int32,
) -> Bool {
  let sb0 = b.chars.length() + b.merges.length()
  if id < sb0 || id >= sb0 + b.specials.length() {
    return true
  }
  grammar_step(g, state, b.specials[id - sb0]) >= 0
}

///|
/// 硬遮罩：對 logits 就地設定；不允許者設為 -1e300（不可取樣）。
/// 注意：logits 長度須等於 bpe_vocab(b) + 1（含 <unk>）。
pub fn grammar_mask_logits(
  g : Grammar,
  state : Int32,
  b : BpeModel,
  logits : Array[Double],
) -> Unit {
  for id in 0..<logits.length() {
    if !grammar_allowed(g, state, b, id.to_int()) {
      logits[id] = -1.0e300
    }
  }
}
