///|
/// ================================================================
/// ① 文字正規化器（輕量）＋ ② 預分詞規則
/// ---------------------------------------------------------------
/// 目的：防止髒字元（控制字元、C1、私用區、零寬、U+FFFD、全形標點變體、
/// 智慧引號／破折號）污染統計；把空白統一化、基礎標點正規化。
/// 不做：NFKC 全表展開、大小寫摺疊（已廢除）、語言相依詞幹化。
///
/// 正規化逐字元規則（ord = 碼點）：
///   [標點表] U+2018/19/1A/1E/2C/2032 → ' ；U+201C/1D/1E/201E → " ；
///            U+2010–15/2212 → - ；U+2026 → . ；U+00A0/3000/00B7? → 空白 ；
///            中日標點 U+3002→. U+3001→, U+300A/B/3008/9/300C/D/300E/F → "
///   [全形]   U+FF01–FF5E → ASCII（−0xFEE0）
///   [控制]   U+0000–0008/000B/000C/000E–001F/007F → 丟棄；
///            U+0009/000A/000D → 空白
///   [C1]     U+0080–009F → 丟棄
///   [私用]   U+E000–F8FF → 丟棄；U+FFFD、U+FEFF、U+200B–200F、U+00AD → 丟棄；
///            非字元 U+FDD0–FDEF、碼點低16位恆 0xFFFE 者 → 丟棄
///   [空白]   其他 Unicode 空白（Char::is_whitespace）→ ' '
///   [大小寫] 保留（第六部份：不做大小寫摺疊；A–Z 與 a–z 各自為不同 token）
///   [摺疊]   連續空白 → 單一空格；去頭尾
///
/// 預分詞（按空白與標點切開；避免子詞合併跨單字邊界黏死）：
///   - 字元類別「詞字元」＝ ASCII 字母／數字、底線、或非 ASCII 字母數字
///     （此處近似為 ord ≥ 0x80 且非空白非標點者；NFKC 之外的 CJK 自然落在詞字元）
///   - 連續詞字元 → 一個 piece；每個標點 → 獨立 piece（單字元）；
///     空白 → 獨立 piece " "（已摺疊）
///   - 任何 piece 內不混類別 ⇒ BPE 合併永不跨越「詞／標點／空白」邊界。

///|
/// 標點正規化表（以碼點查表回傳字元；0 表示不在表內）。
fn punct_map(ord : Int32) -> Int32 {
  if ord == 0x2018 ||
    ord == 0x2019 ||
    ord == 0x201A ||
    ord == 0x201B ||
    ord == 0x201E ||
    ord == 0x2032 {
    '\''.to_int()
  } else if ord == 0x201C || ord == 0x201D || ord == 0x201F {
    '"'.to_int()
  } else if ord == 0x2010 ||
    ord == 0x2011 ||
    ord == 0x2012 ||
    ord == 0x2013 ||
    ord == 0x2014 ||
    ord == 0x2015 ||
    ord == 0x2212 {
    '-'.to_int()
  } else if ord == 0x2026 {
    '.'.to_int()
  } else if ord == 0x2022 || ord == 0x2023 || ord == 0x25E6 {
    ' '.to_int()
  } else if ord == 0x3002 {
    '.'.to_int()
  } else if ord == 0x3001 {
    ','.to_int()
  } else if ord == 0x300A ||
    ord == 0x300B ||
    ord == 0x3008 ||
    ord == 0x3009 ||
    ord == 0x300C ||
    ord == 0x300D ||
    ord == 0x300E ||
    ord == 0x300F {
    '"'.to_int()
  } else {
    0
  }
}

///|
/// 丟棄判定：控制字元、C1、私用區、非字元、格式字元、U+FFFD。
fn is_dropped(ord : Int32) -> Bool {
  if ord == 0x09 || ord == 0x0A || ord == 0x0D {
    false
  } else if ord < 0x20 || ord == 0x7F {
    true
  } else if ord >= 0x80 && ord <= 0x9F {
    true
  } else if ord >= 0xE000 && ord <= 0xF8FF {
    true
  } else if ord == 0xFFFD || ord == 0xFEFF || ord == 0x00AD {
    true
  } else if ord >= 0x200B && ord <= 0x200F {
    true
  } else if ord >= 0xFDD0 && ord <= 0xFDEF {
    true
  } else {
    (ord & 0xFFFE) == 0xFFFE && ord > 0xFFFF
  }
}

///|
/// 正規化統計（丟棄／空白摺疊／標點映射的個數；供審計與測試）。
pub(all) struct NormStats {
  dropped : Int32
  spaces_collapsed : Int32
  mapped_punct : Int32
}

///|
/// 文字正規化：回傳 (正規化字串, 統計)。
pub fn normalizeText(s : String) -> (String, NormStats) {
  let sb = StringBuilder()
  let mut dropped = 0
  let mut collapsed = 0
  let mut mapped = 0
  let mut prev_space = true // 領頭空白不收
  for ch in s {
    let ord = ch.to_int()
    let m = punct_map(ord)
    let mut out_ord = -1 // −1: 不輸出
    if m != 0 {
      out_ord = m
      mapped = mapped + 1
    } else if ord >= 0xFF01 && ord <= 0xFF5E {
      out_ord = ord - 0xFEE0
      mapped = mapped + 1
    } else if is_dropped(ord) {
      if ord == 0x09 || ord == 0x0A || ord == 0x0D {
        out_ord = ' '.to_int()
      } else {
        dropped = dropped + 1
      }
    } else if ord == 0x00A0 || ord == 0x3000 || ch.is_whitespace() {
      out_ord = ' '.to_int()
    } else {
      out_ord = ord
    }
    if out_ord >= 0 {
      if out_ord == ' '.to_int() {
        if prev_space {
          collapsed = collapsed + 1
        } else {
          sb.write_char(' ')
          prev_space = true
        }
      } else {
        sb.write_char(Int32::unsafe_to_char(out_ord))
        prev_space = false
      }
    }
  }
  // 去尾空白
  let mut res = sb.to_string()
  let n = res.char_length()
  if n > 0 {
    let last = res.to_array()[n - 1]
    if last == ' ' {
      // 剪掉尾端單一空格（摺疊後至多一個）
      res = String::from_array(res.to_array()[:n - 1])
    }
  }
  (
    res,
    NormStats::{ dropped, spaces_collapsed: collapsed, mapped_punct: mapped, },
  )
}

///|
/// 詞字元判定：ASCII 英數／底線；非 ASCII 中排除符號類區段（見 is_nonword_nonascii），
/// 其餘（重音字母、連字、西里爾、希臘、CJK 表意字）為詞字元。
pub fn is_word_char(ord : Int32) -> Bool {
  if ord >= 'a'.to_int() && ord <= 'z'.to_int() {
    true
  } else if ord >= 'A'.to_int() && ord <= 'Z'.to_int() {
    true
  } else if ord >= '0'.to_int() && ord <= '9'.to_int() {
    true
  } else if ord == '_'.to_int() {
    true
  } else if ord < 0x80 {
    false
  } else {
    !is_nonword_nonascii(ord)
  }
}

///|
/// 非 ASCII 中屬於「符號」而非「字母」的區段（不計入詞字元，各自成 piece）：
///   Latin-1 標點與符號 U+00A0–U+00BF（ª µ º 為字母，保留）、× ÷、
///   一般標點／貨幣／字母符號／箭頭／數學／方塊 U+2000–U+2BFF、
///   CJK 符號 U+3000–U+303F、半形符號 U+FF00–U+FF65、圖形符號 U+1F000–U+1FAFF。
/// 重音字母（é、ñ）、連字（ﬁ）、西里爾、希臘、CJK 仍為詞字元。
fn is_nonword_nonascii(ord : Int32) -> Bool {
  if ord >= 0xA0 && ord <= 0xBF {
    !(ord == 0xAA || ord == 0xB5 || ord == 0xBA)
  } else if ord == 0xD7 || ord == 0xF7 {
    true
  } else if ord >= 0x2000 && ord <= 0x2BFF {
    true
  } else if ord >= 0x3000 && ord <= 0x303F {
    true
  } else if ord >= 0xFF00 && ord <= 0xFF65 {
    true
  } else {
    ord >= 0x1F000 && ord <= 0x1FAFF
  }
}

///|
/// 詞表目標（§6）：Brain-1 16,384、Brain-2 32,768（含 256 位元組＋特殊 token，不含 unk）。
pub fn brain1_vocab() -> Int32 {
  16384
}

///|
pub fn brain2_vocab() -> Int32 {
  32768
}

///|
/// 由詞表目標換算合併數：total − 256（位元組）− 31（特殊 token；見 special_tokens）。
/// 特殊 token 數若改動，須同步此常數（norm_test 以 special_tokens().length() 核對）。
pub fn merges_for_vocab(total : Int32) -> Int32 {
  total - 256 - 31
}

///|
/// 是否為 ASCII 數字（0–9）。數字逐位切分（每位一 piece）。
fn is_digit_ord(o : Int32) -> Bool {
  o >= '0'.to_int() && o <= '9'.to_int()
}

///|
/// 是否為 ASCII 英文字母。
fn is_ascii_letter(o : Int32) -> Bool {
  (o >= 'a'.to_int() && o <= 'z'.to_int()) ||
  (o >= 'A'.to_int() && o <= 'Z'.to_int())
}

///|
/// 縮寫後綴：'s、't、're、've、'll、'd、'm（輸入為撇號之後的字母）。
/// 回傳匹配長度（0 表示不匹配）；後接字元須非詞字元（避免切斷 'sun 之類）。
fn clitic_len(cs : Array[Char], at : Int32) -> Int32 {
  let n = cs.length()
  for suf in ["re", "ve", "ll", "s", "t", "d", "m"] {
    let sc = suf.to_array()
    let l = sc.length()
    if at + l <= n {
      let mut ok = true
      for j in 0..<l {
        if cs[at + j] != sc[j] {
          ok = false
        }
      }
      if ok && (at + l == n || !is_word_char(cs[at + l].to_int())) {
        return l
      }
    }
  }
  0
}

///|
/// 詞尾例外（小寫整詞）：這些詞即使以 ing／ed／ly 結尾也不切分。
fn morph_exception(lw : String) -> Bool {
  match lw {
    "thing"
    | "things"
    | "string"
    | "strings"
    | "king"
    | "kings"
    | "bring"
    | "brings"
    | "spring"
    | "ring"
    | "rings"
    | "sing"
    | "wing"
    | "wings"
    | "morning"
    | "evening"
    | "nothing"
    | "something"
    | "everything"
    | "anything"
    | "during"
    | "ceiling"
    | "sibling"
    | "darling"
    | "pudding"
    | "wedding"
    | "hundred"
    | "ahead"
    | "thread"
    | "spread"
    | "instead"
    | "indeed"
    | "speed"
    | "breed"
    | "bleed"
    | "proceed"
    | "succeed"
    | "exceed"
    | "shred"
    | "dread"
    | "bread"
    | "family"
    | "only"
    | "early"
    | "daily"
    | "likely"
    | "lovely"
    | "lonely"
    | "holy"
    | "lily"
    | "italy"
    | "july"
    | "apply"
    | "supply"
    | "reply"
    | "rely"
    | "ally"
    | "belly"
    | "jelly"
    | "silly"
    | "ugly"
    | "jolly"
    | "bully"
    | "rally"
    | "tally"
    | "fly"
    | "butterfly"
    | "dragonfly"
    | "gully"
    | "sully" => true
    _ => false
  }
}

///|
/// 詞尾切分（詞級、確定性）：純 ASCII 字母詞，長度 ≥ 5，以 ing／ed（詞幹 ≥ 3）或
/// ly（詞幹 ≥ 4）結尾，且不在例外表 → 回傳 [詞幹, 詞尾]（保留原大小寫）；否則 [詞]。
pub fn morph_parts(w : String) -> Array[String] {
  let cs = w.to_array()
  let n = cs.length()
  if n < 5 {
    return [w]
  }
  for c in cs {
    if !is_ascii_letter(c.to_int()) {
      return [w]
    }
  }
  let lower : Array[Char] = []
  for c in cs {
    let o = c.to_int()
    if o >= 'A'.to_int() && o <= 'Z'.to_int() {
      lower.push(Int32::unsafe_to_char(o + 32))
    } else {
      lower.push(c)
    }
  }
  let lw = String::from_array(lower)
  if morph_exception(lw) {
    return [w]
  }
  for suf in ["ing", "ed", "ly"] {
    let sc = suf.to_array()
    let sl = sc.length()
    let stem = n - sl
    let min_stem = if suf == "ly" { 4 } else { 3 }
    if stem >= min_stem {
      let mut ok = true
      for j in 0..<sl {
        if lower[stem + j] != sc[j] {
          ok = false
        }
      }
      if ok {
        return [String::from_array(cs[:stem]), String::from_array(cs[stem:])]
      }
    }
  }
  [w]
}

///|
/// 預分詞（第七部份：應用級）：
///   - 詞字元連續 → 一詞，經 `morph_parts` 切出 ing／ed／ly 詞尾；
///   - 數字：每位一 piece（1, 9, 9, 8 分開，數字詞表不膨脹）；
///   - 縮寫：'s 't 're 've 'll 'd 'm 整段一 piece（don't → don ｜ 't）；
///   - 其他標點／空白：各一 piece；
///   - 特殊 token（`<|think|>` 等）最長優先整體一 piece；舊別名輸出規範名稱。
pub fn preTokenize(s : String) -> Array[String] {
  let out : Array[String] = []
  let sb = StringBuilder()
  let mut in_word = false
  let cs = s.to_array()
  let n = cs.length()
  let mut i = 0
  while i < n {
    // 特殊 token 編碼起點（`<`）：規範名稱與舊別名，最長優先
    if cs[i] == '<' {
      let mut hit_len = 0
      let mut hit_out = ""
      let cands : Array[(String, String)] = []
      for t in special_tokens() {
        cands.push((t, t))
      }
      for pr in legacy_special_alias() {
        cands.push(pr)
      }
      for cand in cands {
        let tc = cand.0.to_array()
        if i + tc.length() <= n && tc.length() > hit_len {
          let mut ok = true
          for j in 0..<tc.length() {
            if cs[i + j] != tc[j] {
              ok = false
            }
          }
          if ok {
            hit_out = cand.1
            hit_len = tc.length()
          }
        }
      }
      if hit_len > 0 {
        if in_word {
          for p in morph_parts(sb.to_string()) {
            out.push(p)
          }
          sb.reset()
          in_word = false
        }
        out.push(hit_out)
        i = i + hit_len
        continue
      }
    }
    let ch = cs[i]
    let o = ch.to_int()
    if is_digit_ord(o) {
      if in_word {
        for p in morph_parts(sb.to_string()) {
          out.push(p)
        }
        sb.reset()
        in_word = false
      }
      out.push(ch.to_string())
    } else if ch == '\'' && in_word && clitic_len(cs, i + 1) > 0 {
      // 縮寫：撇號 + 後綴整段一 piece
      for p in morph_parts(sb.to_string()) {
        out.push(p)
      }
      sb.reset()
      in_word = false
      let l = clitic_len(cs, i + 1)
      let one = StringBuilder()
      one.write_char(ch)
      for j in 0..<l {
        one.write_char(cs[i + 1 + j])
      }
      out.push(one.to_string())
      i = i + 1 + l
      continue
    } else if is_word_char(o) {
      sb.write_char(ch)
      in_word = true
    } else {
      if in_word {
        for p in morph_parts(sb.to_string()) {
          out.push(p)
        }
        sb.reset()
        in_word = false
      }
      out.push(ch.to_string())
    }
    i = i + 1
  }
  if in_word {
    for p in morph_parts(sb.to_string()) {
      out.push(p)
    }
  }
  out
}

///|
/// 預分詞 piece 類別：0 詞、1 空白、2 標點／其他、3 特殊 token。
pub fn pieceClass(p : String) -> Int32 {
  let cs = p.to_array()
  if is_special_piece(p) {
    3
  } else if cs.length() == 0 {
    2
  } else if cs.length() == 1 && cs[0] == ' ' {
    1
  } else if is_word_char(cs[0].to_int()) {
    0
  } else {
    2
  }
}

///|
/// ================================================================
/// 第四輪：特殊 token（對話控制符）——預分詞前即認列、不可切分。
/// ---------------------------------------------------------------
/// 詞表佈局：`<think>`、`</think>`、`<answer>`、`</answer>`、`<eos>`
/// 共 S=5 個；每個特殊 token 在 BPE 模型佔獨立 id（位於字元＋合併之後）。
/// 匹配規則：最長優先；正規化（小寫摺疊）後字面恰好為 `<think>` 等者。
/// 語料中若無特殊 token，其 unigram 頻次為 0（平滑後仍為合法 id）。
/// ================================================================

///|
/// 特殊 token 表（不可切分，各佔獨立 id）。共 31 個：
///   第六部份規範 18：對話控制 3、思考／工具 10、答案／結束 2、引用一對 2（名稱為我的決定）；
///   第七部份新增 13：bos／pad／sep 3；工具參數與失敗 4；規劃／驗證各一對 4；回溯、棄答 2。
///
pub fn special_tokens() -> Array[String] {
  [
    "<|system|>", "<|user|>", "<|assistant|>", "<|think|>", "</think>", "<|tool_call|>",
    "</tool_call>", "<|tool_result|>", "</tool_result>", "<|search|>", "</search>",
    "<|information|>", "</information>", "<|answer|>", "</answer>", "<|eos|>", "<|cite|>",
    "</cite>", "<|pad|>", "<|bos|>", "<|sep|>", "<|tool_args|>", "</tool_args>",
    "<|tool_error|>", "</tool_error>", "<|plan|>", "</plan>", "<|verify|>", "</verify>",
    "<|backtrack|>", "<|abstain|>",
  ]
}

///|
/// 舊 token 平滑遷移：舊字面 → 規範名稱（僅用於讀入舊資料，不再產生）。
/// 舊 5 個：<think>、</think>、<answer>、</answer>、<eos>；其中 </think>、</answer> 名稱不變。
pub fn legacy_special_alias() -> Array[(String, String)] {
  [("<think>", "<|think|>"), ("<answer>", "<|answer|>"), ("<eos>", "<|eos|>")]
}

///|
/// 是否為特殊 token piece（字面相等）。
pub fn is_special_piece(p : String) -> Bool {
  for s in special_tokens() {
    if p == s {
      return true
    }
  }
  false
}
