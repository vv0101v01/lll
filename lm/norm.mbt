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
/// 詞字元判定：ASCII 英數／底線；非 ASCII 中排除 CJK 標點／全形標點區
/// （U+3000–303F、U+FF00–FF65），其餘（CJK 表意字、重音字母）為詞字元。
pub fn is_word_char(ord : Int32) -> Bool {
  if ord >= 'a'.to_int() && ord <= 'z'.to_int() {
    true
  } else if ord >= 'A'.to_int() && ord <= 'Z'.to_int() {
    true
  } else if ord >= '0'.to_int() && ord <= '9'.to_int() {
    true
  } else if ord == '_'.to_int() {
    true
  } else if ord >= 0x80 &&
    !(ord >= 0x3000 && ord <= 0x303F) &&
    !(ord >= 0xFF00 && ord <= 0xFF65) {
    true
  } else {
    false
  }
}

///|
/// 預分詞：按空白與標點切開，回傳 piece 陣列（每個 piece 為 String）。
/// 規則：連續詞字元 → 一 piece；其他字元（標點／符號／空白）各為獨立 piece。
/// 特殊 token（`<think>` 等）最長優先整體成一 piece（不可切分）。
/// 空白已由正規化器摺疊，此處不再壓縮。
pub fn preTokenize(s : String) -> Array[String] {
  let out : Array[String] = []
  let sb = StringBuilder()
  let mut in_word = false
  let cs = s.to_array()
  let n = cs.length()
  let mut i = 0
  while i < n {
    // 特殊 token 編碼起點（`<`）：對 special_tokens() 逐一字面比對（最長優先）
    if cs[i] == '<' {
      let mut hit_idx = -1
      let mut hit_len = 0
      // 候選：規範特殊 token ＋ 舊別名（最長優先；舊別名輸出規範名稱）
      let cands : Array[(String, String)] = []
      for t in special_tokens() {
        cands.push((t, t))
      }
      for pr in legacy_special_alias() {
        cands.push(pr)
      }
      let mut hit_out = ""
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
            hit_idx = 0
          }
        }
      }
      if hit_idx >= 0 {
        if in_word {
          out.push(sb.to_string())
          sb.reset()
          in_word = false
        }
        out.push(hit_out)
        i = i + hit_len
        continue
      }
    }
    let ch = cs[i]
    let w = is_word_char(ch.to_int())
    if w {
      sb.write_char(ch)
      in_word = true
    } else {
      if in_word {
        out.push(sb.to_string())
        sb.reset()
        in_word = false
      }
      let one = StringBuilder()
      one.write_char(ch)
      out.push(one.to_string())
    }
    i = i + 1
  }
  if in_word {
    out.push(sb.to_string())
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
/// 特殊 token 表（第六部份規範；不可切分，各佔獨立 id）。
/// 共 18 個：對話控制 6、思考／工具 8、答案／結束 2、引用標記一對（名稱為我的決定）。
pub fn special_tokens() -> Array[String] {
  [
    "<|system|>", "<|user|>", "<|assistant|>", "<|think|>", "</think>", "<|tool_call|>",
    "</tool_call>", "<|tool_result|>", "</tool_result>", "<|search|>", "</search>",
    "<|information|>", "</information>", "<|answer|>", "</answer>", "<|eos|>", "<|cite|>",
    "</cite>",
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
