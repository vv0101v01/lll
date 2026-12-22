///|
/// ================================================================
/// §3.2 結構化段落編碼器 ＋ §6.3 inject_segment（P2）
/// ---------------------------------------------------------------
/// 段落 = 一對開/閉 special 包夾內文：`[open_id] ++ inner_ids ++
/// [close_id]`；runtime 注入（模型不得自產開關——`<|information|>`/
/// `<|tool_result|>` 開已由 decode 靜態閘永遮）；`w_loss` 經該整段
/// 置 0（感知照常前進，loss 隔離）。
/// ================================================================

///|
/// 段類型 → (開, 閉) special 名（§3.2；不配對者回傳 None）。
pub fn seg_pair(kind : String) -> (String, String)? {
  if kind == "information" {
    Some(("<|information|>", "</information>"))
  } else if kind == "tool_result" {
    Some(("<|tool_result|>", "</tool_result>"))
  } else if kind == "search" {
    Some(("<|search|>", "</search>"))
  } else if kind == "cite" {
    Some(("<|cite|>", "</cite>"))
  } else if kind == "answer" {
    Some(("<|answer|>", "</answer>"))
  } else if kind == "plan" {
    Some(("<|plan|>", "</plan>"))
  } else if kind == "verify" {
    Some(("<|verify|>", "</verify>"))
  } else {
    None
  }
}

///|
/// special 名 → token id（找不到 = −1）。
pub fn special_id(b : BpeModel, name : String) -> Int32 {
  let i0 = b.chars.length() + b.merges.length()
  for i in 0..<b.specials.length() {
    if b.specials[i] == name {
      return i0 + i
    }
  }
  -1
}

///|
/// runtime 注入段（§6.3）：`[open_id] ++ inner ++ [close_id]`。
/// 未知段類型 → abort（預置條件違反，不靜默）。
pub fn inject_segment(
  b : BpeModel,
  kind : String,
  inner : Array[Int32],
) -> Array[Int32] {
  match seg_pair(kind) {
    None => abort("inject_segment: 未知段類型")
    Some((o, c)) => {
      let oi = special_id(b, o)
      let ci = special_id(b, c)
      if oi < 0 || ci < 0 {
        abort("inject_segment: 段開閉 special 缺失")
      }
      let out : Array[Int32] = []
      out.push(oi)
      for t in inner {
        out.push(t)
      }
      out.push(ci)
      out
    }
  }
}

///|
/// §3.2 結構化段落編碼：正規化 → BPE 切詞 → `[open] ++ inner ++ [close]`。
pub fn encode_paragraph(
  b : BpeModel,
  kind : String,
  text : String,
) -> Array[Int32] {
  let (norm, _st) = normalizeText(text)
  let inner = bpe_tokenize(b, norm)
  inject_segment(b, kind, inner)
}

///|
/// `w_loss[from, to)` 整段置 0（§3.2；越界收斂到合法區間）。
pub fn w_loss_zero_range(w : Array[Double], from : Int32, to : Int32) -> Unit {
  let n = w.length()
  let a = if from < 0 { 0 } else { from }
  let b = if to > n { n } else { to }
  let mut i = a
  while i < b {
    w[i] = 0.0
    i = i + 1
  }
}
