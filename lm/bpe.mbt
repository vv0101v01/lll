///|
/// ================================================================
/// ③ 詞表＋子詞＋合併規則／分數表＋分詞器（BPE 2048 + 字元）
/// ---------------------------------------------------------------
/// 設計（與 GPT-2 式 BPE 同構，但以「字元後備 + 確定性平手」簡化）：
///   - 詞表 = 字元表 C（語料中出現的排序唯一字元）＋ M=2048 個合併子詞；
///     token id：0..C−1 為字元、C..C+M−1 為合併子詞、C+M 為 <unk>。
///   - 合併規則（merges）依訓練次序編號 rank；分數表 scores[r] = 該合併
///     發生時的配對頻次（訓練快照）。編碼時取「最小 rank」的配對反覆合併
///     ——與訓練次序一致，輸出唯一。
///   - 分詞器：normalizeText → preTokenize（piece 不跨類別）→ 每 piece 逐字元
///     起始、以 rank 表貪心合併；未登錄字元 → <unk>。
/// 不變量（測試）：
///   T-lm-bpe-1 每個合併子詞可展開為字元序列；token_string(C+r) = 
///              token_string(a_r) ∘ token_string(b_r)。
///   T-lm-bpe-2 編碼再解碼（token_string 串接）＝ 正規化 piece 串（未知字元除外）。
///   T-lm-bpe-3 訓練的分數表為遞減快照的前綴和邊界檢查；合併數 ≤ 2048。
///   T-lm-bpe-4 pretokenize 邊界不黏：piece 不跨界合併（pieceClass 不變）。

///|
/// BPE 模型（詞表＋合併規則＋分數表＋特殊 token）。
/// 詞表佈局（第四輪）：0..C−1 字元、C..C+M−1 合併子詞、
/// C+M..C+M+S−1 特殊 token（不可切分）、C+M+S 為 <unk>。
pub(all) struct BpeModel {
  chars : Array[Char] // 字元表（排序唯一）
  char_id : @hashmap.HashMap[Char, Int32] // 字元 → id
  merges : Array[(Int32, Int32)] // rank r 的配對 (a_r, b_r)
  scores : Array[Int32] // rank r 的訓練頻次分數
  rank_of : @hashmap.HashMap[Int64, Int32] // (a,b) → rank
  specials : Array[String] // 特殊 token 表（不可切分；id = C+M+idx）
}

///|
/// 特殊 token 起始 id（= chars + merges）。
pub fn bpe_special_base(b : BpeModel) -> Int32 {
  b.chars.length() + b.merges.length()
}

///|
/// 特殊 token 的 id（查無 → −1）。
pub fn bpe_special_id(b : BpeModel, name : String) -> Int32 {
  for i in 0..<b.specials.length() {
    if b.specials[i] == name {
      return bpe_special_base(b) + i
    }
  }
  -1
}

///|
/// 配對鍵（兩個非負 Int32 → Int64）。
fn pair_key(a : Int32, b : Int32) -> Int64 {
  a.to_int64() * 4294967296 + b.to_int64()
}

///|
/// 詞表大小（字元＋合併＋特殊 token；不含 <unk>）。
pub fn bpe_vocab(b : BpeModel) -> Int32 {
  b.chars.length() + b.merges.length() + b.specials.length()
}

///|
/// <unk> 的 id（= 詞表大小）。
pub fn bpe_unk(b : BpeModel) -> Int32 {
  bpe_vocab(b)
}

///|
/// 合併子詞展開為字串（遞迴展開；id < C 為字元；特殊 token 為字面）。
pub fn bpe_token_string(b : BpeModel, id : Int32) -> String {
  let sb = StringBuilder()
  bpe_expand(b, id, sb)
  sb.to_string()
}

///|
fn bpe_expand(b : BpeModel, id : Int32, sb : StringBuilder) -> Unit {
  let c = b.chars.length()
  let sb0 = c + b.merges.length()
  if id >= 0 && id < c {
    sb.write_char(b.chars[id])
  } else if id >= c && id < sb0 {
    let p = b.merges[id - c]
    bpe_expand(b, p.0, sb)
    bpe_expand(b, p.1, sb)
  } else if id >= sb0 && id < sb0 + b.specials.length() {
    sb.write_string(b.specials[id - sb0])
  } else {
    sb.write_string("<unk>")
  }
}

///|
/// 分詞器：正規化 → 預分詞 → BPE 合併（回傳 token id 陣列）。
pub fn bpe_tokenize(b : BpeModel, text : String) -> Array[Int32] {
  let (norm, _) = normalizeText(text)
  let pieces = preTokenize(norm)
  let out : Array[Int32] = []
  for p in pieces {
    for id in bpe_encode_piece(b, p) {
      out.push(id)
    }
  }
  out
}

///|
/// 單一 piece 編碼：特殊 token 直接按其 id 回傳（不可切分）；
/// 否則字元序列起始，反覆以「最小 rank 配對」合併。
/// 未登錄字元以 <unk> 佔位（每字元一個）。
pub fn bpe_encode_piece(b : BpeModel, piece : String) -> Array[Int32] {
  // 特殊 token：整體一個 id，不經字元合併
  for si in 0..<b.specials.length() {
    if piece == b.specials[si] {
      return [bpe_special_base(b) + si]
    }
  }
  let cs = piece.to_array()
  let ids = Array::make(cs.length(), 0)
  for i in 0..<cs.length() {
    ids[i] = match b.char_id.get(cs[i]) {
      Some(v) => v
      None => bpe_unk(b)
    }
  }
  if ids.length() < 2 {
    return ids
  }
  let csz = b.chars.length()
  let mut cur = ids
  while true {
    // 找最小 rank 的相鄰配對
    let mut best_r = -1
    for i in 0..<(cur.length() - 1) {
      if cur[i] >= 0 && cur[i] < csz + b.merges.length() {
        match b.rank_of.get(pair_key(cur[i], cur[i + 1])) {
          Some(r) => if best_r < 0 || r < best_r { best_r = r }
          None => ()
        }
      }
    }
    if best_r < 0 {
      break
    }
    // 合併所有該配對的出現（rank atom 順序與訓練一致）
    let a = b.merges[best_r].0
    let bb = b.merges[best_r].1
    let nid = csz + best_r
    let nxt : Array[Int32] = []
    let mut i = 0
    while i < cur.length() {
      if i + 1 < cur.length() && cur[i] == a && cur[i + 1] == bb {
        nxt.push(nid)
        i = i + 2
      } else {
        nxt.push(cur[i])
        i = i + 1
      }
    }
    cur = nxt
  }
  cur
}

///|
/// 子詞表（訓練後前 n 大配對分數的合併檢查；回傳 (rank, a, b, score) 前 n 名——
/// 依 rank 次序，分數為訓練時配對頻次）。
pub fn bpe_score_table(
  b : BpeModel,
  n : Int32,
) -> Array[(Int32, Int32, Int32, Int32)] {
  let out : Array[(Int32, Int32, Int32, Int32)] = []
  let k = if n < b.merges.length() { n } else { b.merges.length() }
  for r in 0..<k {
    out.push((r, b.merges[r].0, b.merges[r].1, b.scores[r]))
  }
  out
}

///|
/// 統計：詞表覆蓋字元數（校驗用）。
pub fn bpe_char_count(b : BpeModel) -> Int32 {
  b.chars.length()
}

///|
/// BPE 訓練：輸入 piece 陣列（已正規化／預分詞），訓練至多 n_merges 個合併。
/// 迭代：重算全部詞的相鄰配對頻次 → 選最大頻次配對（平手取 (a,b) 字典序小者）
/// → 賦 rank 與分數 → 對所有詞套用合併（左到右貪心、不重疊）。
pub fn bpe_train(pieces : Array[String], n_merges : Int32) -> BpeModel {
  // 詞頻表（特殊 token 不進入字元統計與合併；保持不可切分）
  let wfreq : @hashmap.HashMap[String, Int32] = @hashmap.HashMap([])
  for p in pieces {
    if is_special_piece(p) {
      continue
    }
    let c = match wfreq.get(p) {
      Some(v) => v
      None => 0
    }
    wfreq.set(p, c + 1)
  }
  // 展開為唯一詞 + 頻次
  let words_s : Array[String] = []
  let freqs : Array[Int32] = []
  for k, v in wfreq {
    words_s.push(k)
    freqs.push(v)
  }
  // 字元表（排序唯一）
  let cmap : @hashmap.HashMap[Char, Bool] = @hashmap.HashMap([])
  for w in words_s {
    for ch in w {
      cmap.set(ch, true)
    }
  }
  let chars : Array[Char] = []
  for ch, _ in cmap {
    chars.push(ch)
  }
  chars.sort()
  let char_id : @hashmap.HashMap[Char, Int32] = @hashmap.HashMap([])
  for i in 0..<chars.length() {
    char_id.set(chars[i], i)
  }
  // 詞 → id 陣列
  let words = Array::makei(words_s.length(), fn(wi) {
    let cs = words_s[wi].to_array()
    let arr = Array::make(cs.length(), 0)
    for i in 0..<cs.length() {
      arr[i] = match char_id.get(cs[i]) {
        Some(v) => v
        None => 0
      }
    }
    arr
  })
  let merges : Array[(Int32, Int32)] = []
  let scores : Array[Int32] = []
  let rank_of : @hashmap.HashMap[Int64, Int32] = @hashmap.HashMap([])
  let csz = chars.length()
  for _it in 0..<n_merges {
    // 重算配對頻次
    let pc : @hashmap.HashMap[Int64, Int32] = @hashmap.HashMap([])
    for wi in 0..<words.length() {
      let w = words[wi]
      let f = freqs[wi]
      for i in 0..<(w.length() - 1) {
        let k = pair_key(w[i], w[i + 1])
        let c = match pc.get(k) {
          Some(v) => v
          None => 0
        }
        pc.set(k, c + f)
      }
    }
    if pc.length() == 0 {
      break
    }
    // 最大頻次；平手 → (a,b) 字典序小者
    let mut best_c = -1
    let mut best_a = 0
    let mut best_b = 0
    for k, c in pc {
      let a = (k / 4294967296).to_int()
      let bb = (k % 4294967296).to_int()
      if c > best_c ||
        (c == best_c && (a < best_a || (a == best_a && bb < best_b))) {
        best_c = c
        best_a = a
        best_b = bb
      }
    }
    let r = merges.length()
    let nid = csz + r
    merges.push((best_a, best_b))
    scores.push(best_c)
    rank_of.set(pair_key(best_a, best_b), r)
    // 對所有詞套用合併
    for wi in 0..<words.length() {
      let w = words[wi]
      if w.length() >= 2 {
        let nxt : Array[Int32] = []
        let mut i = 0
        let mut changed = false
        while i < w.length() {
          if i + 1 < w.length() && w[i] == best_a && w[i + 1] == best_b {
            nxt.push(nid)
            i = i + 2
            changed = true
          } else {
            nxt.push(w[i])
            i = i + 1
          }
        }
        if changed {
          words[wi] = nxt
        }
      }
    }
  }
  BpeModel::{
    chars,
    char_id,
    merges,
    scores,
    rank_of,
    specials: special_tokens(),
  }
}
