///|
/// ================================================================
/// ⑪ 增量 BPE 訓練（第五輪：BPE 詞表 2048 → 8192、大語料 77MB）
/// ---------------------------------------------------------------
/// v4 的 `bpe_train` 每輪重算全體配對（O(M·Σ|w|)）在 8192 merges 與
/// 78MB 語料下不可行；本模組提供等價但增量的訓練：
///   - 輸入：piece 頻次表（HashMap[String, Int32]；串流預分詞建表）；
///   - 每 merge 只重寫「含該配對的詞」並更新相鄰配對計數；
///   - 最大堆（自寫 binary heap）存 (count, pair)，lazy 驗證 stale；
///   - 平手：count 相等時取 (a, b) 字典序小者（與 v4 一致）；
///   - 輸出 BpeModel（與 v4 佈局相同：字元 + merges + 特殊 token）。
/// 不變量（bpe_big_test.mbt）：
///   T-lm-bpebig-1 與 v4 bpe_train 等價：同小語料、同 merges 數 →
///                合併序列 (merges) 完全相同。
///   T-lm-bpebig-2 串流預分詞頻次 = preTokenize 計數（同語料）。
///   T-lm-bpebig-3 8192 配置：n_merges=8192（小語料不足時截斷）；
///                vocab = 256 位元組 + merges + 18 special；roundtrip 可逆（零 unk）。
/// ================================================================

///|
/// 最大堆元素：(count, pair_key)。
priv struct BigHeap {
  a : Array[(Int32, Int64)]
}

///|
/// 計頻：與 normalizeText + preTokenize 完全同一套切分（第七部份：去除重複的串流分詞器）。
/// 回傳 (頻次表, piece 總數)。語料約 15MB 時整段展開為 piece 陣列即可。
pub fn bpe_word_freq(
  corpus : String,
) -> (@hashmap.HashMap[String, Int32], Int32) {
  let (norm, _st) = normalizeText(corpus)
  let wf : @hashmap.HashMap[String, Int32] = @hashmap.HashMap([])
  let mut total : Int32 = 0
  for p in preTokenize(norm) {
    let c = match wf.get(p) {
      Some(v) => v
      None => 0
    }
    wf.set(p, c + 1)
    total = total + 1
  }
  (wf, total)
}

///|
/// 堆比較：x 優於 y ⇔ count 大；count 相等 → key 小。
fn bigheap_better(x : (Int32, Int64), y : (Int32, Int64)) -> Bool {
  if x.0 != y.0 {
    x.0 > y.0
  } else {
    x.1 < y.1
  }
}

///|
fn bigheap_push(h : BigHeap, x : (Int32, Int64)) -> Unit {
  h.a.push(x)
  let mut i = h.a.length() - 1
  while i > 0 {
    let p = (i - 1) / 2
    if bigheap_better(h.a[i], h.a[p]) {
      let t = h.a[i]
      h.a[i] = h.a[p]
      h.a[p] = t
      i = p
    } else {
      break
    }
  }
}

///|
fn bigheap_pop(h : BigHeap) -> (Int32, Int64)? {
  let n = h.a.length()
  if n == 0 {
    return None
  }
  let top = h.a[0]
  let last = h.a[n - 1]
  let _ = h.a.pop()
  if n > 1 {
    h.a[0] = last
    let mut i = 0
    let m = n - 1
    while true {
      let l = 2 * i + 1
      let r = 2 * i + 2
      let mut bi = i
      if l < m && bigheap_better(h.a[l], h.a[bi]) {
        bi = l
      }
      if r < m && bigheap_better(h.a[r], h.a[bi]) {
        bi = r
      }
      if bi == i {
        break
      }
      let t = h.a[i]
      h.a[i] = h.a[bi]
      h.a[bi] = t
      i = bi
    }
  }
  Some(top)
}

///|
fn bigheap_empty(h : BigHeap) -> Bool {
  h.a.length() == 0
}

///|
/// 增量 BPE 訓練：piece 頻次表 → BpeModel（至多 n_merges 個合併）。
pub fn bpe_train_freq(
  wfreq : @hashmap.HashMap[String, Int32],
  n_merges : Int32,
) -> BpeModel {
  // 唯一詞（排除特殊 token）與頻次
  let words_s : Array[String] = []
  let freqs : Array[Int32] = []
  for k, v in wfreq {
    if is_special_piece(k) {
      continue
    }
    words_s.push(to_byte_chars(k)) // 詞以位元組字元表示（byte-level）
    freqs.push(v)
  }
  let nw = words_s.length()
  // 字元表：固定 256 位元組（零 unk）
  let chars = byte_alphabet()
  let char_id : @hashmap.HashMap[Char, Int32] = @hashmap.HashMap([])
  for i in 0..<chars.length() {
    char_id.set(chars[i], i)
  }
  let csz = chars.length()
  // 詞 → 符號序列
  let words = Array::makei(nw, fn(wi) {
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
  // 配對計數與 pair→words 索引
  let pc : @hashmap.HashMap[Int64, Int32] = @hashmap.HashMap([])
  let pw : @hashmap.HashMap[Int64, Array[Int32]] = @hashmap.HashMap([])
  for wi in 0..<nw {
    let w = words[wi]
    let f = freqs[wi]
    let seen : Array[Int64] = []
    for i in 0..<(w.length() - 1) {
      let k = pair_key_pub(w[i], w[i + 1])
      let c = match pc.get(k) {
        Some(v) => v
        None => 0
      }
      pc.set(k, c + f)
      let mut dup = false
      for s in seen {
        if s == k {
          dup = true
        }
      }
      if !dup {
        seen.push(k)
        match pw.get(k) {
          Some(arr) => arr.push(wi)
          None => {
            let arr : Array[Int32] = [wi]
            pw.set(k, arr)
          }
        }
      }
    }
  }
  // 堆：所有配對
  let heap = BigHeap::{ a: [], }
  for k, c in pc {
    bigheap_push(heap, (c, k))
  }
  let merges : Array[(Int32, Int32)] = []
  let scores : Array[Int32] = []
  let rank_of : @hashmap.HashMap[Int64, Int32] = @hashmap.HashMap([])
  while merges.length() < n_merges && !bigheap_empty(heap) {
    // pop 最大值並驗證（lazy 更新）
    let mut found = false
    let mut best_c = 0
    let mut best_k = 0L
    while !found && !bigheap_empty(heap) {
      match bigheap_pop(heap) {
        Some((c, k)) => {
          let cur = match pc.get(k) {
            Some(v) => v
            None => 0
          }
          if cur == c && c > 0 {
            found = true
            best_c = c
            best_k = k
          }
        }
        None => ()
      }
    }
    if !found {
      break
    }
    let a = (best_k / 4294967296).to_int()
    let b = (best_k % 4294967296).to_int()
    let r = merges.length()
    let nid = csz + r
    merges.push((a, b))
    scores.push(best_c)
    rank_of.set(best_k, r)
    // 重寫涉及本配對的詞
    let wl = match pw.get(best_k) {
      Some(arr) => arr
      None => []
    }
    for wi in wl {
      let w = words[wi]
      let f = freqs[wi]
      // 舊配對減 freq；新配對加 freq（增量）
      let old_pairs : Array[Int64] = []
      for i in 0..<(w.length() - 1) {
        old_pairs.push(pair_key_pub(w[i], w[i + 1]))
      }
      // 合併
      let nxt : Array[Int32] = []
      let mut i = 0
      let mut changed = false
      while i < w.length() {
        if i + 1 < w.length() && w[i] == a && w[i + 1] == b {
          nxt.push(nid)
          i = i + 2
          changed = true
        } else {
          nxt.push(w[i])
          i = i + 1
        }
      }
      if !changed {
        continue
      }
      // 減舊（按出現次數：同一配對出現 m 次 → 減 f·m；與初始計數一致）
      let dec_mult : @hashmap.HashMap[Int64, Int32] = @hashmap.HashMap([])
      for k in old_pairs {
        let c = match dec_mult.get(k) {
          Some(v) => v
          None => 0
        }
        dec_mult.set(k, c + 1)
      }
      for k, m in dec_mult {
        let c = match pc.get(k) {
          Some(v) => v
          None => 0
        }
        let nv = c - f * m
        if nv > 0 {
          pc.set(k, nv)
          bigheap_push(heap, (nv, k))
        } else {
          pc.set(k, 0)
        }
      }
      // 加新（按出現次數）
      let inc_mult : @hashmap.HashMap[Int64, Int32] = @hashmap.HashMap([])
      let inc_seen : Array[Int64] = []
      for i2 in 0..<(nxt.length() - 1) {
        let k = pair_key_pub(nxt[i2], nxt[i2 + 1])
        let c = match inc_mult.get(k) {
          Some(v) => v
          None => 0
        }
        if c == 0 {
          inc_seen.push(k)
        }
        inc_mult.set(k, c + 1)
      }
      for k, m in inc_mult {
        let c = match pc.get(k) {
          Some(v) => v
          None => 0
        }
        pc.set(k, c + f * m)
        bigheap_push(heap, (c + f * m, k))
      }
      words[wi] = nxt
      // pair→word 索引：新配對登錄（若未含 wi）
      for k in inc_seen {
        match pw.get(k) {
          Some(arr) => {
            let mut has = false
            for x in arr {
              if x == wi {
                has = true
              }
            }
            if !has {
              arr.push(wi)
            }
          }
          None => {
            let arr : Array[Int32] = [wi]
            pw.set(k, arr)
          }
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

///|
/// 配對鍵（與 bpe.mbt 私有 pair_key 同式）。
pub fn pair_key_pub(a : Int32, b : Int32) -> Int64 {
  a.to_int64() * 4294967296 + b.to_int64()
}

///|
/// 編碼前 max_tokens 個詞元（與 bpe_tokenize 同切分）。回傳 (ids, 正規化後字元數)。
pub fn bpe_encode_prefix(
  corpus : String,
  b : BpeModel,
  max_tokens : Int32,
) -> (Array[Int32], Int32) {
  let (norm, _st) = normalizeText(corpus)
  let out : Array[Int32] = []
  for p in preTokenize(norm) {
    if out.length() >= max_tokens.to_int() {
      break
    }
    for id in bpe_encode_piece(b, p) {
      if out.length() < max_tokens.to_int() {
        out.push(id)
      }
    }
  }
  let mut nc : Int32 = 0
  for _c in norm {
    nc = nc + 1
  }
  (out, nc)
}
