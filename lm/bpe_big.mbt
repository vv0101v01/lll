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
///                vocab = chars + merges + 5 special；roundtrip 可逆。
/// ================================================================

///|
/// 串流掃描輔助：從迭代器補足待讀場（pend 尾端＝下一字元）。
fn fill_pend(pend : Array[Char], it : Iter[Char], want : Int32) -> Unit {
  while pend.length() < want {
    match it.next() {
      Some(c) => pend.push(c)
      None => break
    }
  }
}

///|
/// 以 pend 前綴（自尾端起算）比對特殊 token（最長優先）；回傳 (idx, len)。
fn match_special_pend(
  pend : Array[Char],
  sts_chars : Array[Array[Char]],
) -> (Int32, Int32) {
  let n = pend.length()
  let mut hit_idx = -1
  let mut hit_len = 0
  for t in 0..<sts_chars.length() {
    let tc = sts_chars[t]
    if tc.length() <= n && tc.length() > hit_len {
      let mut ok = true
      for j in 0..<tc.length() {
        if pend[n - 1 - j] != tc[j] {
          ok = false
        }
      }
      if ok {
        hit_idx = t
        hit_len = tc.length()
      }
    }
  }
  (hit_idx, hit_len)
}

///|
/// 串流預分詞＋計頻：與 normalizeText + preTokenize 等價（不保留 piece 陣列），
/// 直接累加 piece 頻次。回傳 (頻次表, 計數的 piece 總數)。
/// 記憶體：O(1) 掃描緩衝（不把語料展開成 Char 陣列；77MB 語料可跑）。
pub fn bpe_word_freq(
  corpus : String,
) -> (@hashmap.HashMap[String, Int32], Int32) {
  let (norm, _st) = normalizeText(corpus)
  let wf : @hashmap.HashMap[String, Int32] = @hashmap.HashMap([])
  let it = norm.iter()
  let pend : Array[Char] = []
  let sb = StringBuilder()
  let mut in_word = false
  let mut total = 0
  let sts = special_tokens()
  let sts_chars = Array::makei(sts.length(), fn(i) { sts[i].to_array() })
  let mut max_sp = 0
  for tc in sts_chars {
    if tc.length() > max_sp {
      max_sp = tc.length()
    }
  }
  fill_pend(pend, it, 1)
  while pend.length() > 0 {
    // 特殊 token（`<` 起頭；kMP 式前綴比對）
    if pend[pend.length() - 1] == '<' && max_sp > 1 {
      fill_pend(pend, it, max_sp)
      let (hit_idx, hit_len) = match_special_pend(pend, sts_chars)
      if hit_idx >= 0 {
        for _ in 0..<hit_len {
          let _ = pend.pop()
        }
        if in_word {
          let k = sb.to_string()
          sb.reset()
          in_word = false
          let c = match wf.get(k) {
            Some(v) => v
            None => 0
          }
          wf.set(k, c + 1)
          total = total + 1
        }
        let k = sts[hit_idx]
        let c = match wf.get(k) {
          Some(v) => v
          None => 0
        }
        wf.set(k, c + 1)
        total = total + 1
        fill_pend(pend, it, 1)
        continue
      }
    }
    let ch = match pend.pop() {
      Some(c) => c
      None => break
    }
    if is_word_char_pub(ch) {
      sb.write_char(ch)
      in_word = true
    } else {
      if in_word {
        let k = sb.to_string()
        sb.reset()
        in_word = false
        let c = match wf.get(k) {
          Some(v) => v
          None => 0
        }
        wf.set(k, c + 1)
        total = total + 1
      }
      let one = StringBuilder()
      one.write_char(ch)
      let k = one.to_string()
      let c = match wf.get(k) {
        Some(v) => v
        None => 0
      }
      wf.set(k, c + 1)
      total = total + 1
    }
    fill_pend(pend, it, 1)
  }
  if in_word {
    let k = sb.to_string()
    sb.reset()
    let c = match wf.get(k) {
      Some(v) => v
      None => 0
    }
    wf.set(k, c + 1)
    total = total + 1
  }
  (wf, total)
}

///|
/// 詞字元判定（與 norm.mbt 的私有 is_word_char 同式；此為公開別名）。
pub fn is_word_char_pub(ch : Char) -> Bool {
  let ord = ch.to_int()
  if ord >= 'a'.to_int() && ord <= 'z'.to_int() {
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
/// 最大堆元素：(count, pair_key)。
priv struct BigHeap {
  a : Array[(Int32, Int64)]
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
    words_s.push(k)
    freqs.push(v)
  }
  let nw = words_s.length()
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
/// 串流編碼前綴：正規化 → 掃描 piece（同 preTokenize 規則）→
/// bpe_encode_piece；累積至 max_tokens 即停。回傳 (tokens, 已掃描字元數)。
/// 記憶體：串流迭代（不展開 Char 陣列）。
pub fn bpe_encode_prefix(
  corpus : String,
  b : BpeModel,
  max_tokens : Int32,
) -> (Array[Int32], Int32) {
  let (norm, _st) = normalizeText(corpus)
  let it = norm.iter()
  let pend : Array[Char] = []
  let out : Array[Int32] = []
  let sb = StringBuilder()
  let mut in_word = false
  let sts = special_tokens()
  let sts_chars = Array::makei(sts.length(), fn(i) { sts[i].to_array() })
  let mut max_sp = 0
  for tc in sts_chars {
    if tc.length() > max_sp {
      max_sp = tc.length()
    }
  }
  let mut scanned = 0
  let mut stopped = false
  fill_pend(pend, it, 1)
  while pend.length() > 0 && !stopped {
    if pend[pend.length() - 1] == '<' && max_sp > 1 {
      fill_pend(pend, it, max_sp)
      let (hit_idx, hit_len) = match_special_pend(pend, sts_chars)
      if hit_idx >= 0 {
        for _ in 0..<hit_len {
          let _ = pend.pop()
        }
        if in_word {
          for id in bpe_encode_piece(b, sb.to_string()) {
            out.push(id)
          }
          sb.reset()
          in_word = false
        }
        out.push(bpe_special_base(b) + hit_idx)
        scanned = scanned + hit_len
        if out.length() >= max_tokens {
          stopped = true
        }
        fill_pend(pend, it, 1)
        continue
      }
    }
    let ch = match pend.pop() {
      Some(c) => c
      None => break
    }
    scanned = scanned + 1
    if is_word_char_pub(ch) {
      sb.write_char(ch)
      in_word = true
    } else {
      if in_word {
        for id in bpe_encode_piece(b, sb.to_string()) {
          out.push(id)
        }
        sb.reset()
        in_word = false
        if out.length() >= max_tokens {
          stopped = true
          fill_pend(pend, it, 1)
          continue
        }
      }
      let one = StringBuilder()
      one.write_char(ch)
      for id in bpe_encode_piece(b, one.to_string()) {
        out.push(id)
      }
      if out.length() >= max_tokens {
        stopped = true
      }
    }
    fill_pend(pend, it, 1)
  }
  if !stopped && in_word {
    for id in bpe_encode_piece(b, sb.to_string()) {
      out.push(id)
    }
  }
  let res = if out.length() > max_tokens {
    out[:max_tokens].to_owned()
  } else {
    out
  }
  (res, scanned)
}
