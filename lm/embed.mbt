///|
/// ================================================================
/// ④ 詞嵌入層：Token ID → @markov.Arena 上的連續向量視圖（Kernel 1×d / ZView）
/// ---------------------------------------------------------------
/// 設計：
///   - 整個嵌入表 E ∈ ℝ^{V×d} 以 @markov.arena_alloc 一次性配置在 Arena 池上
///     （一個 V×d Kernel 視圖；`tab.buf` 即 `arena.pool`，physical_equal 見證）。
///   - 單一 Token 的嵌入列不複製：`embed_row` 回傳 1×d subkernel 視圖、
///     `embed_zview` 回傳等價 ZView（zrow），兩者都直接別名 Arena 池，
///     寫入視圖即寫入 Arena（別名語意）。
///   - 詞表佈局：id ∈ [0, V)，V = bpe_vocab + 1（末位 <unk>）。
/// 不變量（測試）：
///   T-lm-emb-1 別名：zview.buf 與 arena.pool 同一（physical_equal），
///              zset 寫入可經由 embed_get 讀出。
///   T-lm-emb-2 視圖偏移：row(id).off = arena 起點 + id·d；ZView.len = d。
///   T-lm-emb-3 跨視圖一致：embed_row 與 embed_zview 逐元素相等。

///|
/// 詞嵌入層（Arena 上的 V×d 視圖）。
pub(all) struct Embed {
  tab : @markov.Kernel // V×d，位於 Arena 池上（arena_alloc 配置）
  vocab : Int32
  d : Int32
}

///|
/// 於 Arena 配置 V×d 嵌入表（一次性連續區段）。
pub fn embed_new(arena : @markov.Arena, vocab : Int32, d : Int32) -> Embed {
  let tab = @markov.arena_alloc(arena, vocab, d)
  Embed::{ tab, vocab, d, }
}

///|
/// Token id → Kernel 1×d 視圖（零拷貝；subkernel 共享 Arena 緩衝）。
pub fn embed_row(e : Embed, id : Int32) -> @markov.Kernel {
  if id < 0 || id >= e.vocab {
    abort("embed_row: token id out of range")
  }
  @markov.subkernel(e.tab, id, 0, 1, e.d)
}

///|
/// Token id → ZView（長 d，步長 1；直接指向 Arena 池的同一段）。
pub fn embed_zview(e : Embed, id : Int32) -> @markov.ZView {
  if id < 0 || id >= e.vocab {
    abort("embed_zview: token id out of range")
  }
  @markov.zrow(e.tab, id)
}

///|
/// 讀取嵌入分量 (id, k)。
pub fn embed_get(e : Embed, id : Int32, k : Int32) -> Double {
  @markov.at(e.tab, id, k)
}

///|
/// 寫入一列嵌入（向量長須為 d）。
pub fn embed_set_row(e : Embed, id : Int32, v : Array[Double]) -> Unit {
  if v.length() != e.d {
    abort("embed_set_row: dimension mismatch")
  }
  for k in 0..<e.d {
    e.tab.buf[e.tab.off + id * e.tab.rs + k] = v[k]
  }
}

///|
/// 寫入單一嵌入分量（經 Arena 池）。
pub fn embed_set(e : Embed, id : Int32, k : Int32, x : Double) -> Unit {
  e.tab.buf[e.tab.off + id * e.tab.rs + k] = x
}

///|
/// 別名見證：嵌入表緩衝 == Arena 池（同一 Array 實體）。
pub fn embed_aliases_arena(e : Embed, arena : @markov.Arena) -> Bool {
  physical_equal(e.tab.buf, arena.pool)
}

///|
/// 嵌入表已用元素數（= V·d）。
pub fn embed_elems(e : Embed) -> Int32 {
  e.vocab * e.d
}
