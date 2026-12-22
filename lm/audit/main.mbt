///|
/// 語料審查工具（第七部份）：對 lm/data/pool_a/（101 檔，第六輪起）逐項量測。
/// 用法：moon run lm/audit --release --target native
/// 量測：正規化、預分詞（詞／數字／空白／標點／縮寫／詞尾）、無損往返、
/// BPE 訓練（Brain-1 16,384 與 Brain-2 32,768 詞表）、詞元比例 token_ratio、
/// 覆蓋不足的常見詞、詞嵌入（因子化葉表）、上下文視窗（PPMI 欄記憶體）。
/// 時間單位：@env.now() 為毫秒。

///|
fn is_digit_char(c : Char) -> Bool {
  c >= '0' && c <= '9'
}

///|
fn audit_bpe(
  corpus : String,
  wf : @hashmap.HashMap[String, Int32],
  total : Int32,
  vocab_target : Int32,
) -> Unit {
  let n_merges = @lm.merges_for_vocab(vocab_target)
  let t1 = @env.now()
  let bpe = @lm.bpe_train_freq(wf, n_merges)
  let vocab = @lm.bpe_vocab(bpe)
  println(
    "@@bpe target=\{vocab_target} merges=\{bpe.merges.length()} specials=\{bpe.specials.length()} vocab=\{vocab} unk_id=\{@lm.bpe_unk(bpe)} train_ms=\{@env.now() - t1}",
  )
  let mut tok_total : Int64 = 0
  let mut lossy : Int32 = 0
  let mut unk_hits : Int64 = 0
  let mut single : Int64 = 0
  let mut words_occ : Int64 = 0
  let mut split3 : Int64 = 0
  let frag : Array[(Int32, String, Int32)] = []
  for k, v in wf {
    let ids = @lm.bpe_encode_piece(bpe, k)
    let cnt = v.to_int64()
    tok_total = tok_total + ids.length().to_int64() * cnt
    for id in ids {
      if id == @lm.bpe_unk(bpe) {
        unk_hits = unk_hits + cnt
      }
    }
    if @lm.bpe_decode(bpe, ids) != k {
      lossy = lossy + 1
    }
    if @lm.pieceClass(k) == 0 {
      words_occ = words_occ + cnt
      if ids.length() == 1 {
        single = single + cnt
      }
      if ids.length() >= 3 {
        split3 = split3 + cnt
        if v >= 30 {
          frag.push((v, k, ids.length()))
        }
      }
    }
  }
  let ratio = tok_total.to_double() / total.to_double()
  println(
    "@@tok target=\{vocab_target} tokens=\{tok_total} pieces=\{total} token_ratio=\{ratio} lossy_pieces=\{lossy} unk_hits=\{unk_hits}",
  )
  println(
    "@@cover target=\{vocab_target} word_occ=\{words_occ} single_token_pct=\{single.to_double() * 100.0 / words_occ.to_double()} split3plus_pct=\{split3.to_double() * 100.0 / words_occ.to_double()} split3plus_types_freq30=\{frag.length()}",
  )
  frag.sort_by(fn(a, b) {
    if a.0 > b.0 {
      -1
    } else if a.0 < b.0 {
      1
    } else {
      0
    }
  })
  let mut shown = 0
  for f in frag {
    if shown < 25 {
      println("@@frag target=\{vocab_target} \{f.1} freq=\{f.0} tokens=\{f.2}")
      shown = shown + 1
    }
  }
  if vocab_target == @lm.brain1_vocab() {
    let d : Int32 = 128
    let fe = @lm.factor_emb_new(bpe, d, 7L)
    let leaves = @lm.factor_param_count(fe) / d
    println(
      "@@emb leaves=\{leaves} factor_params=\{@lm.factor_param_count(fe)} dense_V_d=\{vocab * d} saving_x=\{vocab.to_double() / leaves.to_double()}",
    )
    let _ = corpus
  }
}

///|
/// P2「train-only 16k BPE 決定性重訓 ＋ merges sha256 核對」：
/// `moon run lm/audit --release --target native -- bpe16k`
/// 讀 train split 93 檔 → 詞頻 → bpe_train_freq(16,097) → 佈局列印
/// 與入倉指紋（lm/data/bpe16k_train.sha256）核對。
async fn bpe16k_train_only() -> Unit {
  let t0 = @env.now()
  let paths_all = @corpus.read_list("lm/data/pool_a_manifest.txt")
  let splits = @corpus.read_list("lm/data/pool_a_split.txt")
  let paths = @corpus.filter_split(paths_all, splits, "train")
  let corpus = @corpus.load_texts("lm/data/pool_a", paths)
  println(
    "@@bpe16k split=train files=\{paths.length()}/\{paths_all.length()} chars=\{corpus.length()} load_ms=\{@env.now() - t0}",
  )
  let (wf, total) = @lm.bpe_word_freq(corpus)
  println("@@bpe16k freq total=\{total} distinct=\{wf.length()}")
  let n_merges = @lm.merges_for_vocab(@lm.brain1_vocab())
  let t1 = @env.now()
  let bpe = @lm.bpe_train_freq(wf, n_merges)
  let train_ms = @env.now() - t1
  let vocab = @lm.bpe_vocab(bpe)
  let unk = @lm.bpe_unk(bpe)
  let sb0 = bpe.chars.length() + bpe.merges.length()
  println(
    "@@bpe16k layout chars=\{bpe.chars.length()} merges=\{bpe.merges.length()} specials=\{bpe.specials.length()} vocab=\{vocab} unk=\{unk} sb0=\{sb0} train_ms=\{train_ms}",
  )
  let fp = @lm.bpe_merges_fingerprint(bpe)
  println("@@bpe16k fingerprint_sha256=\{fp}")
  // 核對入倉記錄（決定性：重訓 → 同指紋）
  let rec = @corpus.read_list("lm/data/bpe16k_train.sha256")
  if rec.length() == 1 {
    let verdict = if rec[0] == fp { "MATCH" } else { "MISMATCH" }
    println("@@bpe16k verify=\{verdict} recorded=\{rec[0]}")
  } else {
    println(
      "@@bpe16k verify=NO_RECORD (執行一次後將指紋寫入 lm/data/bpe16k_train.sha256)",
    )
  }
}

///|
async fn main {
  let mut bpe16k_only = false
  for a in @env.args() {
    if a == "bpe16k" {
      bpe16k_only = true
    }
  }
  if bpe16k_only {
    bpe16k_train_only()
    return
  }
  let t0 = @env.now()
  // 第六輪（2026-12-21）：pool_a 101 檔全量（manifest 序=檔名序，確定性）。
  let paths = @corpus.read_list("lm/data/pool_a_manifest.txt")
  let corpus = @corpus.load_texts("lm/data/pool_a", paths)
  println(
    "@@load pool_a files=\{paths.length()} chars=\{corpus.char_length()} ms=\{@env.now() - t0}",
  )
  println("@@load combined_chars=\{corpus.length()}")
  // 1) 正規化
  let (norm, st) = @lm.normalizeText(corpus)
  println(
    "@@norm chars=\{norm.length()} dropped=\{st.dropped} spaces_collapsed=\{st.spaces_collapsed} mapped_punct=\{st.mapped_punct}",
  )
  let mut na : Int32 = 0
  for c in norm {
    if c.to_int() > 127 {
      na = na + 1
    }
  }
  println("@@norm nonascii_left=\{na}")

  // 2) 預分詞分類
  let pieces = @lm.preTokenize(norm)

  // 覆蓋探針（高中學術詞 30）：單遍 normalize 後計數。
  // 第六輪去重：不再對兩池各做一次 normalize+preTokenize（舊版雙池獨立正規化）。
  let probes = [
    "analysis", "hypothesis", "evaluate", "equation", "molecule", "derivative", "photosynthesis",
    "energy", "function", "theory", "economy", "environment", "democracy", "government",
    "atom", "electron", "polynomial", "geometry", "triangle", "variable", "chemical",
    "reaction", "cell", "species", "evidence", "argument", "significant", "consequence",
    "hypotenuse", "isotope",
  ]
  let mut p_hit = 0
  let miss : Array[String] = []
  for pw in probes {
    let mut c = 0
    for w in pieces {
      if w.to_lower() == pw {
        c = c + 1
      }
    }
    if c > 0 {
      p_hit = p_hit + 1
    } else {
      miss.push(pw)
    }
    println("@@probe \{pw} n=\{c}")
  }
  println(
    "@@probe_summary total=\{probes.length()} hit=\{p_hit} still_missing=\{miss.length()}",
  )
  for m in miss {
    println("@@probe_missing \{m}")
  }
  let mut n_word : Int32 = 0
  let mut n_cap : Int32 = 0
  let mut n_upper : Int32 = 0
  let mut n_digit_piece : Int32 = 0
  let mut n_clitic : Int32 = 0
  let mut n_space : Int32 = 0
  let mut n_punct : Int32 = 0
  let mut n_ing : Int32 = 0
  let mut n_ed : Int32 = 0
  let mut n_ly : Int32 = 0
  for p in pieces {
    let cs = p.to_array()
    match @lm.pieceClass(p) {
      0 => {
        n_word = n_word + 1
        if cs[0] >= 'A' && cs[0] <= 'Z' {
          n_cap = n_cap + 1
        }
        if cs.length() == 1 && is_digit_char(cs[0]) {
          n_digit_piece = n_digit_piece + 1
        }
        if cs.length() > 1 && cs.all(fn(ch) { ch >= 'A' && ch <= 'Z' }) {
          n_upper = n_upper + 1
        }
        if p == "ing" {
          n_ing = n_ing + 1
        } else if p == "ed" {
          n_ed = n_ed + 1
        } else if p == "ly" {
          n_ly = n_ly + 1
        }
      }
      1 => n_space = n_space + 1
      2 => n_punct = n_punct + 1
      _ => ()
    }
    if cs.length() >= 2 && cs[0] == '\'' {
      n_clitic = n_clitic + 1
    }
  }
  println(
    "@@pre pieces=\{pieces.length()} words=\{n_word} cap_words=\{n_cap} all_caps=\{n_upper} digits=\{n_digit_piece} clitic_pieces=\{n_clitic} spaces=\{n_space} punct=\{n_punct}",
  )
  println("@@morph ing_pieces=\{n_ing} ed_pieces=\{n_ed} ly_pieces=\{n_ly}")

  // 3) 詞頻
  let (wf, total) = @lm.bpe_word_freq(corpus)
  println("@@freq total=\{total} distinct_pieces=\{wf.length()}")

  // 4) 兩個詞表目標
  audit_bpe(corpus, wf, total, @lm.brain1_vocab())
  audit_bpe(corpus, wf, total, @lm.brain2_vocab())

  // 5) 上下文視窗：PPMI 稠密欄（記憶體）
  for vt in [@lm.brain1_vocab(), @lm.brain2_vocab()] {
    for csz in [128, 512] {
      let cells = vt.to_int64() * csz.to_int64()
      println(
        "@@ctx vocab=\{vt} n_ctx=\{csz} ppmi_cells=\{cells} mb_f64=\{cells * 8L / 1048576L}",
      )
    }
  }
}
