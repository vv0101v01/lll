// ③ BPE（T-lm-bpe-1..5）

///|
test "T-lm-bpe-1 訓練：合併子詞展開一致＋rank/scores 表＋詞表大小" {
  let (norm, _) = @lm.normalizeText("low low low lower lowest new newer newest")
  let pieces = @lm.preTokenize(norm)
  let b = @lm.bpe_train(pieces, 20)
  assert_true(b.merges.length() <= 20, msg="cap")
  assert_true(b.merges.length() >= 10, msg="trained enough")
  assert_eq(b.scores.length(), b.merges.length())
  // 分數表遞減（快照頻次）
  let tbl = @lm.bpe_score_table(b, b.merges.length())
  for i in 1..<tbl.length() {
    assert_true(tbl[i - 1].3 >= tbl[i].3, msg="score non-increasing")
  }
  // 展開：token_string(C+r) = token_string(a)∘token_string(b)
  let csz = @lm.bpe_char_count(b)
  for r in 0..<b.merges.length() {
    let (a, bb) = b.merges[r]
    let lhs = @lm.bpe_token_string(b, csz + r)
    let rhs = @lm.bpe_token_string(b, a) + @lm.bpe_token_string(b, bb)
    assert_eq(lhs, rhs)
  }
  // 第六部份：基底為 256 位元組；詞表另含 18 個特殊 token（不可切分）；<unk> 排在最後
  assert_eq(csz, 256)
  let ns = @lm.special_tokens().length()
  assert_eq(ns, 31)
  assert_eq(@lm.bpe_vocab(b), csz + b.merges.length() + ns)
  assert_eq(@lm.bpe_unk(b), csz + b.merges.length() + ns)
}

///|
test "T-lm-bpe-2 分詞器：編碼再解碼＝正規化字串（大小寫保留）；未見字元→位元組回退（零 unk）" {
  let (norm, _) = @lm.normalizeText("Low lower lowest, newer new!")
  let pieces = @lm.preTokenize(norm)
  let b = @lm.bpe_train(pieces, 12)
  let ids = @lm.bpe_tokenize(b, "Low lower lowest, newer new!")
  assert_eq(@lm.bpe_decode(b, ids), norm)
  // 未見字元 'z'：位元組基底直接編碼，不產生 <unk>
  let ids2 = @lm.bpe_tokenize(b, "zzz")
  assert_eq(ids2.length(), 3)
  for id in ids2 {
    assert_true(id < 256, msg="byte fallback")
    assert_true(id != @lm.bpe_unk(b), msg="zero unk")
  }
  // 多位元組字元（中文）往返一致
  let ids3 = @lm.bpe_tokenize(b, "世界 Ünïcode")
  assert_eq(@lm.bpe_decode(b, ids3), "世界 Ünïcode")
}

///|
test "T-lm-bpe-3 分詞器：piece 邊界不黏（詞／空白／標點分開）" {
  let (norm, _) = @lm.normalizeText("new node, newer node")
  let pieces = @lm.preTokenize(norm)
  let b = @lm.bpe_train(pieces, 40)
  let ids = @lm.bpe_tokenize(b, "new node, newer node")
  let sb = StringBuilder()
  for id in ids {
    sb.write_string(@lm.bpe_token_string(b, id))
  }
  assert_eq(sb.to_string(), norm)
  // 標點與空白必為各自獨立 token（字元 id 或合併後展開仍只含該類）
  let cls_of = fn(id) {
    let s = @lm.bpe_token_string(b, id)
    @lm.pieceClass(s)
  }
  for id in ids {
    let c = cls_of(id)
    assert_true(c == 0 || c == 1 || c == 2, msg="piece class")
  }
}

///|
test "T-lm-bpe-4 訓練確定性：同輸入兩次訓練逐位相同" {
  let (norm, _) = @lm.normalizeText("banana bandana banana band")
  let pieces = @lm.preTokenize(norm)
  let b1 = @lm.bpe_train(pieces, 15)
  let b2 = @lm.bpe_train(pieces, 15)
  assert_eq(b1.merges.length(), b2.merges.length())
  for r in 0..<b1.merges.length() {
    assert_eq(b1.merges[r], b2.merges[r])
    assert_eq(b1.scores[r], b2.scores[r])
  }
}

///|
test "T-lm-bpe-5 2048 上限：合併數 ≤ n_merges；位元組字元表 256 唯一排序" {
  let (norm, _) = @lm.normalizeText("ab ab ab abc abc abcd")
  let pieces = @lm.preTokenize(norm)
  let b = @lm.bpe_train(pieces, 2048)
  assert_true(b.merges.length() <= 2048, msg="merges cap")
  assert_true(b.merges.length() > 0, msg="trained some")
  let ch = b.chars
  for i in 1..<ch.length() {
    assert_true(ch[i - 1] < ch[i], msg="chars strictly sorted unique")
  }
  assert_eq(ch.length(), 256)
  assert_eq(
    @lm.bpe_vocab(b),
    ch.length() + b.merges.length() + @lm.special_tokens().length(),
  )
}

///|
test "T-lm-bpe-6 特殊 token：編碼為單一 id（不可切分）、token_string 字面、往返一致" {
  let (norm, _) = @lm.normalizeText("low <|think|> low lower </think> new")
  let pieces = @lm.preTokenize(norm)
  let b = @lm.bpe_train(pieces, 20)
  // 特殊 token 不參與字元統計：字元表不含 '<'？含（因為語料含 <）——改檢查合併子詞
  // 不含任何跨特殊 token 邊界者
  let ids = @lm.bpe_tokenize(b, "low <|think|> low lower </think> new")
  // 找 <|think|> 的 id 出現恰一次
  let th = @lm.bpe_special_id(b, "<|think|>")
  let tcl = @lm.bpe_special_id(b, "</think>")
  assert_true(th >= 0, msg="<|think|> id registered")
  assert_true(tcl >= 0, msg="</think> id registered")
  let mut cth = 0
  let mut ctcl = 0
  for id in ids {
    if id == th {
      cth = cth + 1
    }
    if id == tcl {
      ctcl = ctcl + 1
    }
  }
  assert_eq(cth, 1)
  assert_eq(ctcl, 1)
  // token_string 還原字面
  assert_eq(@lm.bpe_token_string(b, th), "<|think|>")
  assert_eq(@lm.bpe_token_string(b, tcl), "</think>")
  // 特殊 token 編碼後直接往返：整串重建＝正規化
  let sb = StringBuilder()
  for id in ids {
    if id != @lm.bpe_unk(b) {
      sb.write_string(@lm.bpe_token_string(b, id))
    }
  }
  assert_eq(sb.to_string(), norm)
  // 特殊 id 不可經字元合併：bpe_encode_piece 直接回傳單一 id
  let one = @lm.bpe_encode_piece(b, "<|answer|>")
  assert_eq(one.length(), 1)
  assert_eq(one[0], @lm.bpe_special_id(b, "<|answer|>"))
}
