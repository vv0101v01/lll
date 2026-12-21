// ① 正規化器 ＋ ② 預分詞（T-lm-norm-1..5）

///|
test "T-lm-norm-1 標點正規化：智慧引號／破折號／省略號→ASCII" {
  let (s, st) = @lm.normalizeText("“Hi”—she said…‘ok’")
  assert_eq(s, "\"Hi\"-she said.'ok'")
  assert_true(st.mapped_punct >= 6, msg="mapped punct count")
}

///|
test "T-lm-norm-2 全形轉半形：FF01–FF5E 減 0xFEE0；大小寫保留" {
  let (s, _) = @lm.normalizeText("ＡＢＣ１２３！？")
  assert_eq(s, "ABC123!?")
  let (s2, _) = @lm.normalizeText("。、")
  assert_eq(s2, ".,")
}

///|
test "T-lm-norm-3 控制字元丟棄、空白統一與摺疊、去頭尾" {
  let (s, st) = @lm.normalizeText("  a\tb\n c\u{0}\u{7} d  ")
  assert_eq(s, "a b c d")
  assert_eq(st.dropped, 2)
  assert_true(st.spaces_collapsed >= 3, msg="collapse count")
  // C1、私用區、零寬、BOM、FFFD、軟連字號
  let dirty = "x\u{80}\u{9f}\u{e000}\u{200b}\u{feff}\u{fffd}\u{ad}y"
  let (s2, st2) = @lm.normalizeText(dirty)
  assert_eq(s2, "xy")
  assert_eq(st2.dropped, 7)
  // 非字元 U+FDD1（合法？FDD0–FDEF 皆丟）
  let (s3, _) = @lm.normalizeText("a\u{fdd1}b")
  assert_eq(s3, "ab")
  // NBSP / 全角空格 / 行分隔符
  let (s4, _) = @lm.normalizeText("a\u{a0}b\u{3000}c")
  assert_eq(s4, "a b c")
}

///|
test "T-lm-norm-4 預分詞：詞／標點／空白分界，piece 不混類別" {
  let (s, _) = @lm.normalizeText("Alice's adventure-book, [x]!")
  let ps = @lm.preTokenize(s)
  assert_eq(ps, [
    "Alice", "'s", " ", "adventure", "-", "book", ",", " ", "[", "x", "]", "!",
  ])
  for p in ps {
    let c = @lm.pieceClass(p)
    assert_true(c == 0 || c == 1 || c == 2, msg="class in range")
  }
  // 類別一致：詞 piece 首字元為詞字元；空白 piece 為單一 ' '
  assert_eq(@lm.pieceClass("Alice"), 0)
  assert_eq(@lm.pieceClass(" "), 1)
  assert_eq(@lm.pieceClass("'"), 2)
  // 非 ASCII 詞字元（CJK 連續成詞）
  let (sc, _) = @lm.normalizeText("世界你好，世界")
  let ps2 = @lm.preTokenize(sc)
  assert_eq(ps2, ["世界你好", ",", "世界"])
  assert_eq(@lm.preTokenize("世界。世界"), ["世界", "。", "世界"])
}

///|
test "T-lm-norm-5 不變量：正規化冪等；空字串安全" {
  let (s, _) = @lm.normalizeText("  Hello,\u{a0}World!!  ")
  let (s2, st2) = @lm.normalizeText(s)
  assert_eq(s, s2)
  assert_eq(st2.dropped, 0)
  assert_true(
    st2.spaces_collapsed <= 1,
    msg="second pass collapse <= leading/trailing",
  )
  assert_eq(@lm.preTokenize("").length(), 0)
  let (e, _) = @lm.normalizeText("   ")
  assert_eq(e, "")
}

///|
test "T-lm-norm-6 特殊 token：預分詞不可切分、字面保留、pieceClass=3" {
  // <|think|>…</think> 連同內部文字（大小寫保留；特殊 token 區分大小寫）
  let (s, _) = @lm.normalizeText("<|think|>abc</think>!")
  let ps = @lm.preTokenize(s)
  assert_eq(ps, ["<|think|>", "abc", "</think>", "!"])
  assert_eq(@lm.pieceClass("<|think|>"), 3)
  // 舊別名平滑遷移：<think> 輸出規範名稱 <|think|>
  assert_eq(@lm.preTokenize("<think>x"), ["<|think|>", "x"])
  assert_eq(@lm.preTokenize("<eos>"), ["<|eos|>"])
  assert_eq(@lm.special_tokens().length(), 31)
  assert_eq(@lm.pieceClass("</answer>"), 3)
  assert_eq(@lm.pieceClass("<|eos|>"), 3)
  // 與普通 < 符號區分：不成 token 者照常標點切分
  let ps2 = @lm.preTokenize("a < b")
  assert_eq(ps2, ["a", " ", "<", " ", "b"])
  // 特殊 token 表
  let st = @lm.special_tokens()
  assert_eq(st.length(), 31)
  assert_true(@lm.is_special_piece("<|answer|>"), msg="special piece")
  assert_true(
    !@lm.is_special_piece("<answer>"),
    msg="legacy alias is not canonical",
  )
  assert_true(!@lm.is_special_piece("think"), msg="not special")
  // 相鄰無空白亦可切出（舊別名一律輸出規範名稱）
  let (s3, _) = @lm.normalizeText("<think>x</think><answer>y</answer><eos>")
  let ps3 = @lm.preTokenize(s3)
  assert_eq(ps3, [
    "<|think|>", "x", "</think>", "<|answer|>", "y", "</answer>", "<|eos|>",
  ])
}

///|
test "T-lm-norm-5 項目符號→空白；符號非詞字元；重音字母與連字仍為詞字元" {
  let (s, _) = @lm.normalizeText("café • ﬁne © 3×4")
  let ps = @lm.preTokenize(s)
  assert_true(ps.contains("café"), msg="accented letter kept in word")
  assert_true(ps.contains("ﬁne"), msg="ligature kept in word")
  assert_false(ps.contains("•"), msg="bullet mapped to space")
  assert_true(ps.contains("©"), msg="symbol is its own piece")
  assert_false(@lm.is_word_char(0xA9), msg="© not word char")
  assert_true(@lm.is_word_char(0xE9), msg="é word char")
}

///|
test "T-lm-norm-6 詞表目標：Brain-1 16,384、Brain-2 32,768 換算合併數" {
  assert_eq(@lm.merges_for_vocab(@lm.brain1_vocab()) + 256 + 31, 16384)
  assert_eq(@lm.merges_for_vocab(@lm.brain2_vocab()) + 256 + 31, 32768)
  assert_eq(
    @lm.merges_for_vocab(@lm.brain1_vocab()) +
    256 +
    @lm.special_tokens().length(),
    16384,
  )
}

///|
test "T-lm-norm-7 數字逐位切分；縮寫整段一 piece；ing／ed／ly 詞尾切分並有例外表" {
  let (s, _) = @lm.normalizeText(
    "Room 2026 don't running walked quickly thing family",
  )
  let ps = @lm.preTokenize(s)
  assert_true(ps.contains("2"), msg="digit is its own piece")
  assert_true(ps.contains("6"), msg="digit is its own piece")
  assert_true(ps.contains("'t"), msg="clitic is one piece")
  assert_true(ps.contains("ing"), msg="ing suffix split")
  assert_true(ps.contains("ed"), msg="ed suffix split")
  assert_true(ps.contains("ly"), msg="ly suffix split")
  assert_true(ps.contains("thing"), msg="exception kept whole")
  assert_true(ps.contains("family"), msg="exception kept whole")
  assert_eq(@lm.morph_parts("walked"), ["walk", "ed"])
  assert_eq(@lm.morph_parts("Running"), ["Runn", "ing"])
  assert_eq(@lm.morph_parts("red"), ["red"])
}
