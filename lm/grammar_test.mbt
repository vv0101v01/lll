// ZDD 語法硬遮罩（T-lm-gram-1..3）

///|
test "T-lm-gram-1 ZDD 轉移：開啟／關閉成對；未開啟即關、重開皆非法" {
  let g = @lm.grammar_new()
  // 0 → {工具呼叫}
  assert_eq(@lm.grammar_step(g, 0, "<|tool_call|>"), 1)
  // 關閉合法回到 0
  assert_eq(@lm.grammar_step(g, 1, "</tool_call>"), 0)
  // 未開啟即關閉：非法
  assert_eq(@lm.grammar_step(g, 0, "</tool_call>"), -1)
  // 已開啟再開：非法
  assert_eq(@lm.grammar_step(g, 1, "<|tool_call|>"), -1)
  // 非括號詞元：狀態不變
  assert_eq(@lm.grammar_step(g, 5, "hello"), 5)
}

///|
test "T-lm-gram-2 巢狀規則：思考不可與答案並開；搜尋內可開資訊；引用只在答案內" {
  let g = @lm.grammar_new()
  // {答案} 之後開思考：{答案,思考} 不在合法族內
  let ans = @lm.grammar_step(g, 0, "<|answer|>")
  assert_eq(ans, 1 << 4)
  assert_eq(@lm.grammar_step(g, ans, "<|think|>"), -1)
  // 答案內可開引用
  let cite = @lm.grammar_step(g, ans, "<|cite|>")
  assert_eq(cite, (1 << 4) | (1 << 6))
  // 引用不可單獨開啟（不在答案內）
  assert_eq(@lm.grammar_step(g, 0, "<|cite|>"), -1)
  // 搜尋 → 資訊 合法；先關搜尋（資訊仍開）非法
  let s1 = @lm.grammar_step(g, 0, "<|search|>")
  let s2 = @lm.grammar_step(g, s1, "<|information|>")
  assert_eq(s2, (1 << 2) | (1 << 3))
  assert_eq(@lm.grammar_step(g, s2, "</search>"), -1)
  // 正確順序：先關資訊再關搜尋
  let s3 = @lm.grammar_step(g, s2, "</information>")
  assert_eq(@lm.grammar_step(g, s3, "</search>"), 0)
}

///|
test "T-lm-gram-3 硬遮罩：不允許的括號詞元 logit 為 -1e300；一般詞元不受影響" {
  let g = @lm.grammar_new()
  let cfg_text = "the cat sat on the mat. <|answer|> yes </answer> <|think|> a </think>"
  let pieces = @lm.preTokenize(@lm.normalizeText(cfg_text).0)
  let b = @lm.bpe_train(pieces, 8)
  let v = @lm.bpe_vocab(b) + 1
  let logits = Array::make(v, 0.0)
  // 狀態 ∅：思考可取樣
  @lm.grammar_mask_logits(g, 0, b, logits)
  let th = @lm.bpe_special_id(b, "<|think|>")
  assert_eq(logits[th], 0.0)
  // 狀態 {答案}：思考被遮罩；答案內的引用未開，引用可開（答案內）
  let logits2 = Array::make(v, 0.0)
  @lm.grammar_mask_logits(g, 1 << 4, b, logits2)
  assert_eq(logits2[th], -1.0e300)
  let ci = @lm.bpe_special_id(b, "<|cite|>")
  assert_eq(logits2[ci], 0.0)
  // 一般 byte 詞元不受遮罩
  assert_eq(logits2[65], 0.0)
}
