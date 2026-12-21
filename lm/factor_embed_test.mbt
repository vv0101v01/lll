// §5.1 因子化嵌入與綁定輸出頭（T-lm-fac-1..4）

///|
test "T-lm-fac-1 參數量＝葉數×d，與詞表大小無關（小／大合併表參數相同）" {
  let (norm, _) = @lm.normalizeText(fixture_text())
  let pieces = @lm.preTokenize(norm)
  let small = @lm.bpe_train(pieces, 4)
  let big = @lm.bpe_train(pieces, 200)
  let d = 8
  let fs = @lm.factor_emb_new(small, d, 7L)
  let fb = @lm.factor_emb_new(big, d, 7L)
  assert_true(big.merges.length() > small.merges.length(), msg="vocab grows")
  assert_eq(
    @lm.factor_param_count(fs),
    (256 + @lm.special_tokens().length()) * d,
  )
  assert_eq(@lm.factor_param_count(fb), @lm.factor_param_count(fs))
  assert_true(
    @lm.bpe_vocab(big) > @lm.bpe_vocab(small),
    msg="vocab grew but parameters did not",
  )
}

///|
test "T-lm-fac-2 樹葉合成：合併詞元向量＝其兩子詞元向量之和" {
  let (norm, _) = @lm.normalizeText(fixture_text())
  let pieces = @lm.preTokenize(norm)
  let b = @lm.bpe_train(pieces, 60)
  let fe = @lm.factor_emb_new(b, 6, 3L)
  let c = b.chars.length()
  for r in 0..<b.merges.length() {
    let (a, bb) = b.merges[r]
    let lhs = @lm.factor_token_vec(fe, c + r)
    let va = @lm.factor_token_vec(fe, a)
    let vb = @lm.factor_token_vec(fe, bb)
    for k in 0..<6 {
      assert_true((lhs[k] - (va[k] + vb[k])).abs() < 1.0e-12, msg="sum rule")
    }
  }
}

///|
test "T-lm-fac-3 綁定輸出頭：logit_v＝<狀態, vec(v)>＋偏置；特殊 token 向量即其葉" {
  let (norm, _) = @lm.normalizeText(fixture_text())
  let pieces = @lm.preTokenize(norm)
  let b = @lm.bpe_train(pieces, 30)
  let d = 5
  let fe = @lm.factor_emb_new(b, d, 11L)
  let v = @lm.bpe_vocab(b) + 1
  let bias = Array::make(v, 0.0)
  // 狀態取第 2 個基底向量：logit_v 應等於 vec(v)[2]
  let state = [0.0, 0.0, 1.0, 0.0, 0.0]
  let lg = @lm.factor_logits(fe, state, bias)
  assert_eq(lg.length(), v)
  for id in 0..<(v - 1) {
    let tv = @lm.factor_token_vec(fe, id.to_int())
    assert_true((lg[id] - tv[2]).abs() < 1.0e-12, msg="tied head")
  }
  // 特殊 token：向量＝葉表對應列
  let th = @lm.bpe_special_id(b, "<|think|>")
  let sp = @lm.special_tokens()
  let mut k_think = -1
  for i in 0..<sp.length() {
    if sp[i] == "<|think|>" {
      k_think = i
    }
  }
  let leaf_idx = b.chars.length() + k_think
  let tv = @lm.factor_token_vec(fe, th)
  for k in 0..<d {
    assert_true(
      (tv[k] - fe.leaf[leaf_idx * d + k]).abs() < 1.0e-12,
      msg="leaf row",
    )
  }
}

///|
test "T-lm-fac-4 可重現：同種子同葉表；異種子不同" {
  let (norm, _) = @lm.normalizeText(fixture_text())
  let pieces = @lm.preTokenize(norm)
  let b = @lm.bpe_train(pieces, 20)
  let a1 = @lm.factor_emb_new(b, 4, 42L)
  let a2 = @lm.factor_emb_new(b, 4, 42L)
  let a3 = @lm.factor_emb_new(b, 4, 43L)
  assert_eq(a1.leaf, a2.leaf)
  assert_true(a1.leaf != a3.leaf, msg="different seed differs")
}

///|
fn fixture_text() -> String {
  "the cat sat on the mat. the dog ran to the park. Tom and Ann went to school. <|think|> ok </think>"
}
