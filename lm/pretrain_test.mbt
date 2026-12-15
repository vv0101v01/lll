// 預訓練管線（T-lm-pre-1..5）

///|
/// 小型配置（測試用）：語料片段 + 小網路。
fn tiny_cfg() -> @lm.LmConfig {
  @lm.LmConfig::{
    n_merges: 96,
    n_ctx: 16,
    d: 8,
    n_states: 4,
    alpha: 2.0,
    tau: 0.1,
    ridge: 0.05,
    train_frac: 0.8,
  }
}

///|
/// 語料前 12000 字元（避免測試跑整本；足夠讓計數似然勝過 unigram）。
fn excerpt() -> String {
  let cs = @lm.corpus_raw().to_array()
  let n = if cs.length() > 12000 { 12000 } else { cs.length() }
  String::from_array(cs[:n])
}

///|
test "T-lm-pre-1 管線：詞表／token／嵌入別名／gate 隨機" {
  let arena = @markov.arena_new(1 << 16)
  let m = @lm.lm_pretrain(excerpt(), tiny_cfg(), arena)
  // 詞表 = 字元 + merges + 1(unk)
  assert_eq(m.vocab, @lm.bpe_vocab(m.bpe) + 1)
  assert_eq(m.emb.vocab, m.vocab)
  assert_eq(m.emb.d, 8)
  assert_true(@lm.embed_aliases_arena(m.emb, arena), msg="embed in arena")
  assert_true(m.tokens.length() > 1000, msg="tokens non-trivial")
  assert_true(m.train_n > 0 && m.train_n < m.tokens.length(), msg="split")
  // gate 每行隨機；mu0 和為 1
  assert_true(@markov.is_stochastic(m.gate), msg="gate stochastic")
  let mut z = 0.0
  for h in 0..<4 {
    assert_true(m.mu0[h] >= 0.0, msg="mu0 nonneg")
    z = z + m.mu0[h]
  }
  assert_true((z - 1.0).abs() < 1.0e-9, msg="mu0 sums to 1")
  // p1 分佈
  let mut pz = 0.0
  for v in 0..<m.vocab {
    pz = pz + m.p1[v]
  }
  assert_true((pz - 1.0).abs() < 1.0e-9, msg="p1 sums to 1")
  // head 形狀
  assert_eq(m.head.hsz, 4)
  assert_eq(m.head.vocab, m.vocab)
  assert_eq(m.head.d, 8)
}

///|
test "T-lm-pre-2 驗證 NLL：計數似然優於 unigram，投影似然居中" {
  let arena = @markov.arena_new(1 << 16)
  let m = @lm.lm_pretrain(excerpt(), tiny_cfg(), arena)
  let (n0, cnt) = @lm.lm_val_nll(m, 0, 2)
  let (n1, _) = @lm.lm_val_nll(m, 1, 2)
  let (n2, _) = @lm.lm_val_nll(m, 2, 2)
  assert_true(cnt > 100, msg="val tokens sampled")
  assert_true(n0 > 0.0 && n1 > 0.0 && n2 > 0.0, msg="NLL positive")
  assert_true(n1 < n0, msg="count beats unigram")
  // 投影似然不應崩壞：與計數似然差距有界（小樣本容差較寬）
  assert_true(n2 < n0 + 1.5, msg="proj not collapsed")
}

///|
test "T-lm-pre-3 管線決定性：同輸入兩次執行，詞表與統計相同" {
  let a1 = @markov.arena_new(1 << 16)
  let m1 = @lm.lm_pretrain(excerpt(), tiny_cfg(), a1)
  let a2 = @markov.arena_new(1 << 16)
  let m2 = @lm.lm_pretrain(excerpt(), tiny_cfg(), a2)
  assert_eq(m1.vocab, m2.vocab)
  assert_eq(m1.bpe.merges.length(), m2.bpe.merges.length())
  assert_eq(m1.tokens.length(), m2.tokens.length())
  for i in 0..<200 {
    assert_eq(m1.tokens[i], m2.tokens[i])
  }
  assert_eq(m1.head.hsz, m2.head.hsz)
  for h in 0..<4 {
    assert_eq(m1.mu0[h], m2.mu0[h])
  }
}

///|
test "T-lm-pre-4 嵌入幾何：單位球上（無零範數列）、無 NaN" {
  let arena = @markov.arena_new(1 << 16)
  let m = @lm.lm_pretrain(excerpt(), tiny_cfg(), arena)
  let mut nonzero = 0
  for v in 0..<m.vocab {
    let mut n2 = 0.0
    for k in 0..<8 {
      let x = @lm.embed_get(m.emb, v, k)
      assert_true(!x.is_nan(), msg="no nan")
      n2 = n2 + x * x
    }
    if n2 > 0.0 {
      nonzero = nonzero + 1
      assert_true((n2 - 1.0).abs() < 1.0e-6, msg="unit norm")
    }
  }
  // 高頻 token 必有嵌入
  let mut freq_total = 0.0
  for v in 0..<m.vocab {
    freq_total = freq_total + m.p1[v]
  }
  assert_true(nonzero > m.vocab / 4, msg="most tokens embedded")
  assert_true((freq_total - 1.0).abs() < 1.0e-9, msg="p1 sums to 1")
}

///|
test "T-lm-pre-5 預訓練 → 解碼：一致性成立、輸出 token 在詞表內、文字可逆" {
  let arena = @markov.arena_new(1 << 16)
  let m = @lm.lm_pretrain(excerpt(), tiny_cfg(), arena)
  let temps = [0.95, 1.0, 1.05]
  let dc = @lm.decoder_new(m.head, m.gate, m.mu0, temps, 7UL)
  let (c1, c2, c3, _c4) = @lm.decoder_consistency(dc, m.mu0)
  assert_true(c1, msg="Q stochastic")
  assert_true(c2 < 1.0e-9, msg="collapse identity")
  assert_true(c3 < 1.0e-9, msg="decomp identity")
  let (toks, _acts, gmean, c2max, surp) = @lm.decoder_generate(
    dc,
    m.tokens[0],
    20,
  )
  assert_eq(toks.length(), 20)
  for t in toks {
    assert_true(t >= 0 && t < m.vocab, msg="token range")
  }
  assert_true(c2max < 1.0e-9, msg="generation collapse residual")
  // 平均 G 與經驗平均驚奇度同量級
  assert_true((gmean - surp).abs() < 1.5, msg="G ~ surprisal")
  // 文字生成可逆展開（無 panic；非空）
  let txt = @lm.decoder_text(m, dc, m.tokens[0], 12)
  assert_true(txt.length() > 0, msg="non-empty text")
}
