// ⑪ 增量 BPE（T-lm-bpebig-1..3）

///|
/// 小語料片段（與 pretrain_test 的 excerpt 同源，取較小量以快測）。
fn big_excerpt() -> String {
  let cs = @lm.fixture_corpus().to_array()
  let n = if cs.length() > 4000 { 4000 } else { cs.length() }
  String::from_array(cs[:n])
}

///|
test "T-lm-bpebig-1 與 v4 bpe_train 等價：同語料、同 merges 數 → merges 相同" {
  let s = big_excerpt()
  let (norm, _) = @lm.normalizeText(s)
  let pieces = @lm.preTokenize(norm)
  let m_v4 = @lm.bpe_train(pieces, 64)
  let (wf, total) = @lm.bpe_word_freq(s)
  assert_true(total == pieces.length(), msg="piece count equals preTokenize")
  let m_new = @lm.bpe_train_freq(wf, 64)
  assert_eq(m_new.merges.length(), m_v4.merges.length())
  for i in 0..<m_new.merges.length() {
    assert_eq(m_new.merges[i].0, m_v4.merges[i].0)
    assert_eq(m_new.merges[i].1, m_v4.merges[i].1)
    assert_eq(m_new.scores[i], m_v4.scores[i])
  }
  assert_eq(m_new.chars.length(), m_v4.chars.length())
  // 分詞一致（取樣數 piece）
  for p in pieces[:50] {
    let a = @lm.bpe_encode_piece(m_new, p)
    let b = @lm.bpe_encode_piece(m_v4, p)
    assert_eq(a.length(), b.length())
    for j in 0..<a.length() {
      assert_eq(a[j], b[j])
    }
  }
}

///|
test "T-lm-bpebig-2 串流頻次 = preTokenize 計數（piece 總數一致）" {
  let s = big_excerpt()
  let (norm, _) = @lm.normalizeText(s)
  let pieces = @lm.preTokenize(norm)
  let (wf, total) = @lm.bpe_word_freq(s)
  assert_eq(total, pieces.length())
  // 逐 piece 比對頻次（抽樣 100 個）
  let mut checked = 0
  for i in 0..<pieces.length() {
    if i % (pieces.length() / 20 + 1) == 0 {
      let p = pieces[i]
      let mut cnt = 0
      for q in pieces {
        if q == p {
          cnt = cnt + 1
        }
      }
      let got = match wf.get(p) {
        Some(v) => v
        None => 0
      }
      assert_eq(got, cnt)
      checked = checked + 1
    }
  }
  assert_true(checked > 0, msg="sampled pieces checked")
}

///|
test "T-lm-bpebig-3 8192 配置：n_merges=8192 在小語料截斷；roundtrip 可逆" {
  let s = big_excerpt()
  let (wf, _) = @lm.bpe_word_freq(s)
  let m = @lm.bpe_train_freq(wf, 8192)
  assert_true(m.merges.length() > 64, msg="many merges on 4k chars")
  assert_true(m.merges.length() <= 8192, msg="≤ 8192 merges")
  // 詞表佈局：chars + merges + 5 specials
  assert_eq(
    @lm.bpe_vocab(m),
    m.chars.length() + m.merges.length() + @lm.special_tokens().length(),
  )
  // 每個合併子詞可展開，token_string 串接 = 編碼前 piece
  let (norm, _) = @lm.normalizeText("alice was beginning to get very tired")
  let pieces = @lm.preTokenize(norm)
  for p in pieces {
    let ids = @lm.bpe_encode_piece(m, p)
    let sb = StringBuilder()
    for id in ids {
      sb.write_string(@lm.bpe_token_string(m, id))
    }
    assert_eq(sb.to_string(), p)
  }
  // rank 表單調：rank_of 與 merges 對齊（第 r 個 merge 的 key 查回 r）
  for r in [0, 1, 10, m.merges.length() - 1] {
    let k = @lm.pair_key_pub(m.merges[r].0, m.merges[r].1)
    match m.rank_of.get(k) {
      Some(v) => assert_eq(v, r)
      None => assert_true(false, msg="rank_of missing")
    }
  }
}
