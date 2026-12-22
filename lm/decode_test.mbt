// ⑥ 解碼器（T-lm-dec-1..5）

///|
/// 小型解碼器 fixture：toy_head 的 H=2、V=4 模型，gate 對稱。
fn toy_decoder() -> @lm.Decoder {
  let hd = toy_head()
  let gate = @markov.mk_flat(4, 2, [0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9])
  let mu0 = [0.5, 0.5]
  let temps = [0.9, 1.0, 1.1]
  @lm.decoder_new(hd, gate, mu0, temps, 42UL)
}

///|
test "T-lm-dec-1 建構：Fep 形狀正確、溫度核為隨機矩陣" {
  let dc = toy_decoder()
  assert_eq(dc.fep.s, 2)
  assert_eq(dc.fep.o, 4)
  assert_eq(dc.fep.na, 3)
  for a in 0..<3 {
    assert_true(
      @markov.is_stochastic(dc.fep.likes[a]),
      msg="likes temp stochastic",
    )
  }
  assert_true(@markov.is_stochastic(dc.fep.pref), msg="pref stochastic")
  assert_true(@markov.is_stochastic(dc.fep.mu), msg="mu stochastic")
}

///|
test "T-lm-dec-2 一致性：c1 隨機、c2 塌縮殘差、c3 分解殘差皆≈0" {
  let dc = toy_decoder()
  let (c1, c2, c3, _c4) = @lm.decoder_consistency(dc, [0.5, 0.5])
  assert_true(c1, msg="Q stochastic")
  assert_true(c2 < 1.0e-9, msg="collapse residual")
  assert_true(c3 < 1.0e-9, msg="decomp residual")
  // 不同狀態分佈下仍成立
  let (c1b, c2b, c3b, _) = @lm.decoder_consistency(dc, [0.9, 0.1])
  assert_true(c1b, msg="c1 skewed")
  assert_true(c2b < 1.0e-9, msg="c2 skewed")
  assert_true(c3b < 1.0e-9, msg="c3 skewed")
}

///|
test "T-lm-dec-3 Monte Carlo 自檢：經驗驚奇度均值與 e_gfe 相符（z ≤ 5σ）" {
  let dc = toy_decoder()
  let (_c1, _c2, _c3, c4) = @lm.decoder_consistency(dc, [0.6, 0.4])
  assert_true(c4 < 5.0, msg="MC z-score bound")
}

///|
test "T-lm-dec-4 生成：token 在範圍、動作在範圍、平均 G 與驚奇度一致" {
  let dc = toy_decoder()
  let (toks, acts, gmean, c2max, surp) = @lm.decoder_generate(dc, 0, 40)
  assert_eq(toks.length(), 40)
  assert_eq(acts.length(), 40)
  for t in toks {
    assert_true(t >= 0 && t < 4, msg="token in vocab")
  }
  for a in acts {
    assert_true(a >= 0 && a < 3, msg="action in range")
  }
  assert_true(c2max < 1.0e-9, msg="collapse residual during generation")
  // G 塌縮為 H(Q)；經驗平均驚奇度應接近平均 G（40 步，允許 1.0 nats）
  assert_true((gmean - surp).abs() < 1.0, msg="G vs empirical surprisal")
  assert_true(gmean > 0.0, msg="G positive")
}

///|
test "T-lm-dec-5 確定性：同種子同序列；不同種子有差異" {
  let dc1 = toy_decoder()
  let (t1, _a1, _g1, _c1, _s1) = @lm.decoder_generate(dc1, 0, 30)
  let dc2 = toy_decoder()
  let (t2, _a2, _g2, _c2, _s2) = @lm.decoder_generate(dc2, 0, 30)
  for i in 0..<30 {
    assert_eq(t1[i], t2[i])
  }
  let dcb = {
    let hd = toy_head()
    let gate = @markov.mk_flat(4, 2, [0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9])
    @lm.decoder_new(hd, gate, [0.5, 0.5], [0.9, 1.0, 1.1], 43UL)
  }
  let (t3, _a3, _g3, _c3, _s3) = @lm.decoder_generate(dcb, 0, 30)
  let mut diff = 0
  for i in 0..<30 {
    if t1[i] != t3[i] {
      diff = diff + 1
    }
  }
  assert_true(diff > 0, msg="different seed differs")
}

///|
test "T-lm-dec-6 sheaf 視窗：週期殘差 1.0/0.5/0；懲罰降低重複率" {
  let dc = toy_decoder()
  // 空視窗與短視窗：殘差 0
  @lm.decoder_reset(dc)
  assert_eq(@lm.decoder_window_residual(dc), 0.0)
  // 週期 1（連續相同 token）→ 1.0
  for _ in 0..<5 {
    @lm.decoder_ring_push(dc, 2)
  }
  assert_eq(@lm.decoder_window_residual(dc), 1.0)
  // 週期 2（ABAB…）→ 0.5
  @lm.decoder_reset(dc)
  for i in 0..<6 {
    @lm.decoder_ring_push(dc, if i % 2 == 0 { 1 } else { 3 })
  }
  assert_eq(@lm.decoder_window_residual(dc), 0.5)
  // 非週期序列 → 0
  @lm.decoder_reset(dc)
  let seq = [0, 1, 3, 0, 2, 1, 1, 0]
  for t in seq {
    @lm.decoder_ring_push(dc, t)
  }
  assert_eq(@lm.decoder_window_residual(dc), 0.0)
  // 候選懲罰：立即重複 < 1；正常候選 = 1
  @lm.decoder_reset(dc)
  @lm.decoder_ring_push(dc, 2)
  assert_true(
    @lm.decoder_candidate_penalty(dc, 2) < 1.0,
    msg="repeat penalized",
  )
  assert_eq(@lm.decoder_candidate_penalty(dc, 0), 1.0)
  // 三連相同：更重懲罰
  @lm.decoder_ring_push(dc, 2)
  let p2 = @lm.decoder_candidate_penalty(dc, 2)
  assert_true(p2 < 0.25, msg="triple repeat penalized more")
  // 生成時懲罰計數運作（重複洪泛模型下 penalties ≥ 0 且序列仍合法）
  let (toks, _a, _g, _c2, _s) = @lm.decoder_generate(dc, 0, 30)
  assert_eq(toks.length(), 30)
  assert_true(dc.penalties >= 0, msg="penalty counter")
}

///|
test "T-lm-dec-7 leaky 狀態：連續 token 的 μ 不同（有記憶）；reset 重現" {
  let dc = toy_decoder()
  @lm.decoder_reset(dc)
  // 先吃 token 3（gate 偏狀態 1），再吃 token 2（gate 偏狀態 0）：
  // leaky 狀態帶著前文記憶 → μ 與「新鮮重置後直接吃 token 2」不同
  let m1 = @lm.decoder_state_mu(dc, 3)
  let m2 = @lm.decoder_state_mu(dc, 2)
  let dc2 = toy_decoder()
  @lm.decoder_reset(dc2)
  let m2_fresh = @lm.decoder_state_mu(dc2, 2)
  let mut diff = 0.0
  for h in 0..<2 {
    diff = diff + (m2[h] - m2_fresh[h]).abs()
  }
  assert_true(diff > 1.0e-6, msg="leaky memory changes mu")
  let _ = m1
  // 歸一
  let mut s = 0.0
  for h in 0..<2 {
    s = s + m2[h]
  }
  assert_true((s - 1.0).abs() < 1.0e-12, msg="mu sums to 1")
  // reset 後重現同序列（決定性）：重放 [3, 2] 得相同 μ
  @lm.decoder_reset(dc)
  let m1b = @lm.decoder_state_mu(dc, 3)
  let m2b = @lm.decoder_state_mu(dc, 2)
  for h in 0..<2 {
    assert_true((m1[h] - m1b[h]).abs() < 1.0e-15, msg="reset m1")
    assert_true((m2[h] - m2b[h]).abs() < 1.0e-15, msg="reset m2")
  }
}

///|
test "T-lm-dec 回歸：trigram 懲罰含最近一次重疊出現（週期 2）" {
  let dc = toy_decoder()
  for t in [0, 1, 0, 1] {
    @lm.decoder_ring_push(dc, t)
  }
  // 候選 0：bigram (1,0) 與 trigram (0,1,0) 皆已出現
  assert_eq(@lm.decoder_candidate_penalty(dc, 0), 0.5 * 0.25)
}

///|
test "T-lm-dec 回歸：n = 0 之生成回傳零均值（非 NaN）" {
  let (toks, _, g, _, s) = @lm.decoder_generate(toy_decoder(), 0, 0)
  assert_eq(toks.length(), 0)
  assert_eq(g, 0.0)
  assert_eq(s, 0.0)
}
