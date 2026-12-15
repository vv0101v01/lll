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
