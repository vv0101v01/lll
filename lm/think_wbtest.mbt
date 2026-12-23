///|
test "T-lm-think 回歸：思考段混合權重用精確 ln（稀有 token 不失真）" {
  let cnt = [[100000.0, 1.0, 1.0, 1.0], [1.0, 1.0, 1.0, 100000.0]]
  let e = @markov.Kernel::flat(rows=4, cols=2, [
    1.0, 0.0, 0.8, 0.2, 0.2, 0.8, 0.0, 1.0,
  ])
  let hd = head_new(cnt, [0.4, 0.3, 0.2, 0.1], e, 0.5, 0.01)
  let gate = @markov.Kernel::flat(rows=4, cols=2, [
    0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9,
  ])
  let dc = decoder_new(hd, gate, [0.5, 0.5], [1.0], 11UL)
  let t = thinker_new(dc, ThinkCfg())
  let (w, _) = think_mix_weights(t, [0, 1], [0.5, 0.5], 1.0)
  for o in 0..<4 {
    let want = 0.5 * @markov.at(hd.likes[0], 0, o) +
      0.5 * @markov.at(hd.likes[1], 0, o)
    assert_true(((w[o] - want) / want).abs() < 1.0e-12, msg="o=\{o}")
  }
}
