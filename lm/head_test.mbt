// ⑤ 輸出投影層（T-lm-head-1..3）

///|
/// 小合成模型：H=2 狀態、V=4 輸出、d=2 嵌入。
fn toy_head() -> @lm.Head {
  let cnt = [[10.0, 5.0, 2.0, 0.5], [0.5, 2.0, 5.0, 10.0]]
  let p1 = [0.4, 0.3, 0.2, 0.1]
  let e = @markov.mk_flat(4, 2, [1.0, 0.0, 0.8, 0.2, 0.2, 0.8, 0.0, 1.0])
  @lm.head_new(cnt, p1, e, 0.5, 0.01)
}

///|
test "T-lm-head-1 似然核：每列為機率分佈（列隨機）；log_p1 一致" {
  let hd = toy_head()
  assert_eq(hd.hsz, 2)
  assert_eq(hd.vocab, 4)
  assert_eq(hd.d, 2)
  for h in 0..<2 {
    assert_true(@markov.is_stochastic(hd.likes[h]), msg="likes stochastic")
    assert_true(@markov.is_stochastic(hd.likes_proj[h]), msg="proj stochastic")
  }
  // log_p1 = ln p1
  for o in 0..<4 {
    assert_true(
      (hd.log_p1[o] - @math.ln([0.4, 0.3, 0.2, 0.1][o])).abs() < 1.0e-12,
      msg="log_p1",
    )
  }
  // 計數似然方向：狀態 0 偏好輸出 0、狀態 1 偏好輸出 3
  assert_true(
    @markov.at(hd.likes[0], 0, 0) > @markov.at(hd.likes[0], 0, 3),
    msg="state0 prefers 0",
  )
  assert_true(
    @markov.at(hd.likes[1], 0, 3) > @markov.at(hd.likes[1], 0, 0),
    msg="state1 prefers 3",
  )
}

///|
test "T-lm-head-2 投影擬合忠實度：投影似然接近計數似然" {
  let hd = toy_head()
  let fid = @lm.head_proj_fidelity(hd)
  assert_true(fid < 0.1, msg="proj fidelity small (toy d=2)")
  // 投影排序保序：狀態 0 的最高機率輸出仍為 0
  let mut best0 = 0
  let mut bv0 = -1.0
  for o in 0..<4 {
    let v = @markov.at(hd.likes_proj[0], 0, o)
    if v > bv0 {
      bv0 = v
      best0 = o
    }
  }
  assert_eq(best0, 0)
}

///|
test "T-lm-head-3 對數機率／驚奇度：e_logtab 在誤差界內、surprisal = −ln P" {
  let hd = toy_head()
  let bound = @fep.logtab_error_bound(hd.logtab)
  for h in 0..<2 {
    for o in 0..<4 {
      let exact = @lm.head_logprob(hd, h, o)
      let approx = @lm.head_logprob_tab(hd, h, o)
      assert_true(
        (exact - approx).abs() <= bound + 1.0e-12,
        msg="logtab error bound",
      )
      let surp = @lm.head_surprisal(hd, h, o)
      assert_true((surp + exact).abs() < 1.0e-12, msg="surprisal = -ln P")
    }
  }
  // 混合預測：head_mix 為機率分佈（mu = [0.6, 0.4]）
  let mix = @lm.head_mix(hd, [0.6, 0.4], false)
  let mut z = 0.0
  for o in 0..<4 {
    assert_true(mix[o] >= 0.0, msg="nonneg")
    z = z + mix[o]
  }
  assert_true((z - 1.0).abs() < 1.0e-12, msg="mix sums to 1")
  let mixp = @lm.head_mix(hd, [0.6, 0.4], true)
  let mut zp = 0.0
  for o in 0..<4 {
    zp = zp + mixp[o]
  }
  assert_true((zp - 1.0).abs() < 1.0e-12, msg="proj mix sums to 1")
}
