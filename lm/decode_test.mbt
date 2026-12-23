// ⑥ 解碼器（T-lm-dec-1..5）

///|
/// 小型解碼器 fixture：toy_head 的 H=2、V=4 模型，gate 對稱。
fn toy_decoder() -> @lm.Decoder {
  let hd = toy_head()
  let gate = @markov.Kernel::flat(rows=4, cols=2, [
    0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9,
  ])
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
test "T-lm-dec-3 Monte Carlo 自檢：經驗驚奇度均值與 g_expect 相符（z ≤ 5σ）" {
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
    let gate = @markov.Kernel::flat(rows=4, cols=2, [
      0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9,
    ])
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

///|
/// 暖啟動的 2 狀態 Ssm5（走 5 步使快慢狀態非零）。
fn toy_warm_ssm() -> @lm.Ssm5 {
  let gc = @lm.GateCfg()
  let s = @lm.ssm5_new(
    2,
    2,
    gc,
    0.1,
    0.4,
    0.2,
    0.3,
    [0.7, 0.3, 0.3, 0.7],
    2,
    None,
  )
  for _ in 0..<5 {
    let _ = @lm.ssm5_step(s, [0.0, 1.0], 4.0)
  }
  s
}

///|
/// 由 head 與 μ 算驚奇度後，令 ssm 以 gate(tok) 走一步。
fn toy_ssm_expect(
  dc : @lm.Decoder,
  ssm : @lm.Ssm5,
  hd : @lm.Head,
  mu : Array[Double],
  tok : Int32,
) -> Array[Double] {
  let p = mu[0] * @markov.at(hd.likes[0], 0, tok) +
    mu[1] * @markov.at(hd.likes[1], 0, tok)
  @lm.ssm5_step(ssm, @lm.decoder_gate_vec(dc, tok), -@math.ln(p))
}

///|
test "T-lm-dec 回歸：reset 回到建構時的 SSM 狀態（保留暖啟動）" {
  let hd = toy_head()
  let gate = @markov.Kernel::flat(rows=4, cols=2, [
    0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9,
  ])
  let warm = toy_warm_ssm()
  let ref_ssm = @lm.ssm5_clone(warm)
  let dc = @lm.decoder_new_ssm(hd, gate, [0.5, 0.5], [1.0], 1UL, warm, 0, 0)
  // 走兩步改變狀態，reset 須回到建構時（而非清零）
  let _ = @lm.decoder_state_mu(dc, 0)
  let _ = @lm.decoder_state_mu(dc, 1)
  @lm.decoder_reset(dc)
  let got = @lm.decoder_state_mu(dc, 2)
  let want = toy_ssm_expect(dc, ref_ssm, hd, [0.5, 0.5], 2)
  for h in 0..<2 {
    assert_true((got[h] - want[h]).abs() < 1.0e-12, msg="warm state kept")
  }
}

///|
test "T-lm-dec 回歸：門控驚奇度用 surp_head（訓練時的教師頭）" {
  let hd = toy_head()
  // 教師頭：計數反向（狀態 0 偏好輸出 3）
  let teacher = @lm.head_new(
    [[0.5, 2.0, 5.0, 10.0], [10.0, 5.0, 2.0, 0.5]],
    [0.4, 0.3, 0.2, 0.1],
    @markov.Kernel::flat(rows=4, cols=2, [
      1.0, 0.0, 0.8, 0.2, 0.2, 0.8, 0.0, 1.0,
    ]),
    0.5,
    0.01,
  )
  let gate = @markov.Kernel::flat(rows=4, cols=2, [
    0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9,
  ])
  let mu0 = [0.9, 0.1]
  let warm = toy_warm_ssm()
  let ref_teacher = @lm.ssm5_clone(warm)
  let ref_self = @lm.ssm5_clone(warm)
  let dc = @lm.decoder_new_ssm(
    hd,
    gate,
    mu0,
    [1.0],
    1UL,
    warm,
    0,
    0,
    surp_head=teacher,
  )
  let got = @lm.decoder_state_mu(dc, 0)
  let want = toy_ssm_expect(dc, ref_teacher, teacher, mu0, 0)
  let other = toy_ssm_expect(dc, ref_self, hd, mu0, 0)
  for h in 0..<2 {
    assert_true((got[h] - want[h]).abs() < 1.0e-12, msg="teacher surprisal")
  }
  // 測試本身須能區分兩種頭
  assert_true((want[0] - other[0]).abs() > 1.0e-6, msg="heads distinguishable")
}

///|
/// T-lkri-2（應用級）：引用白名單硬過濾——過濾器單元契約＋
/// 真實 decode loop（lm5 解碼器啟用白名單）端到端：禁區 token 零取樣、
/// 文法重放逐步合法、過濾器在 ∅ 態確實綁定（排除 unk＋靜態閘＋動態閘）。
test "T-lkri-2 引用白名單硬過濾（過濾器契約＋真實 decode loop）" {
  // (1) 過濾器單元契約：非 W_t 全 0、W_t 內歸一、退化均勻、空名單全 0
  let w = [0.4, 0.3, 0.2, 0.05, 0.05]
  let wl = [false, true, false, true, true]
  let out = @lm.whitelist_filter(w, wl)
  assert_true(out[0] == 0.0 && out[2] == 0.0, msg="非 W_t 全 0")
  assert_true(
    (out[1] - 0.75).abs() <= 1.0e-12 && (out[3] - 0.125).abs() <= 1.0e-12,
    msg="W_t 內歸一",
  )
  let z = @lm.whitelist_filter([0.0, 0.0, 0.0, 0.0, 0.0], wl)
  assert_true((z[1] - 1.0 / 3.0).abs() <= 1.0e-12, msg="退化→均勻")
  let e = @lm.whitelist_filter(w, [false, false, false, false, false])
  let mut es = 0.0
  for x in e {
    es = es + x
  }
  assert_true(es == 0.0, msg="空名單→全 0")

  // (2) 真實管線：lm5 模型 → 真實解碼器 → 白名單 → 生成
  let arena = @markov.Arena(1 << 16)
  let m = @lm.lm5_pretrain(@lm.sample_text(60), tiny5_cfg(), arena)
  let temps = [0.9, 0.95, 1.0, 1.1, 1.25]
  let dc = @lm.decoder_new_ssm(
    m.head,
    m.gate,
    m.mu0,
    temps,
    42UL,
    @lm.ssm5_clone(m.ssm_start),
    16,
    64,
    surp_head=m.head1,
  )
  @lm.decoder_enable_whitelist(dc, m.bpe)
  let sb0 = m.bpe.chars.length() + m.bpe.merges.length()
  let spec = m.bpe.specials
  let unk = sb0 + spec.length()

  // 綁定證據：∅ 態白名單確實排除 unk、靜態閘、動態非法（過濾器真生效）
  let wl0 = @lm.decoder_whitelist(dc)
  assert_true(!wl0[unk], msg="unk 不在 W_t")
  let mut false_cnt = 0
  for i in 0..<wl0.length() {
    if !wl0[i] {
      false_cnt = false_cnt + 1
    }
  }
  assert_true(false_cnt >= 6, msg="∅ 態排除 ≥6（靜態閘）")
  let g0 = @lm.grammar_new()
  let mut dyn_bad = -1
  for i in 0..<spec.length() {
    if @lm.grammar_step(g0, 0, spec[i]) < 0 {
      dyn_bad = i
    }
  }
  assert_true(
    dyn_bad >= 0,
    msg="∅ 態存在非法特殊（動態閘對象）",
  )
  assert_true(!wl0[sb0 + dyn_bad], msg="動態閘生效")

  let (toks, _acts, _g, _c2, _s) = @lm.decoder_generate(dc, m.tokens[0], 80)
  // 禁區：靜態閘／unk 不可被取樣
  let banned = Array::make(spec.length(), false)
  for i in 0..<spec.length() {
    let s = spec[i]
    if s == "<|pad|>" ||
      s == "<|bos|>" ||
      s == "<|sep|>" ||
      s == "<|system|>" ||
      s == "<|information|>" ||
      s == "<|tool_result|>" {
      banned[i] = true
    }
  }
  for t in toks {
    if t >= sb0 && t < sb0 + spec.length() {
      assert_true(!banned[t - sb0], msg="禁區 token 被取樣")
    } else if t == unk {
      assert_true(false, msg="unk 被取樣")
    }
  }
  // 文法重放：每步合法且終態 = dc.gstate（取樣全程一致）
  let g = @lm.grammar_new()
  let mut st = 0
  for t in toks {
    if t >= sb0 && t < sb0 + spec.length() {
      st = @lm.grammar_step(g, st, spec[t - sb0])
      assert_true(st >= 0, msg="文法重放逐步合法")
    }
  }
  assert_true(st == dc.gstate, msg="重放終態 = 解碼器 gstate")

  // ModelActionMask 疊層（§6.2）：與 W_t 分層、可獨立生效（mask-only）
  dc.set_filters(whitelist=false, mask=true)
  let wl_m = @lm.decoder_whitelist(dc)
  assert_true(!wl_m[unk], msg="mask 層排除 unk")
  assert_true(!wl_m[sb0 + 0], msg="mask 層排除靜態閘（system）")
  let (toks2, _a2, _g2, _c3, _s2) = @lm.decoder_generate(dc, m.tokens[0], 40)
  for t in toks2 {
    if t >= sb0 && t < sb0 + spec.length() {
      assert_true(!banned[t - sb0], msg="mask 層禁區零取樣")
    } else if t == unk {
      assert_true(false, msg="mask 層 unk 零取樣")
    }
  }
  // 生產態：雙層疊加（mask ∧ W_t）仍過濾
  dc.set_filters(whitelist=true, mask=true)
  let wl_both = @lm.decoder_whitelist(dc)
  assert_true(!wl_both[unk], msg="雙層疊加仍排除 unk")
}

///|
/// T-lkri-4（應用級）：一把尺政策——同一 g_expect 泛函跨狀態同量綱
/// （g_decomp：G ≡ E[C]−E[A]，全動作同一分解式）、生產 argmin 共享、
/// 可用性契約（排除最低→次低、全不可用→5、平手取小）。
test "T-lkri-4 一把尺政策（真實 g_expect 同泛函＋共享 argmin）" {
  let na = 3
  for tok in 0..<4 {
    // 每個狀態用新解碼器（decoder_state_mu 會推進狀態）
    let dc = toy_decoder()
    let mu = @lm.decoder_state_mu(dc, tok)
    let sl = @lm.build_slice_fep(dc, mu, dc.k_active, dc.k_tokens)
    let gs = Array::make(na, 0.0)
    for a in 0..<na {
      gs[a] = @fep.g_expect(sl.fep, a)
      // 同量綱證：G 與 E[C]−E[A] 同一期望公式（nats），全動作一把尺
      assert_true(
        @fep.g_decomp_residual(sl.fep, a) < 1.0e-8,
        msg="Ve+Vp/EC−EA 分解恆等（同量綱）",
      )
    }
    // 生產 argmin ≡ brute argmin（平手取小）
    let mut best = gs[0]
    let mut bi = 0
    for a in 1..<na {
      if gs[a] < best {
        best = gs[a]
        bi = a
      }
    }
    let av = Array::make(na, true)
    assert_true(@lm.one_scale_pick(gs, av) == bi, msg="共享 argmin ≡ brute")
    // 可用性契約：排除最低 → 次低
    let av2 = Array::make(na, true)
    av2[bi] = false
    let mut b2 = -1
    let mut bv = 0.0
    for a in 0..<na {
      if av2[a] {
        if b2 < 0 || gs[a] < bv {
          b2 = a
          bv = gs[a]
        }
      }
    }
    assert_true(@lm.one_scale_pick(gs, av2) == b2, msg="排除後取次低")
    let av0 = Array::make(na, false)
    assert_true(@lm.one_scale_pick(gs, av0) == 5, msg="全不可用→5")
  }
  let tie = [0.5, 0.5, 0.5]
  let avt = Array::make(3, true)
  assert_true(@lm.one_scale_pick(tie, avt) == 0, msg="平手取小")
}
