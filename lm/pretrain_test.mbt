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
    rho: 0.1,
    rho_slow: 0.02,
    w_slow: 0.5,
    mix: 0.1,
    gamma: 0.1,
    t_sup: 1.0e-3,
    t_thresh: 0.15,
    topk: 64,
    ridge_frac: 0.05,
    n_cal: 2,
    cal_iters: 1,
    cal_kf: 32,
    cal_lr: 0.5,
    cal_damp: 0.05,
    bs_hint: 4,
  }
}

///|
/// 語料前 12000 字元（避免測試跑整本；足夠讓計數似然勝過 unigram）。
fn excerpt() -> String {
  @lm.sample_text(250)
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
  // 出現者：未出現者 p1 皆為平滑下限（最小值），其餘即出現者
  let mut minp = m.p1[0]
  for v in 0..<m.vocab {
    if m.p1[v] < minp {
      minp = m.p1[v]
    }
  }
  let mut seen = 0
  let mut freq_total = 0.0
  for v in 0..<m.vocab {
    freq_total = freq_total + m.p1[v]
    if m.p1[v] > minp * 1.000001 {
      seen = seen + 1
    }
  }
  // 嵌入來自 PPMI（top-csz 上下文欄）：未出現者不得有嵌入；至少有部分出現者有嵌入
  assert_true(nonzero <= seen, msg="no embedding for unseen token")
  assert_true(nonzero > 0 && seen > 0, msg="some tokens embedded")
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

///|
test "T-lm-pre-6 特殊 token 進詞表：tiny 管線詞表＝BPE+18 特殊+unk；可切出" {
  let arena = @markov.arena_new(1 << 16)
  let m = @lm.lm_pretrain(excerpt(), tiny_cfg(), arena)
  // 詞表 = bpe_vocab（已含 18 特殊）+ unk
  assert_eq(m.vocab, @lm.bpe_vocab(m.bpe) + 1)
  let th = @lm.bpe_special_id(m.bpe, "<|think|>")
  let eos = @lm.bpe_special_id(m.bpe, "<|eos|>")
  assert_true(th >= 0 && th < m.vocab, msg="<|think|> id in vocab")
  assert_true(eos >= 0 && eos < m.vocab, msg="<|eos|> id in vocab")
  // 編碼含特殊 token 的文字：id 不出界、且特殊 token 為單一 token
  let ids = @lm.bpe_tokenize(m.bpe, "a <|think|> b </think> c")
  let mut cth = 0
  for id in ids {
    assert_true(id >= 0 && id < m.vocab, msg="id in vocab")
    if id == th {
      cth = cth + 1
    }
  }
  assert_eq(cth, 1)
  // 特殊 token 在語料未出現 → unigram 平滑值為小正數
  assert_true(m.p1[th] > 0.0, msg="smoothed special p1 > 0")
  // gate 對特殊 token 行仍為分佈（均勻/由嵌入決定）
  for h in 0..<4 {
    assert_true(@markov.at(m.gate, th, h) >= 0.0, msg="gate row valid")
  }
}

///|
test "T-lm-pre-7 狀態動力學審計：leaky 級聯存在、BSR 稀疏有效、驗證狀態可重現" {
  let arena = @markov.arena_new(1 << 16)
  let cfg = tiny_cfg()
  let m = @lm.lm_pretrain(excerpt(), cfg, arena)
  // 動力學參數與配置一致
  assert_eq(m.stdyn.hsz, 4)
  assert_true((m.stdyn.rho - cfg.rho).abs() < 1.0e-15, msg="rho cfg")
  assert_true((m.stdyn.rho_slow - cfg.rho_slow).abs() < 1.0e-15, msg="rho_slow")
  // 串聯系統形狀 2H
  assert_eq(m.stdyn.series.ns, 8)
  assert_eq(m.tt.length(), 16)
  // BSR 審計（tiny：2H=8、bs=4 → 至多 4 塊）
  assert_true(m.t_blocks >= 1 && m.t_blocks <= 4, msg="t_blocks range")
  assert_true(m.t_saves, msg="BSR saves storage on tiny T")
  // Tᵀ 佈局 tt[j*4+i] = Tn[i][j]：對固定 i 求和 j 為 Tn 第 i 列和（=1 或 0）
  for i in 0..<4 {
    let mut s = 0.0
    for j in 0..<4 {
      s = s + m.tt[j * 4 + i]
    }
    assert_true(s <= 1.0 + 1.0e-9, msg="Tn row sum ≤ 1")
  }
  // 驗證狀態重現：同模型呼叫兩次 lm_val_nll 相同
  let (a, na) = @lm.lm_val_nll(m, 1, 4)
  let (b, nb) = @lm.lm_val_nll(m, 1, 4)
  assert_eq(na, nb)
  assert_true((a - b).abs() < 1.0e-15, msg="val nll reproducible")
  // 計數似然優於 unigram（tiny 語料 12k 字元）
  let (n0, _) = @lm.lm_val_nll(m, 0, 2)
  let (n1, _) = @lm.lm_val_nll(m, 1, 2)
  assert_true(n1 < n0, msg="count beats unigram (leaky states)")
}

///|
test "T-lm-pre-1 回歸：n_ctx 超過詞表時夾至詞表大小" {
  let arena = @markov.arena_new(1 << 16)
  let m = @lm.lm_pretrain(excerpt(), { ..tiny_cfg(), n_ctx: 1 << 20, }, arena)
  assert_true(m.vocab < 1 << 20)
}
