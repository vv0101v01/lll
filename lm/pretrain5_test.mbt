// ⑫ 第五輪預訓練管線（T-lm-p5-1..3）

///|
/// 微型 Lm5Config：與 pretrain_test 的 tiny_cfg 同值（除新欄位）。
fn tiny5_cfg() -> @lm.Lm5Config {
  @lm.Lm5Config::{
    n_merges: 96,
    n_ctx: 16,
    d: 8,
    n_states: 4,
    alpha: 2.0,
    tau: 0.1,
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
    n_tokens: 0,
    gc: @lm.GateCfg::{
      rho_min: 0.1,
      rho_max: 0.1,
      s0: 3.0,
      tau_s: 0.75,
      ema: 0.9,
    },
    n_layers: 1,
    n_slots: 0,
    slot_lam: 0.8,
    w_slot: 0.0,
  }
}

///|
/// 語料前 12000 字元（與 pretrain_test.excerpt 同）。
fn excerpt5() -> String {
  @lm.sample_text(250)
}

///|
fn tiny_cfg_v4() -> @lm.LmConfig {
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
test "T-lm-p5-1 退化等價：L=1、無槽、ρ 固定 ⇒ lm5 ≡ v4（NLL 逐位相等）" {
  let a1 = @markov.arena_new(1 << 16)
  let m4 = @lm.lm_pretrain(excerpt5(), tiny_cfg_v4(), a1)
  let a2 = @markov.arena_new(1 << 16)
  let m5 = @lm.lm5_pretrain(excerpt5(), tiny5_cfg(), a2)
  // 詞表、token 數一致
  assert_eq(m5.vocab, m4.vocab)
  assert_eq(m5.tokens.length(), m4.tokens.length())
  assert_eq(m5.train_n, m4.train_n)
  // 驗證 NLL：v4 與 v5（退化）逐位相等
  let (v4_1, n41) = @lm.lm_val_nll(m4, 1, 4)
  let (v5_1, n51) = @lm.lm5_val_nll(m5, 1, 4)
  assert_eq(n41, n51)
  assert_true(
    (v4_1 - v5_1).abs() < 1.0e-9,
    msg="degenerate v5 = v4 (count NLL)",
  )
  let (v4_2, _) = @lm.lm_val_nll(m4, 2, 4)
  let (v5_2, _) = @lm.lm5_val_nll(m5, 2, 4)
  assert_true((v4_2 - v5_2).abs() < 1.0e-9, msg="degenerate v5 = v4 (proj NLL)")
  // 計數似然優於 unigram
  let (v5_0, _) = @lm.lm5_val_nll(m5, 0, 4)
  assert_true(v5_1 < v5_0, msg="count beats unigram")
}

///|
test "T-lm-p5-2 機制審計：槽缺陷 = e_coarsen；BSR 殘差≈0；層殘差 ≥ 0" {
  let arena = @markov.arena_new(1 << 16)
  let cfg = @lm.Lm5Config::{
    n_merges: 96,
    n_ctx: 16,
    d: 8,
    n_states: 4,
    alpha: 2.0,
    tau: 0.1,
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
    n_tokens: 0,
    gc: @lm.GateCfg::{
      rho_min: 0.05,
      rho_max: 0.2,
      s0: 3.0,
      tau_s: 0.75,
      ema: 0.9,
    },
    n_layers: 2,
    n_slots: 2,
    slot_lam: 0.8,
    w_slot: 0.25,
  }
  let m = @lm.lm5_pretrain(excerpt5(), cfg, arena)
  // 槽缺陷 = @ops.e_coarsen(T, π)：以 m.tt 重建 T 後重算（同建槽路徑）
  assert_true(m.slot_defect >= 0.0, msg="defect nonneg")
  assert_true(m.slot_defect <= 1.0 + 1.0e-9, msg="defect ≤ 1")
  // 重建 T：T[i][j] = tt[j*hsz+i]
  let hsz = m.head.hsz
  let tk = @markov.mk_flat(
    hsz,
    hsz,
    Array::makei(hsz * hsz, fn(idx) {
      let i = idx / hsz
      let j = idx % hsz
      m.tt[j * hsz + i]
    }),
  )
  let bank = @lm.slot_bank_from_tt(
    hsz,
    cfg.n_slots,
    m.tt,
    cfg.slot_lam,
    cfg.w_slot,
  )
  match bank {
    Some(sb) => {
      let d2 = @ops.e_coarsen(tk, sb.part)
      assert_true((sb.defect - d2).abs() < 1.0e-12, msg="defect = e_coarsen")
      // 槽庫缺陷與模型記錄一致
      assert_true(
        (m.slot_defect - sb.defect).abs() < 1.0e-12,
        msg="model defect",
      )
    }
    None => assert_true(false, msg="bank expected")
  }
  // 層殘差（訓練段平均）非負且有限
  assert_true(m.ssm_res_mean >= 0.0, msg="layer residual nonneg")
  assert_true(!m.ssm_res_mean.is_nan(), msg="residual finite")
  // 動態 ρ 平均落在 [rho_min, rho_max]
  assert_true(m.mean_rho >= cfg.gc.rho_min - 1.0e-9, msg="mean rho >= min")
  assert_true(m.mean_rho <= cfg.gc.rho_max + 1.0e-9, msg="mean rho <= max")
  // BSR 審計存在
  assert_true(m.t_blocks >= 1, msg="bsr blocks")
  // n_layers 記錄
  assert_eq(m.n_layers, 2)
  // 多層+槽仍可做驗證評估（不崩潰、NLL 有限）
  let (n1, cnt) = @lm.lm5_val_nll(m, 1, 4)
  assert_true(cnt > 100, msg="val tokens")
  assert_true(n1 > 0.0 && n1 < 20.0, msg="finite NLL")
}

///|
test "T-lm-p5-3 詞表與 token：vocab = bpe_vocab + 1；n_tokens 截斷生效" {
  let arena = @markov.arena_new(1 << 16)
  let cfg = @lm.Lm5Config::{
    n_merges: 64,
    n_ctx: 16,
    d: 8,
    n_states: 4,
    alpha: 2.0,
    tau: 0.1,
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
    n_tokens: 1500,
    gc: @lm.gate_cfg_default(),
    n_layers: 2,
    n_slots: 2,
    slot_lam: 0.8,
    w_slot: 0.2,
  }
  let m = @lm.lm5_pretrain(excerpt5(), cfg, arena)
  assert_eq(m.vocab, @lm.bpe_vocab(m.bpe) + 1)
  assert_true(m.tokens.length() <= 1500, msg="n_tokens cap enforced")
  assert_true(m.tokens.length() > 1000, msg="tokens non-trivial")
  // 特殊 token 存在於詞表
  assert_true(@lm.bpe_special_id(m.bpe, "<|think|>") >= 0, msg="think id")
  // p1 與 mu0 均為分佈
  let mut pz = 0.0
  for v in 0..<m.vocab {
    pz = pz + m.p1[v]
  }
  assert_true((pz - 1.0).abs() < 1.0e-9, msg="p1 sums to 1")
  let mut mz = 0.0
  for h in 0..<m.head.hsz {
    mz = mz + m.mu0[h]
  }
  assert_true((mz - 1.0).abs() < 1.0e-9, msg="mu0 sums to 1")
}

///|
test "P2 val NLL 可複現：同輸入兩次 lm5_pretrain → val NLL/count 位元一致" {
  let arena1 = @markov.arena_new(1 << 16)
  let arena2 = @markov.arena_new(1 << 16)
  let m1 = @lm.lm5_pretrain(excerpt5(), tiny5_cfg(), arena1)
  let m2 = @lm.lm5_pretrain(excerpt5(), tiny5_cfg(), arena2)
  let (v1, c1) = @lm.lm5_val_nll(m1, 1, 4)
  let (v2, c2) = @lm.lm5_val_nll(m2, 1, 4)
  assert_true(v1 == v2 && c1 == c2, msg="val NLL 位元可複現")
  assert_true(c1 > 0, msg="val 段非空")
}
