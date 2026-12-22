// P3（§11）：解暫停審批門、E 增次政策、checkpoint 同後端逐位可續

///|
test "P3 審批門：pretrain_paused=true → 門恆關（簽核亦不放行）" {
  assert_true(@lm.pretrain_paused(), msg="paused 保持 true")
  assert_true(!@lm.training_gate_open(true), msg="簽核但暫停 → 關")
  assert_true(!@lm.training_gate_open(false), msg="未簽核 → 關")
}

///|
test "P3 E 政策：E=2 鎖定、E=4 不預授權（需逐次 approvals≥2）" {
  assert_true(@lm.e_increment_authorized(2, 0), msg="E=2 鎖定放行")
  assert_true(!@lm.e_increment_authorized(4, 0), msg="E=4 預設拒")
  assert_true(!@lm.e_increment_authorized(4, 1), msg="1 筆不足")
  assert_true(@lm.e_increment_authorized(4, 2), msg="2 筆逐次核可")
  assert_true(!@lm.e_increment_authorized(1, 0), msg="縮次非法")
}

///|
fn p3_bpe() -> @lm.BpeModel {
  let (norm, _) = @lm.normalizeText(
    "low lower lowest new newer newest quick brown fox jumps over lazy dog",
  )
  let pieces = @lm.preTokenize(norm)
  @lm.bpe_train(pieces, 12)
}

///|
fn p3_run_segment(ts : @lm.CeTrainState, n : Int32, from_step : Int64) -> Unit {
  let d = ts.fe.d
  let mut i : Int32 = 0
  while i < n {
    // RNG 消耗（每步一抽，checkpoint 需延續同鏈）
    let _ = @lm.rng_u01(ts.rng)
    let h = Array::makei(d, fn(k) {
      ((k + ts.steps.to_int()) % 5).to_double() * 0.03
    })
    let target = ts.steps.to_int() % 7 * 2 + 1
    @lm.ce_train_step(ts, h, target, 1.0)
    i = i + 1
  }
  let _ = from_step
}

///|
fn p3_state_equal(a : @lm.CeTrainState, b : @lm.CeTrainState) -> Bool {
  if a.steps != b.steps || a.rng.s != b.rng.s || a.ec.version != b.ec.version {
    return false
  }
  let mut ok = true
  for i in 0..<a.fe.leaf.length() {
    if a.fe.leaf[i] != b.fe.leaf[i] {
      ok = false
    }
  }
  for i in 0..<a.fe.gamma.length() {
    if a.fe.gamma[i] != b.fe.gamma[i] {
      ok = false
    }
  }
  for i in 0..<a.fe.a_val.length() {
    if a.fe.a_val[i] != b.fe.a_val[i] {
      ok = false
    }
  }
  for i in 0..<a.fe.b_val.length() {
    if a.fe.b_val[i] != b.fe.b_val[i] {
      ok = false
    }
  }
  for i in 0..<a.bias.length() {
    if a.bias[i] != b.bias[i] {
      ok = false
    }
  }
  for i in 0..<a.mom_leaf.length() {
    if a.mom_leaf[i] != b.mom_leaf[i] {
      ok = false
    }
  }
  for i in 0..<a.mom_a.length() {
    if a.mom_a[i] != b.mom_a[i] {
      ok = false
    }
  }
  for i in 0..<a.mom_bias.length() {
    if a.mom_bias[i] != b.mom_bias[i] {
      ok = false
    }
  }
  // E_cache 內容逐位
  for i in 0..<a.ec.tab.length() {
    if a.ec.tab[i] != b.ec.tab[i] {
      ok = false
    }
  }
  ok
}

///|
test "P3 checkpoint 同後端逐位可續：RNG/optimizer/E_cache 版本號一致" {
  let b = p3_bpe()
  // A：全程 6 步
  let ts_a = @lm.ce_train_new(b, 16, 42L, 7UL, 0.05, 0.9)
  p3_run_segment(ts_a, 6, 0)
  // B：3 步 → 快照 → 新狀態 → 復原 → 再 3 步
  let ts_b = @lm.ce_train_new(b, 16, 42L, 7UL, 0.05, 0.9)
  p3_run_segment(ts_b, 3, 0)
  let cp = @lm.ce_checkpoint_take(ts_b)
  assert_true(cp.steps == 3, msg="快照 steps=3")
  assert_true(cp.ec_version == 3, msg="快照 E_cache 版本=3")
  let ts_c = @lm.ce_train_new(b, 16, 99L, 12345UL, 0.01, 0.5)
  @lm.ce_checkpoint_restore(cp, ts_c)
  assert_true(
    ts_c.steps == 3 && ts_c.ec.version == 3,
    msg="復原後狀態一致",
  )
  assert_true(ts_c.rng.s == cp.rng_s, msg="RNG 鏈復原")
  p3_run_segment(ts_c, 3, 3)
  assert_true(
    p3_state_equal(ts_a, ts_c),
    msg="續跑逐位一致（參數/動量/RNG/E_cache）",
  )
  assert_true(
    ts_a.steps == 6 && ts_a.ec.version == 6,
    msg="全程 6 步、version=6",
  )
  // 學習確實發生（參數脫離初值）
  let fresh = @lm.ce_train_new(b, 16, 42L, 7UL, 0.05, 0.9)
  let mut moved = false
  for i in 0..<fresh.fe.leaf.length() {
    if fresh.fe.leaf[i] != ts_a.fe.leaf[i] {
      moved = true
    }
  }
  assert_true(moved, msg="參數已更新（非空跑）")
}

///|
test "P3 checkpoint 遮罩段：w=0 步不動參數、不動 version/steps" {
  let b = p3_bpe()
  let ts = @lm.ce_train_new(b, 16, 1L, 2UL, 0.05, 0.9)
  p3_run_segment(ts, 2, 0)
  let cp = @lm.ce_checkpoint_take(ts)
  let h = Array::make(16, 0.01)
  @lm.ce_train_step(ts, h, 3, 0.0)
  assert_true(ts.steps == cp.steps, msg="遮罩步 steps 不變")
  assert_true(ts.ec.version == cp.ec_version, msg="遮罩步 version 不變")
  let mut same = true
  for i in 0..<ts.fe.leaf.length() {
    if ts.fe.leaf[i] != cp.leaf[i] {
      same = false
    }
  }
  assert_true(same, msg="遮罩步參數逐位不變")
}
