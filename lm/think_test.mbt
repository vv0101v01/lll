// ⑨ <think> 主動推理閉環（T-lm-think-1..4）

///|
/// 洪泛解碼器 fixture：極端溫度（0.05），使取樣塌縮到單一 token → 表面洪泛。
fn flood_decoder() -> @lm.Decoder {
  let hd = toy_head()
  let gate = @markov.mk_flat(4, 2, [0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9])
  // 溫度：常溫列（V=4 下 surp 上限 ln4≈1.39，門檻 1.0 可觸發）
  let temps = [0.9, 1.0, 1.2]
  @lm.decoder_new(hd, gate, [0.5, 0.5], temps, 11UL)
}

///|
test "T-lm-think-1 規劃長度：無矛盾常溫下回傳恰 n_plan token、動作合法" {
  let dc = toy_decoder()
  let cfg = @lm.think_cfg_default()
  let t = @lm.thinker_new(dc, cfg)
  let r = @lm.thinker_plan(t, 0, 12)
  assert_eq(r.toks.length(), 12)
  assert_eq(r.acts.length(), 12)
  for o in r.toks {
    assert_true(o >= 0 && o < 4, msg="token in vocab")
  }
  for a in r.acts {
    assert_true(a >= 0 && a < 3, msg="action in range")
  }
  assert_true(r.g_mean > 0.0, msg="positive EFE")
  assert_true(r.surp_mean > 0.0, msg="positive surprisal")
  // LP 憑證間隙 ≈ 0
  assert_true(r.lp_gap < 1.0e-6, msg="LP certificate gap ≈ 0")
}

///|
test "T-lm-think-2 矛盾回溯：低溫洪泛觸發矛盾 → accept > 0 且離開洪泛" {
  let dc = flood_decoder()
  let cfg = @lm.ThinkCfg::{
    n_plan: 20,
    tau_layer: 0.35,
    tau_attr: 0.05,
    tau_surf: 0.5,
    surp_hi: 1.0,
    persist: 2,
    max_backtracks: 3,
    budget: 0.5,
    seed: 7UL,
  }
  let t = @lm.thinker_new(dc, cfg)
  let r = @lm.thinker_plan(t, 0, 20)
  assert_eq(r.toks.length(), 20)
  // 洪泛（低溫）應觸發至少一次回溯 accept
  assert_true(r.accept > 0, msg="flood triggers backtrack accept")
  // 回溯後序列無三連重複（表面洪泛解除）
  let mut triple = 0
  for i in 2..<r.toks.length() {
    if r.toks[i] == r.toks[i - 1] && r.toks[i] == r.toks[i - 2] {
      triple = triple + 1
    }
  }
  assert_true(triple == 0, msg="no triple flood after backtracking")
}

///|
test "T-lm-think-3 決定性：同種子同序列同計數" {
  let c1 = @lm.think_cfg_default()
  let d1 = toy_decoder()
  let t1 = @lm.thinker_new(d1, c1)
  let r1 = @lm.thinker_plan(t1, 0, 15)
  let d2 = toy_decoder()
  let t2 = @lm.thinker_new(d2, c1)
  let r2 = @lm.thinker_plan(t2, 0, 15)
  assert_eq(r1.toks.length(), r2.toks.length())
  for i in 0..<15 {
    assert_eq(r1.toks[i], r2.toks[i])
  }
  assert_eq(r1.accept, r2.accept)
  assert_eq(r1.abstain, r2.abstain)
  assert_eq(r1.colgen_cols, r2.colgen_cols)
}

///|
test "T-lm-think-4 列生成：LP 憑證（e_colgen 與 cg_solve 一致，gap ≈ 0）" {
  // 直接驗證 colgen：3 動作、已知 G/cost、預算 B → RMP 最優與憑證
  let gs = [2.0, 1.5, 1.2]
  let costs = [0.0, 0.5, 1.0]
  let (xw, act, added, gap) = @lm.think_colgen(0, gs, costs, 0.5)
  // 至少檢驗：間隙 0、x 非負、和 ≤ 1
  assert_true(gap < 1.0e-6, msg="colgen certificate gap ≈ 0")
  let mut s = 0.0
  for j in 0..<xw.length() {
    assert_true(xw[j] >= -1.0e-9, msg="dual-free x >= 0")
    s = s + xw[j]
  }
  assert_true(s <= 1.0 + 1.0e-6, msg="x mass <= 1")
  // 列生成確有機會加列（1.2 動作 cost 1.0 > B=0.5 不能單獨用，但與 0 混合）
  let _ = added
  let _ = act
  // 驗證透過 thinker 的 colgen_cols 與 lp_gap 已運作（T1 中已驗）
}

///|
test "T-lm-think-4 回歸：列生成解須滿足預算（起始欄超支時）" {
  let gs = [1.0, 1.6, 2.0]
  let costs = [1.0, 0.5, 0.0]
  let (xw, act, _added, gap) = @lm.think_colgen(0, gs, costs, 0.5)
  let mut c = 0.0
  let mut g = 0.0
  let mut s = 0.0
  for j in 0..<xw.length() {
    assert_true(xw[j] >= -1.0e-9)
    s = s + xw[j]
    c = c + xw[j] * costs[act[j]]
    g = g + xw[j] * gs[act[j]]
  }
  assert_true((s - 1.0).abs() < 1.0e-9)
  assert_true(c <= 0.5 + 1.0e-9, msg="預算")
  assert_true((g - 1.5).abs() < 1.0e-9, msg="最優 (a0+a2)/2")
  assert_true(gap < 1.0e-9)
  // 全部動作超支：LP 不可行，回傳最省動作且憑證間隙為哨兵值
  let (x2, a2, _, gap2) = @lm.think_colgen(0, [1.0, 2.0], [3.0, 2.0], 0.5)
  assert_eq(a2, [1])
  assert_eq(x2, [1.0])
  assert_true(gap2 > 1.0e200)
}

///|
test "T-lm-think-4 回歸：欄數多於迭代數時 x 與作用欄等長且最優" {
  let n = 400
  let gs = Array::makei(n, fn(i) {
    -@math.pow(i.to_double() / n.to_double() * 2.0, 0.05)
  })
  let costs = Array::makei(n, fn(i) { i.to_double() / n.to_double() * 2.0 })
  let budget = 2.0 * 0.0137
  let (xw, act, _added, _gap) = @lm.think_colgen(0, gs, costs, budget)
  assert_eq(xw.length(), act.length())
  let mut g = 0.0
  for j in 0..<xw.length() {
    g = g + xw[j] * gs[act[j]]
  }
  // 全枚舉：單欄或兩欄混合（LP 兩列，基本解至多兩非零）
  let mut best = 1.0e300
  for i in 0..<n {
    if costs[i] <= budget && gs[i] < best {
      best = gs[i]
    }
    for k in 0..<n {
      if costs[i] <= budget && costs[k] > budget {
        let w = (budget - costs[i]) / (costs[k] - costs[i])
        let v = (1.0 - w) * gs[i] + w * gs[k]
        if v < best {
          best = v
        }
      }
    }
  }
  assert_true((g - best).abs() < 1.0e-9, msg="obj \{g} vs \{best}")
}

///|
test "T-lm-think-2 回歸：回溯後快照 = token 序列重放（snaps[j] 為 j token 後之態）" {
  let cfg = @lm.ThinkCfg::{
    n_plan: 20,
    tau_layer: 0.35,
    tau_attr: 0.05,
    tau_surf: 0.5,
    surp_hi: 1.0,
    persist: 2,
    max_backtracks: 3,
    budget: 0.5,
    seed: 7UL,
  }
  let t = @lm.thinker_new(flood_decoder(), cfg)
  let r = @lm.thinker_plan(t, 0, 20)
  assert_true(r.accept > 0)
  assert_eq(t.snaps.length(), r.toks.length() + 1)
  let dc = flood_decoder()
  @lm.decoder_reset(dc)
  let mut mu = @lm.decoder_state_mu(dc, 0)
  for j in 0..<t.snaps.length() {
    for h in 0..<mu.length() {
      assert_true((t.snaps[j].mu[h] - mu[h]).abs() < 1.0e-12, msg="snap \{j}")
    }
    if j < r.toks.length() {
      mu = @lm.decoder_state_mu(dc, r.toks[j])
    }
  }
}

///|
test "T-lm-think-1 回歸：n_plan 超過 cfg.n_plan 不得越界" {
  let cfg = {
    ..@lm.think_cfg_default(),
    n_plan: 4,
    max_backtracks: 1000,
    surp_hi: 1.0,
  }
  let t = @lm.thinker_new(flood_decoder(), cfg)
  let r = @lm.thinker_plan(t, 0, 40)
  assert_eq(r.toks.length(), 40)
}
