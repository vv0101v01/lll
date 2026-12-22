// P4（§11）：三平面閉環端到端——語言（w_loss/文法）→ 知識（白名單/ZDD）
// → 推理（注入/憑證鏈），組合重放閉環；工具/環境池授權門。

///|
fn p4_replay_legal(
  b : @lm.BpeModel,
  seq : Array[Int32],
  st0 : Int32,
) -> (Bool, Int32) {
  let g = @lm.grammar_new()
  let mut st = st0
  let mut ok = true
  let spec = b.specials
  let i0 = b.chars.length() + b.merges.length()
  for t in seq {
    if t >= i0 && t < i0 + spec.length() {
      let ns = @lm.grammar_step(g, st, spec[t - i0])
      if ns < 0 {
        ok = false
      } else {
        st = ns
      }
    }
  }
  (ok, st)
}

///|
fn p4_banned(b : @lm.BpeModel, t : Int32) -> Bool {
  let i0 = b.chars.length() + b.merges.length()
  if t == i0 + b.specials.length() {
    return true // <unk>
  }
  if t < i0 || t >= i0 + b.specials.length() {
    return false
  }
  let s = b.specials[t - i0]
  s == "<|pad|>" ||
  s == "<|bos|>" ||
  s == "<|sep|>" ||
  s == "<|system|>" ||
  s == "<|information|>" ||
  s == "<|tool_result|>"
}

///|
test "P4 三平面閉環 e2e：語言段落→知識過濾→推理注入/憑證鏈，組合重放全合法" {
  let arena = @markov.arena_new(1 << 16)
  let m = @lm.lm5_pretrain(excerpt5(), tiny5_cfg(), arena)
  let b = m.bpe

  // —— ① 語言平面：結構化段落編碼（search 段）＋文法重放＋w_loss 整段 0 ——
  let para = @lm.encode_paragraph(
    b, "search", "synthetic language plane probe text",
  )
  let (ok1, st1) = p4_replay_legal(b, para, 0)
  assert_true(ok1, msg="語言平面：段落文法合法")
  assert_true(st1 == 0, msg="語言平面：search 段閉合回 ∅")
  let w = Array::make(para.length(), 1.0)
  @lm.w_loss_zero_range(w, 0, para.length())
  let mut wz = true
  for x in w {
    if x != 0.0 {
      wz = false
    }
  }
  assert_true(
    wz,
    msg="語言平面：段落 w_loss 整段 0（感知不受遮）",
  )

  // —— ② 知識平面：ModelActionMask 疊 W_t → decode 禁區零取樣＋文法重放 ——
  let dc = @lm.decoder_new(
    m.head,
    m.gate,
    m.mu0,
    [0.9, 0.95, 1.0, 1.1, 1.25],
    42UL,
  )
  @lm.decoder_enable_action_mask(dc, b)
  @lm.decoder_enable_whitelist(dc, b)
  let wl = @lm.decoder_whitelist(dc)
  let unk = b.chars.length() + b.merges.length() + b.specials.length()
  assert_true(!wl[unk], msg="知識平面：unk 不在 W_t")
  let (toks, _acts, _g, _c, _s) = @lm.decoder_generate(dc, m.tokens[0], 60)
  for t in toks {
    assert_true(!p4_banned(b, t), msg="知識平面：禁區零取樣")
  }
  let (ok2, st2) = p4_replay_legal(b, toks, 0)
  assert_true(ok2, msg="知識平面：decode 文法重放合法")
  assert_true(st2 == dc.gstate, msg="知識平面：重放終態 = gstate")

  // —— ③ 推理平面：注入 information 段（search 上下文）＋ thinker 規劃＋憑證鏈 ——
  let (norm, _) = @lm.normalizeText("synthetic knowledge injection label")
  let inner = @lm.bpe_tokenize(b, norm)
  let info_seg = @lm.inject_segment(b, "information", inner)
  let soi = @lm.special_id(b, "<|search|>")
  let sci = @lm.special_id(b, "</search>")
  let nested : Array[Int32] = [soi]
  for t in info_seg {
    nested.push(t)
  }
  nested.push(sci)
  let (ok3, st3) = p4_replay_legal(b, nested, 0)
  assert_true(
    ok3,
    msg="推理平面：注入段合法（search 嵌 information）",
  )
  assert_true(st3 == 0, msg="推理平面：注入段閉合回 ∅")

  let cfg = @lm.ThinkCfg::{
    n_plan: 12,
    tau_layer: 0.35,
    tau_attr: 0.05,
    tau_surf: 0.5,
    surp_hi: 4.9,
    persist: 2,
    max_backtracks: 3,
    budget: 0.5,
    seed: 7UL,
    trace_key: 7UL,
  }
  let t = @lm.thinker_new(dc, cfg)
  let r = @lm.thinker_plan(t, 0, 12)
  assert_true(r.trace_ok, msg="推理平面：plan 尾憑證鏈自驗")
  assert_true(t.trace.length() > 0, msg="推理平面：鏈非空")
  assert_true(@lm.trace_verify(t.trace, 7UL), msg="推理平面：鏈可驗")
  for x in r.toks {
    assert_true(!p4_banned(b, x), msg="推理平面：規劃禁區零取樣")
  }

  // —— 閉環：語言段落 ++ 規劃輸出 組合重放（∅ 起）全合法 ——
  let combined : Array[Int32] = []
  for x in para {
    combined.push(x)
  }
  for x in r.toks {
    combined.push(x)
  }
  let (ok4, _st4) = p4_replay_legal(b, combined, 0)
  assert_true(ok4, msg="閉環：語言＋推理組合重放全合法")

  // —— 授權門（P4）：tool/env 池預設拒、text 池放行 ——
  assert_true(
    !@lm.tool_env_pool_authorized("tool", false),
    msg="tool 池未授權拒",
  )
  assert_true(
    @lm.tool_env_pool_authorized("tool", true),
    msg="tool 池簽核放行",
  )
  assert_true(
    !@lm.tool_env_pool_authorized("env", false),
    msg="env 池未授權拒",
  )
  assert_true(
    @lm.tool_env_pool_authorized("text", false),
    msg="text 池（Pool A）不受限",
  )
}
