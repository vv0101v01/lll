///|
/// LM demo（第四輪）：在內嵌語料上跑完整預訓練（d=128、H=256、leaky 級聯
/// 狀態、截斷嶺迴歸＋自然梯度校準）→ 評估 → 解碼取樣（sheaf 視窗檢查）。
fn main {
  let corpus = @lm.fixture_corpus()
  println("@@HEADER corpus_chars=\{corpus.char_length()}")
  let arena = @markov.arena_new(1 << 20)
  let cfg = @lm.lm_config_default()
  let t0 = @env.now()
  let m = @lm.lm_pretrain(corpus, cfg, arena)
  let t1 = @env.now()
  println(
    "@@PRETRAIN vocab=\{m.vocab} tokens=\{m.tokens.length()} train_n=\{m.train_n} d=\{m.emb.d} hsz=\{m.head.hsz} t_blocks=\{m.t_blocks} t_saves=\{m.t_saves} ms=\{(t1 - t0)}",
  )
  // 特殊 token 檢查（不可切分）
  let sp = @lm.bpe_tokenize(
    m.bpe,
    "<think>hello</think><answer>yes</answer><eos>",
  )
  let sp_names = @lm.special_tokens()
  let mut sp_ok = true
  for i in 0..<sp_names.length() {
    if @lm.bpe_special_id(m.bpe, sp_names[i]) < 0 {
      sp_ok = false
    }
  }
  println("@@SPECIAL n_ids=\{sp.length()} ok=\{sp_ok}")
  let (nll0, n0) = @lm.lm_val_nll(m, 0, 1)
  let (nll1, _) = @lm.lm_val_nll(m, 1, 1)
  let (nll2, _) = @lm.lm_val_nll(m, 2, 1)
  println(
    "@@VAL nll_unigram=\{nll0} nll_count=\{nll1} nll_proj=\{nll2} val_tokens=\{n0}",
  )
  println("@@FIDELITY proj_fidelity=\{@lm.head_proj_fidelity(m.head)}")
  // 串聯動力學審計
  let resid = @lm.state_series_residual(m.stdyn, [
    Array::makei(m.head.hsz, fn(_h) { 1.0 / m.head.hsz.to_double() }),
    Array::makei(m.head.hsz, fn(h) {
      if h == 0 {
        0.5
      } else if h == 1 {
        0.5
      } else {
        0.0
      }
    }),
  ])
  let bsr_diff = @sheaf.e_bsr(
    m.stdyn.series.a,
    2 * m.head.hsz,
    m.stdyn.ab.bs,
    Array::makei(2 * m.head.hsz, fn(i) { 1.0 / (i + 1).to_double() }),
  )
  println("@@STATE series_residual=\{resid} bsr_residual=\{bsr_diff}")
  // 解碼器（leaky 級聯狀態＋sheaf 視窗＋active-set 切片）
  let temps = [0.9, 0.95, 1.0, 1.1, 1.25]
  let dc = @lm.decoder_new_dyn(
    m.head,
    m.gate,
    m.mu0,
    temps,
    42UL,
    @lm.state_dyn_clone(m.stdyn),
    16,
    256,
  )
  let (c1, c2, c3, c4) = @lm.decoder_consistency(dc, m.mu0)
  let (sm, tm) = @lm.decoder_slice_mass(dc, m.mu0)
  println(
    "@@CONSIST c1=\{c1} c2=\{c2} c3=\{c3} c4=\{c4} slice_state_mass=\{sm} slice_tok_mass=\{tm}",
  )
  let (toks, acts, gmean, c2max, surp) = @lm.decoder_generate(
    dc,
    m.tokens[0],
    120,
  )
  let sb = StringBuilder()
  for t in toks {
    sb.write_string(@lm.bpe_token_string(m.bpe, t))
  }
  println("@@SAMPLE text=\{sb.to_string()}")
  println(
    "@@GEN g_mean=\{gmean} c2_max=\{c2max} surp_mean=\{surp} acts=\{acts.length()} penalties=\{dc.penalties} floods=\{dc.floods}",
  )
  // sheaf 視窗殘差（生成結束時的視窗）
  println("@@WINDOW residual=\{@lm.decoder_window_residual(dc)}")
}
