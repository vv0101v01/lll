///|
/// LM demo：在內嵌語料上跑完整預訓練 → 評估 → 解碼取樣。
fn main {
  let corpus = @lm.corpus_raw()
  println("@@HEADER corpus_chars=\{corpus.char_length()}")
  let arena = @markov.arena_new(1 << 20)
  let cfg = @lm.lm_config_default()
  let t0 = @env.now()
  let m = @lm.lm_pretrain(corpus, cfg, arena)
  let t1 = @env.now()
  println(
    "@@PRETRAIN vocab=\{m.vocab} tokens=\{m.tokens.length()} train_n=\{m.train_n} ms=\{(t1 - t0)}",
  )
  let (nll0, n0) = @lm.lm_val_nll(m, 0, 1)
  let (nll1, _) = @lm.lm_val_nll(m, 1, 1)
  let (nll2, _) = @lm.lm_val_nll(m, 2, 1)
  println(
    "@@VAL nll_unigram=\{nll0} nll_count=\{nll1} nll_proj=\{nll2} val_tokens=\{n0}",
  )
  println("@@FIDELITY proj_fidelity=\{@lm.head_proj_fidelity(m.head)}")
  // 解碼器
  let temps = [0.9, 0.95, 1.0, 1.1, 1.25]
  let dc = @lm.decoder_new(m.head, m.gate, m.mu0, temps, 42UL)
  let (c1, c2, c3, c4) = @lm.decoder_consistency(dc, m.mu0)
  println("@@CONSIST c1=\{c1} c2=\{c2} c3=\{c3} c4=\{c4}")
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
    "@@GEN g_mean=\{gmean} c2_max=\{c2max} surp_mean=\{surp} acts=\{acts.length()}",
  )
}
