///|
/// ================================================================
/// 預訓練管線：語料 → 正規化 → 預分詞 → BPE(2048) → 計數統計 →
/// PPMI+隨機投影嵌入 → k-means 語意狀態 → 軟門控 → 輸出投影頭 → 解碼評估
/// ---------------------------------------------------------------
/// 設計目標：全部運算僅依賴 markov 庫（Arena 嵌入、zc_matmul_into 投影、
/// @fep.e_gfe 解碼）與 std core；訓練結果決定性（無亂數依賴排序）。
/// 切分：前 80% token 作訓練、後 20% 作驗證（NLL 比較：unigram／計數似然／投影似然）。

///|
/// 預訓練超參數。
pub(all) struct LmConfig {
  n_merges : Int32
  n_ctx : Int32 // PPMI 上下文列數 csz
  d : Int32 // 嵌入維度
  n_states : Int32 // 隱狀態數 hsz
  alpha : Double // 平滑
  tau : Double // 門控溫度
  ridge : Double // 嶺係數
  train_frac : Double
}

///|
pub fn lm_config_default() -> LmConfig {
  LmConfig::{
    n_merges: 2048,
    n_ctx: 64,
    d: 16,
    n_states: 16,
    alpha: 4.0,
    tau: 0.08,
    ridge: 0.03,
    train_frac: 0.8,
  }
}

///|
/// 預訓練結果聚合。
pub(all) struct LmModel {
  bpe : BpeModel
  tokens : Array[Int32]
  emb : Embed // Arena 上的 vsz×d 嵌入
  gate : @markov.Kernel // vsz×hsz 軟門控
  mu0 : Array[Double] // 1×hsz 長期狀態分佈
  p1 : Array[Double] // vsz unigram
  head : Head
  train_n : Int32
  vocab : Int32
}

///|
/// 訓練主流程（Arena 由呼叫端提供，嵌入表配在池頂）。
pub fn lm_pretrain(
  corpus : String,
  cfg : LmConfig,
  arena : @markov.Arena,
) -> LmModel {
  // 1) 正規化 + 預分詞
  let (norm, _st) = normalizeText(corpus)
  let pieces = preTokenize(norm)
  // 2) BPE 訓練（2048 merges）
  let bpe = bpe_train(pieces, cfg.n_merges)
  let vsz = bpe_vocab(bpe) + 1
  // 3) 編碼整份語料
  let toks : Array[Int32] = []
  for p in pieces {
    for id in bpe_encode_piece(bpe, p) {
      toks.push(id)
    }
  }
  let nt = toks.length()
  let train_n = (nt.to_double() * cfg.train_frac).to_int()
  // 4) unigram（訓練段）
  let freq = Array::make(vsz, 0.0)
  for i in 0..<train_n {
    freq[toks[i]] = freq[toks[i]] + 1.0
  }
  let p1 = Array::make(vsz, 0.0)
  let mut fsum = 0.0
  for v in 0..<vsz {
    fsum = fsum + freq[v]
  }
  for v in 0..<vsz {
    p1[v] = (freq[v] + 0.5) / (fsum + 0.5 * vsz.to_double())
  }
  // 5) 上下文列 = 最高頻 csz 個 token（平手以 id 小者優先）
  let csz = cfg.n_ctx
  let order = Array::makei(vsz, fn(v) { v })
  order.sort_by(fn(a, b) {
    if freq[a] > freq[b] {
      -1
    } else if freq[a] < freq[b] {
      1
    } else {
      a - b
    }
  })
  let ctx_idx : @hashmap.HashMap[Int32, Int32] = @hashmap.HashMap([])
  for j in 0..<csz {
    ctx_idx.set(order[j], j)
  }
  // 6) 共現計數 vc[v][j] = #(v 之後接 topc[j])
  let vc = Array::makei(vsz, fn(_) { Array::make(csz, 0.0) })
  for i in 0..<(train_n - 1) {
    match ctx_idx.get(toks[i + 1]) {
      Some(j) => vc[toks[i]][j] = vc[toks[i]][j] + 1.0
      None => ()
    }
  }
  let nv = Array::make(vsz, 0.0)
  let nc = Array::make(csz, 0.0)
  for v in 0..<vsz {
    for j in 0..<csz {
      nv[v] = nv[v] + vc[v][j]
      nc[j] = nc[j] + vc[v][j]
    }
  }
  // 7) PPMI（log 比值；稀疏）
  let ppmi = Array::makei(vsz, fn(_) { Array::make(csz, 0.0) })
  for v in 0..<vsz {
    if nv[v] > 0.0 {
      for j in 0..<csz {
        if vc[v][j] > 0.0 {
          let x = @math.ln(vc[v][j] * train_n.to_double() / (nv[v] * nc[j]))
          if x > 0.0 {
            ppmi[v][j] = x
          }
        }
      }
    }
  }
  // 8) 決定性隨機投影 Om（csz×d；LCG，均勻 [−1,1]/√d）
  let d = cfg.d
  let scl = 1.0 / d.to_double().sqrt()
  let proj_rng = rng_new(12345UL)
  let om = Array::makei(csz, fn(_) { Array::make(d, 0.0) })
  for j in 0..<csz {
    for k in 0..<d {
      om[j][k] = (2.0 * rng_u01(proj_rng) - 1.0) * scl
    }
  }
  // 嵌入原始值 raw[v][k] = Σ_j ppmi[v][j]·om[j][k]；再行歸一
  let raw = Array::makei(vsz, fn(_) { Array::make(d, 0.0) })
  for v in 0..<vsz {
    for j in 0..<csz {
      let p = ppmi[v][j]
      if p > 0.0 {
        for k in 0..<d {
          raw[v][k] = raw[v][k] + p * om[j][k]
        }
      }
    }
  }
  let emb = embed_new(arena, vsz, d)
  for v in 0..<vsz {
    let mut n2 = 0.0
    for k in 0..<d {
      n2 = n2 + raw[v][k] * raw[v][k]
    }
    let nn = n2.sqrt()
    if nn > 1.0e-9 {
      for k in 0..<d {
        embed_set(emb, v, k, raw[v][k] / nn)
      }
    }
  }
  // 9) k-means（hsz 狀態；決定性初始：最高頻 token 起點 + 最遠點加權）
  let hsz = cfg.n_states
  let cent = Array::makei(hsz, fn(_) { Array::make(d, 0.0) })
  let c0 = order[0]
  for k in 0..<d {
    cent[0][k] = embed_get(emb, c0, k)
  }
  for h in 1..<hsz {
    // 每個 token 與已選中心的最高相似度
    let mut bestv = -1
    let mut bests = -1.0e300
    for v in 0..<vsz {
      let mut mx = -1.0e300
      for hh in 0..<h {
        let mut ip = 0.0
        for k in 0..<d {
          ip = ip + embed_get(emb, v, k) * cent[hh][k]
        }
        if ip > mx {
          mx = ip
        }
      }
      let score = (1.0 - mx) * (freq[v] + 1.0).sqrt()
      if score > bests {
        bests = score
        bestv = v
      }
    }
    if bestv >= 0 {
      for k in 0..<d {
        cent[h][k] = embed_get(emb, bestv, k)
      }
    }
  }
  let assign = Array::make(vsz, 0)
  for _it in 0..<25 {
    // E 步：指派
    for v in 0..<vsz {
      let mut bi = 0
      let mut bs = -1.0e300
      for h in 0..<hsz {
        let mut ip = 0.0
        for k in 0..<d {
          ip = ip + embed_get(emb, v, k) * cent[h][k]
        }
        if ip > bs {
          bs = ip
          bi = h
        }
      }
      assign[v] = bi
    }
    // M 步：更新中心（歸一至單位球）
    for h in 0..<hsz {
      let acc = Array::make(d, 0.0)
      let mut cnt_h = 0
      for v in 0..<vsz {
        if assign[v] == h {
          cnt_h = cnt_h + 1
          for k in 0..<d {
            acc[k] = acc[k] + embed_get(emb, v, k)
          }
        }
      }
      if cnt_h > 0 {
        let mut n2 = 0.0
        for k in 0..<d {
          n2 = n2 + acc[k] * acc[k]
        }
        let nn = n2.sqrt()
        if nn > 1.0e-9 {
          for k in 0..<d {
            cent[h][k] = acc[k] / nn
          }
        }
      }
    }
  }
  // 10) 軟門控 gate[v][h] = softmax_h(cos(e_v, c_h)/τ)
  let gate_rows = Array::make(vsz * hsz, 0.0)
  for v in 0..<vsz {
    let lg = Array::make(hsz, 0.0)
    let mut mx = -1.0e300
    for h in 0..<hsz {
      let mut ip = 0.0
      for k in 0..<d {
        ip = ip + embed_get(emb, v, k) * cent[h][k]
      }
      let l = ip / cfg.tau
      lg[h] = l
      if l > mx {
        mx = l
      }
    }
    let mut z = 0.0
    for h in 0..<hsz {
      let e = @math.exp(lg[h] - mx)
      gate_rows[v * hsz + h] = e
      z = z + e
    }
    for h in 0..<hsz {
      gate_rows[v * hsz + h] = gate_rows[v * hsz + h] / z
    }
  }
  let gate = @markov.mk_flat(vsz, hsz, gate_rows)
  // 11) 計數：前 token 狀態門控 → 後 token 計數 cnt[h][o]
  let cnt = Array::makei(hsz, fn(_) { Array::make(vsz, 0.0) })
  for i in 0..<(train_n - 1) {
    let pv = toks[i]
    let ov = toks[i + 1]
    for h in 0..<hsz {
      cnt[h][ov] = cnt[h][ov] + @markov.at(gate, pv, h)
    }
  }
  // mu0 = 平均門控（長期狀態分佈）
  let mu0 = Array::make(hsz, 0.0)
  let mut mz = 0.0
  for v in 0..<vsz {
    for h in 0..<hsz {
      let g = @markov.at(gate, v, h) * (freq[v] / fsum)
      mu0[h] = mu0[h] + g
      mz = mz + g
    }
  }
  for h in 0..<hsz {
    mu0[h] = mu0[h] / mz
  }
  // 12) 輸出投影頭（嶺迴歸 + zc_matmul_into）
  let head = head_new(cnt, p1, emb.tab, cfg.alpha, cfg.ridge)
  LmModel::{ bpe, tokens: toks, emb, gate, mu0, p1, head, train_n, vocab: vsz, }
}

///|
/// 驗證段 NLL（nats/token）：mode 0=unigram、1=計數似然混合、2=投影似然混合。
pub fn lm_val_nll(m : LmModel, mode : Int32, stride : Int32) -> (Double, Int32) {
  let nt = m.tokens.length()
  let hsz = m.head.hsz
  let mut tot = 0.0
  let mut n = 0
  let mut i = m.train_n
  while i + 1 < nt {
    let o = m.tokens[i + 1]
    let mu = Array::make(hsz, 0.0)
    for h in 0..<hsz {
      mu[h] = @markov.at(m.gate, m.tokens[i], h)
    }
    let mut p = 0.0
    if mode == 0 {
      p = m.p1[o]
    } else {
      let use_proj = mode == 2
      for h in 0..<hsz {
        let row = if use_proj { m.head.likes_proj[h] } else { m.head.likes[h] }
        p = p + mu[h] * @markov.at(row, 0, o)
      }
    }
    tot = tot - @math.ln(if p > 1.0e-300 { p } else { 1.0e-300 })
    n = n + 1
    i = i + stride
  }
  (tot / n.to_double(), n)
}

///|
/// 解碼取樣文字（供展示）：由 start token、長度 n、解碼器。
pub fn decoder_text(
  m : LmModel,
  dc : Decoder,
  start_tok : Int32,
  n : Int32,
) -> String {
  let (toks, _acts, _g, _c2, _s) = decoder_generate(dc, start_tok, n)
  let sb = StringBuilder()
  for t in toks {
    sb.write_string(bpe_token_string(m.bpe, t))
  }
  sb.to_string()
}
