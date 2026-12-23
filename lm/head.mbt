///|
/// ================================================================
/// ⑤ 輸出投影層：生成模型的似然核 P(o | s)
/// ---------------------------------------------------------------
/// 狀態 s ∈ {0..H−1}（hsz=16，語意聚類）、輸出 o ∈ {0..V−1}（詞表 token）。
/// 設計（與範疇3 的 Fep 結構對齊）：
///   - 似然核 likes[h] : 1×vsz（每列一個結果分佈）— 由計數＋平滑初始化，
///     再以「殘差對數線性投影」擬合：
///        log P_proj(o | h) = log p₁(o) + w_h · e_o
///     其中 e_o 為 ④ 的嵌入（ℝ^d）、w_h 為投影權重（ℝ^d）。
///   - 投影計算以 `zc_matmul_into`（零配置原地矩陣乘）完成：
///        Z = wmat · Eᵀ   （hsz×d · d×vsz → hsz×vsz，寫進 Arena 切出的 out 緩衝）
///     再經行 softmax（含 log p₁ 偏置）得 P_proj。
///   - 對數機率與驚奇度：以 `@fep.logtab_eval`（對數查表）評估
///     ln P(o|s) ≈ logtab(P)，並用 `@fep.surprisal`（−ln p）互為印證；
///     logtab 誤差界 `@fep.logtab_error_bound` 供審計。
/// 不變量（測試）：
///   T-lm-head-1 ① 每列 likes 為機率分佈（列隨機）；
///   T-lm-head-2 投影與計數似然的平均偏差小、val NLL 介於 unigram 與計數似然之間；
///   T-lm-head-3 logtab_eval 的 ln 近似與 @math.ln 差 ≤ 誤差界（樣本點）。

///|
/// 輸出投影頭。
pub struct Head {
  w : Array[Double] // hsz×d 投影權重（row-major）
  hsz : Int32 // hsz
  d : Int32 // d
  vocab : Int32 // vsz
  likes : Array[@markov.Kernel] // 計數似然（hsz 個 1×vsz 核）
  likes_proj : Array[@markov.Kernel] // 投影似然
  log_p1 : Array[Double] // unigram log 機率（vsz）
  logtab : @fep.LogTab // 對數查表 [1e-6, 1.0]
}

///|
/// 建構：從計數矩陣 cnt[h][o]（hsz×vsz）、unigram p1（vsz）、嵌入 E（vsz×d）擬合投影頭。
/// 擬合＝每狀態一組嶺迴歸（對殘差 r = log P_cnt − log p1 做加權最小二乘）：
///   (Eᵀ diag(w) E + ridge I) w_h = Eᵀ (w ∘ r_h),  w = cnt_h + alpha·p1
/// 以 @fep.solve_linear 解 d×d 系統（d=16）。
pub fn head_new(
  cnt : Array[Array[Double]],
  p1 : Array[Double],
  emb_e : @markov.Kernel,
  alpha : Double,
  ridge : Double,
) -> Head {
  let hsz = cnt.length()
  let vsz = p1.length()
  let d = emb_e.cols
  let log_p1 = Array::make(vsz, 0.0)
  for o in 0..<vsz {
    let po = if p1[o] <= 1.0e-300 { 1.0e-300 } else { p1[o] }
    log_p1[o] = @math.ln(po)
  }
  // 計數似然（含平滑）
  let likes : Array[@markov.Kernel] = []
  for h in 0..<hsz {
    let row = Array::make(vsz, 0.0)
    let mut z = 0.0
    for o in 0..<vsz {
      let v = cnt[h][o] + alpha * p1[o]
      row[o] = v
      z = z + v
    }
    for o in 0..<vsz {
      row[o] = row[o] / z
    }
    likes.push(@markov.Kernel::flat(rows=1, cols=vsz, row))
  }
  // 每狀態嶺迴歸
  let wmat = Array::make(hsz * d, 0.0)
  for h in 0..<hsz {
    // Gram 矩陣與右項
    let g = Array::makei(d, fn(_) { Array::make(d, 0.0) })
    let rhs = Array::make(d, 0.0)
    for o in 0..<vsz {
      let wt = cnt[h][o] + alpha * p1[o]
      if wt > 0.0 {
        // r = ln(likes[h][o]) − ln p1[o]
        let lpr = log_p1[o]
        let lk = @markov.at(likes[h], 0, o)
        let r = @math.ln(if lk <= 1.0e-300 { 1.0e-300 } else { lk }) - lpr
        for a in 0..<d {
          let ea = @markov.at(emb_e, o, a)
          rhs[a] = rhs[a] + wt * ea * r
          for b in 0..<d {
            let eb = @markov.at(emb_e, o, b)
            g[a][b] = g[a][b] + wt * ea * eb
          }
        }
      }
    }
    for a in 0..<d {
      g[a][a] = g[a][a] + ridge
    }
    let w = @fep.solve_linear(g, rhs)
    for a in 0..<d {
      wmat[h * d + a] = w[a]
    }
  }
  // 投影似然：Z = wmat·Eᵀ（zc_matmul_into，寫進出緩衝）
  let wk = @markov.Kernel::flat(rows=hsz, cols=d, wmat)
  let et = @markov.strided_to_kernel(
    @markov.strided_transpose(@markov.strided_of_kernel(emb_e)),
  )
  let zout = Array::make(hsz * vsz, 0.0)
  let _ = @markov.zc_matmul_into(zout, et, wk)
  let likes_proj : Array[@markov.Kernel] = []
  for h in 0..<hsz {
    // 加 log p1 偏置 → softmax
    let mut mx = -1.0e300
    for o in 0..<vsz {
      let v = zout[h * vsz + o] + log_p1[o]
      if v > mx {
        mx = v
      }
    }
    let row = Array::make(vsz, 0.0)
    let mut z = 0.0
    for o in 0..<vsz {
      let e = @math.exp(zout[h * vsz + o] + log_p1[o] - mx)
      row[o] = e
      z = z + e
    }
    for o in 0..<vsz {
      row[o] = row[o] / z
    }
    likes_proj.push(@markov.Kernel::flat(rows=1, cols=vsz, row))
  }
  // 對數查表（ln 近似，範圍 [1e-6, 1]）
  let logtab = @fep.LogTab(lo=1.0e-6, hi=1.0, n=4096)
  Head::{ w: wmat, hsz, d, vocab: vsz, likes, likes_proj, log_p1, logtab, }
}

///|
/// 對數機率 ln P_proj(o | h)，以 `@fep.logtab_eval`（查表）評估。
/// 誤差 ≤ `@fep.logtab_error_bound`（此表約 3e-8）；機率低於 1e-6 時夾到
/// 1e-6。取樣與驚奇度路徑仍用精確 `@math.ln`。
pub fn head_logprob_tab(hd : Head, h : Int32, o : Int32) -> Double {
  let p = @markov.at(hd.likes_proj[h], 0, o)
  @fep.logtab_eval(hd.logtab, if p <= 1.0e-6 { 1.0e-6 } else { p })
}

///|
/// 對數機率 ln P(o | h)（精確 ln，計數似然）。
pub fn head_logprob(hd : Head, h : Int32, o : Int32) -> Double {
  let p = @markov.at(hd.likes[h], 0, o)
  @math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p })
}

///|
/// 驚奇度 −ln P(o | h)（以 @fep.surprisal 計算；與查表互證）。
pub fn head_surprisal(hd : Head, h : Int32, o : Int32) -> Double {
  let row = @markov.subkernel(hd.likes[h], 0, 0, 1, hd.vocab)
  @fep.surprisal(row, o)
}

///|
/// 混合預測下的驚奇度 −ln Σ_h mu[h]·likes[h][o]，機率夾在 [1e-300, 1]。
fn head_mix_surprisal(hd : Head, mu : Array[Double], o : Int32) -> Double {
  let mut p = 0.0
  for h in 0..<hd.hsz {
    p = p + mu[h] * @markov.at(hd.likes[h], 0, o)
  }
  -@math.ln(if p <= 1.0e-300 { 1.0e-300 } else if p > 1.0 { 1.0 } else { p })
}

///|
/// 潛在狀態分佈 mu（1×hsz）下的混合預測分佈 P(o) = Σ_h mu_h·likes[h][o]（1×vsz）。
pub fn head_mix(
  hd : Head,
  mu : Array[Double],
  use_proj : Bool,
) -> Array[Double] {
  let out = Array::make(hd.vocab, 0.0)
  for h in 0..<hd.hsz {
    let w = mu[h]
    if w > 0.0 {
      let row = if use_proj { hd.likes_proj[h] } else { hd.likes[h] }
      for o in 0..<hd.vocab {
        out[o] = out[o] + w * @markov.at(row, 0, o)
      }
    }
  }
  out
}

///|
/// 投影似然與計數似然的平均絕對偏差（擬合忠實度審計）。
pub fn head_proj_fidelity(hd : Head) -> Double {
  let mut acc = 0.0
  for h in 0..<hd.hsz {
    for o in 0..<hd.vocab {
      acc = acc +
        (@markov.at(hd.likes[h], 0, o) - @markov.at(hd.likes_proj[h], 0, o)).abs()
    }
  }
  acc / (hd.hsz * hd.vocab).to_double()
}
