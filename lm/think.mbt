///|
/// ================================================================
/// ⑨ <think> 主動推理閉環（第五輪：world/ 四機制移植進 LM 思考段）
/// ---------------------------------------------------------------
/// 把 world/main.mbt 的四機制移植到「思考段」生成：
///   (1) 多步規劃：每步以狀態 μ 建 active-set 切片 Fep，動作 a = 溫度列
///       （τ ∈ temps），G(a) = @fep.e_gfe；以受限母問題 LP（@ops.cg_solve）
///       最小化 Σ G_a x_a、Σ x_a = 1、Σ cost_a x_a + s = B
///       （cost_a = |τ_a − 1|·10、B = budget）；定價 rc_a = G_a − (y₀ + y₁·c_a)
///       由 @ops.e_colgen 出憑證（obj, optimal, gap）；某動作非最優列且
///       rc < −eps 時加列（colgen_cols++）——world colgen 之移植。
///   (2) 矛盾偵測：
///         s 表面：sheaf 滑動視窗殘差（週期 1/2，@sheaf.fn_restrict/fn_eq）；
///         l 層殘差：@fep.e_gfe 塌縮殘差（|G(a) − H(nu)|，切片 Fep）——此即
///            「層殘差」：模型預測與塌縮分佈之差；歷史 r_hist 記錄之；
///        s ∨ (l > tau_layer) ⇒ streak++；連續 persist 步 ⇒ 觸發回溯。
///   (3) 矛盾回溯（accept/abstain）：
///       回溯點 jmax：殘差歷史視窗內 argmax（自動回溯至殘差首超標處）；
///       反事實餘量 margin = ln p(o_alt) − ln p(o_chosen)（最佳替代 vs 已選）：
///         margin > tau_attr ⇒ accept：截斷至 jmax、還原狀態快照（DecSnap）、
///         強制下一步採 o_alt（走出矛盾）；
///         否則 abstain（記錄、清零 streak、繼續）。
///   (4) 表面懲罰照舊（同 decode.decoder_candidate_penalty 之式）。
/// 不變量（think_test.mbt）：
///   T-lm-think-1 規劃長度：無矛盾時 thinker_plan 回傳恰 n_plan 個 token。
///   T-lm-think-2 矛盾回溯：退化洪泛模型 ⇒ accept > 0；回溯後序列跳出
///               洪泛（回溯段後未再出現三連相同）。
///   T-lm-think-3 決定性：同種子同序列、同計數。
///   T-lm-think-4 colgen 憑證：@ops.e_colgen 與 @ops.cg_solve 同值（gap ≈ 0）。
/// ================================================================

///|
/// 思考段設定。
pub(all) struct ThinkCfg {
  n_plan : Int32 // 規劃步數
  tau_layer : Double // 層殘差門檻
  tau_attr : Double // 回溯接受門檻（margin）
  tau_surf : Double // 表面視窗門檻（0.5 = 週期 1/2）
  surp_hi : Double // 驚奇度門檻（nats；採樣到低機率 token → 矛盾）
  persist : Int32 // 連續矛盾步數門檻
  max_backtracks : Int32 // 回溯上限
  budget : Double // LP 預算 B
  seed : UInt64
}

///|
pub fn think_cfg_default() -> ThinkCfg {
  ThinkCfg::{
    n_plan: 24,
    tau_layer: 0.35,
    tau_attr: 0.05,
    tau_surf: 0.5,
    surp_hi: 4.9,
    persist: 2,
    max_backtracks: 3,
    budget: 0.5,
    seed: 20261215UL,
  }
}

///|
/// 思考段結果。
pub(all) struct ThinkResult {
  toks : Array[Int32] // 最終 token 序列（恰 n_plan）
  acts : Array[Int32] // 每步動作（溫度索引）
  g_mean : Double // 平均 EFE
  res_max : Double // 最大層殘差
  surp_mean : Double // 平均驚奇度
  backtracks : Int32 // 回溯次數（accept）
  accept : Int32 // 接受數
  abstain : Int32 // 棄權數
  colgen_cols : Int32 // 列生成新列數
  lp_gap : Double // 最後一次 LP 憑證間隙
}

///|
/// 思考者（閉環）。
pub(all) struct Thinker {
  dc : Decoder
  cfg : ThinkCfg
  mut rng : Rng
  mut ring : Array[Int32] // 表面視窗
  mut rlen : Int32
  mut streak : Int32
  mut bt_left : Int32
  mut acc_n : Int32
  mut abs_n : Int32
  mut cg_n : Int32
  mut r_hist : Array[Double] // 層殘差歷史（依位置）
  mut snaps : Array[DecSnap] // 狀態快照堆疊（snaps[j] = j token 後之態）
  mut force : Int32 // 強制下一 token（−1 = 無）
  mut lp_gap : Double
}

///|
pub fn thinker_new(dc : Decoder, cfg : ThinkCfg) -> Thinker {
  Thinker::{
    dc,
    cfg,
    rng: rng_new(cfg.seed),
    ring: Array::make(decoder_window(), 0),
    rlen: 0,
    streak: 0,
    bt_left: cfg.max_backtracks,
    acc_n: 0,
    abs_n: 0,
    cg_n: 0,
    r_hist: Array::make(cfg.n_plan + 8, 0.0),
    snaps: [],
    force: -1,
    lp_gap: 0.0,
  }
}

///|
fn think_ring_clear(t : Thinker) -> Unit {
  t.rlen = 0
  for i in 0..<t.ring.length() {
    t.ring[i] = 0
  }
}

///|
fn think_ring_push(t : Thinker, tok : Int32) -> Unit {
  let w = t.ring.length()
  if t.rlen < w {
    t.ring[t.rlen] = tok
    t.rlen = t.rlen + 1
  } else {
    for i in 1..<w {
      t.ring[i - 1] = t.ring[i]
    }
    t.ring[w - 1] = tok
  }
}

///|
fn think_ring_pop(t : Thinker) -> Unit {
  if t.rlen > 0 {
    t.rlen = t.rlen - 1
  }
}

///|
/// 表面視窗殘差（同 decode 之式，讀 thinker ring）：週期 1 → 1.0；
/// 週期 2 → 0.5；否則 0（@sheaf.fn_restrict / fn_eq 判等）。
fn think_window_residual(t : Thinker) -> Double {
  let l = t.rlen
  if l < 3 {
    return 0.0
  }
  let w = decoder_window()
  let mask_all = (1 << l) - 1
  let sec = Array::make(w, 0.0)
  let sh1 = Array::make(w, 0.0)
  let sh2 = Array::make(w, 0.0)
  for i in 0..<l {
    sec[i] = (t.ring[i] + 1).to_double()
    if i >= 1 {
      sh1[i] = (t.ring[i - 1] + 1).to_double()
    }
    if i >= 2 {
      sh2[i] = (t.ring[i - 2] + 1).to_double()
    }
  }
  let mask_t1 = mask_all & (mask_all - 1)
  let r1a = @sheaf.fn_restrict(sec, mask_all, mask_t1)
  let r1b = @sheaf.fn_restrict(sh1, mask_all, mask_t1)
  if @sheaf.fn_eq(r1a, r1b) {
    return 1.0
  }
  let mask_t2 = mask_t1 & (mask_t1 - 1)
  let r2a = @sheaf.fn_restrict(sec, mask_all, mask_t2)
  let r2b = @sheaf.fn_restrict(sh2, mask_all, mask_t2)
  if @sheaf.fn_eq(r2a, r2b) {
    return 0.5
  }
  0.0
}

///|
/// 建 RMP 的 LP：min Σ G_j x_j；Σ x_j = 1、Σ c_j x_j + s = B。
fn think_rmp_lp(
  act : Array[Int32],
  gs : Array[Double],
  costs : Array[Double],
  budget : Double,
) -> @ops.Lp {
  let ncol = act.length() + 1
  let a = Array::make(2 * ncol, 0.0)
  let c = Array::make(ncol, 0.0)
  for j in 0..<act.length() {
    a[j] = 1.0
    a[ncol + j] = costs[act[j]]
    c[j] = gs[act[j]]
  }
  a[act.length()] = 0.0
  a[ncol + act.length()] = 1.0
  c[act.length()] = 0.0
  let b = [1.0, budget]
  @ops.mk_lp(2, ncol, a, b, c)
}

///|
/// 列生成（world colgen 移植）：起始作用集 {a_select}；解 RMP → 對偶 y →
/// 全動作定價 rc_a = G_a − (y₀ + y₁·c_a)；最負 rc < −eps ⇒ 加列重解；
/// 最後以 @ops.e_colgen 出憑證。回傳 (LP 權重 x_for_act, act, 新增列數, gap)。
pub fn think_colgen(
  a_select : Int32,
  gs : Array[Double],
  costs : Array[Double],
  budget : Double,
) -> (Array[Double], Array[Int32], Int32, Double) {
  let n_act = gs.length()
  let act : Array[Int32] = [a_select]
  let mut added = 0
  let mut gap = 0.0
  let mut x_last : Array[Double] = [1.0]
  for _it in 0..<6 {
    let lp = think_rmp_lp(act, gs, costs, budget)
    let mut cheap = 0
    for j in 1..<act.length() {
      if costs[act[j]] < costs[act[cheap]] {
        cheap = j
      }
    }
    let r = @ops.cg_solve(lp, [cheap, act.length()], 32)
    gap = @ops.cg_duality_gap(lp, r)
    let y0 = r.y[0]
    let y1 = r.y[1]
    let mut best_rc = 0.0
    let mut best_a = -1
    for a in 0..<n_act {
      let mut in_act = false
      for j in 0..<act.length() {
        if act[j] == a {
          in_act = true
        }
      }
      if !in_act {
        let rc = gs[a] - (y0 + y1 * costs[a])
        if rc < best_rc - 1.0e-12 {
          best_rc = rc
          best_a = a
        }
      }
    }
    x_last = Array::make(act.length(), 0.0)
    for j in 0..<act.length() {
      x_last[j] = r.x[j]
    }
    if best_a < 0 || best_rc >= -1.0e-9 {
      break
    }
    act.push(best_a)
    added = added + 1
  }
  // 憑證：@ops.e_colgen 獨立重解（一致即 gap ≈ 0）
  let lp = think_rmp_lp(act, gs, costs, budget)
  let mut cheap = 0
  for j in 1..<act.length() {
    if costs[act[j]] < costs[act[cheap]] {
      cheap = j
    }
  }
  let (_eobj, _eopt, egap) = @ops.e_colgen(lp, [cheap, act.length()], 32)
  let gap_cert = if egap > gap { egap } else { gap }
  (x_last, act, added, gap_cert)
}

///|
/// 候選表面懲罰（同 decode.decoder_candidate_penalty 之式，讀 thinker ring）。
fn think_cand_penalty(t : Thinker, o : Int32) -> Double {
  let l = t.rlen
  if l == 0 {
    return 1.0
  }
  let mut pen = 1.0
  let last = t.ring[l - 1]
  if o == last {
    pen = pen * 0.25
    if l >= 2 && t.ring[l - 2] == last {
      pen = pen * 0.1
    }
  }
  if l >= 2 {
    let mut j = 0
    while j + 1 < l - 1 {
      if t.ring[j] == last && t.ring[j + 1] == o {
        pen = pen * 0.5
        break
      }
      j = j + 1
    }
  }
  if l >= 3 {
    let mut j = 0
    while j + 2 < l - 2 {
      if t.ring[j] == t.ring[l - 2] &&
        t.ring[j + 1] == t.ring[l - 1] &&
        t.ring[j + 2] == o {
        pen = pen * 0.25
        break
      }
      j = j + 1
    }
  }
  pen
}

///|
/// 全詞表混合權重（溫度 τ_a ＋ 表面懲罰；@fep.e_logtab 查表對數）。
fn think_mix_weights(
  t : Thinker,
  act : Array[Int32],
  mus : Array[Double],
  tau : Double,
) -> (Array[Double], Double) {
  let vs = t.dc.hd.vocab
  let w = Array::make(vs, 0.0)
  let ka = act.length()
  let mut s = 0.0
  for i in 0..<ka {
    let h = act[i]
    let mh = mus[i]
    if mh > 0.0 {
      for o in 0..<vs {
        let p = @markov.at(t.dc.hd.likes[h], 0, o)
        let lp = @fep.e_logtab(
          t.dc.hd.logtab,
          if p > 1.0e-300 {
            p
          } else {
            1.0e-300
          },
        )
        let q = @math.exp(lp / tau)
        w[o] = w[o] + mh * q
      }
    }
  }
  for o in 0..<vs {
    w[o] = w[o] * think_cand_penalty(t, o)
    s = s + w[o]
  }
  (w, s)
}

///|
/// 多步規劃＋矛盾回溯：對起始 token 規劃 n_plan 步（結果長度恰 n_plan）。
pub fn thinker_plan(
  t : Thinker,
  start_tok : Int32,
  n_plan : Int32,
) -> ThinkResult {
  let cfg = t.cfg
  decoder_reset(t.dc)
  think_ring_clear(t)
  t.streak = 0
  t.bt_left = cfg.max_backtracks
  t.acc_n = 0
  t.abs_n = 0
  t.cg_n = 0
  t.force = -1
  t.snaps = []
  for i in 0..<t.r_hist.length() {
    t.r_hist[i] = 0.0
  }
  let toks : Array[Int32] = []
  let acts : Array[Int32] = []
  let mut g_sum = 0.0
  let mut res_max = 0.0
  let mut surp_sum = 0.0
  let mut n_acc = 0
  let mut mu = decoder_state_mu(t.dc, start_tok)
  think_ring_push(t, start_tok)
  t.snaps.push(decoder_snapshot(t.dc, mu))
  let mut niter = 0
  while toks.length() < n_plan && niter < n_plan * 8 {
    niter = niter + 1
    // (a) 切片 Fep → 全動作 EFE 與成本
    let sl = build_slice_fep(t.dc, mu, t.dc.k_active, t.dc.k_tokens)
    let na = t.dc.temps.length()
    let gs = Array::make(na, 0.0)
    let costs = Array::make(na, 0.0)
    for a in 0..<na {
      gs[a] = @fep.e_gfe(sl.fep, a)
      costs[a] = (t.dc.temps[a] - 1.0).abs() * 10.0
    }
    let a_sel = @fep.select_g(sl.fep)
    // (b) 列生成（RMP → 定價 → 新列 → 憑證）
    let (xw, act_final, added, gap) = think_colgen(a_sel, gs, costs, cfg.budget)
    t.cg_n = t.cg_n + added
    t.lp_gap = gap
    let mut a = a_sel
    let mut bx = 0.0
    for j in 0..<act_final.length() {
      if xw[j] > bx {
        bx = xw[j]
        a = act_final[j]
      }
    }
    let g = gs[a]
    g_sum = g_sum + g
    // (c) 混合權重：w0 = 無懲罰混合（「正確」參照）；w = w0 × 表面懲罰
    let ka = sl.act.length()
    let mus_raw = Array::make(ka, 0.0)
    let mut mz = 0.0
    for i in 0..<ka {
      mus_raw[i] = mu[sl.act[i]]
      mz = mz + mus_raw[i]
    }
    if mz > 0.0 {
      for i in 0..<ka {
        mus_raw[i] = mus_raw[i] / mz
      }
    }
    let (w, s) = think_mix_weights(t, sl.act, mus_raw, t.dc.temps[a])
    // 無懲罰混合 w0（以同一 (act, mus, tau) 但不乘 penalty）：供「正確」argmax
    let vs = t.dc.hd.vocab
    let w0 = Array::make(vs, 0.0)
    for i in 0..<ka {
      let h = sl.act[i]
      let mh = mus_raw[i]
      if mh > 0.0 {
        for oo in 0..<vs {
          let pp = @markov.at(t.dc.hd.likes[h], 0, oo)
          let lp = @fep.e_logtab(
            t.dc.hd.logtab,
            if pp > 1.0e-300 {
              pp
            } else {
              1.0e-300
            },
          )
          w0[oo] = w0[oo] + mh * @math.exp(lp / t.dc.temps[a])
        }
      }
    }
    let mut z0 = 0.0
    for oo in 0..<vs {
      z0 = z0 + w0[oo]
    }
    if z0 > 0.0 {
      for oo in 0..<vs {
        w0[oo] = w0[oo] / z0
      }
    }
    // (d) 取樣（含強制替代）
    let mut o = 0
    let mut po = 1.0
    if s > 0.0 {
      for j in 0..<w.length() {
        w[j] = w[j] / s
      }
      if t.force >= 0 {
        o = t.force
        t.force = -1
      } else {
        o = sample_flat(w, vs, rng_u01(t.rng))
      }
      po = w[o]
    }
    let surp = -@math.ln(if po > 1.0e-300 { po } else { 1.0e-300 })
    surp_sum = surp_sum + surp
    // (e) 矛盾偵測：表面視窗 ＋ 層殘差 ＋ 驚奇度
    let ws = think_window_residual(t)
    let lr = decoder_layer_residual(t.dc)
    let lr_s = if lr.is_nan() || lr > 1.0 {
      1.0
    } else if lr < 0.0 {
      0.0
    } else {
      lr
    }
    if lr_s > res_max {
      res_max = lr_s
    }
    let sflag = ws >= cfg.tau_surf || lr_s > cfg.tau_layer || surp > cfg.surp_hi
    if sflag {
      t.streak = t.streak + 1
    } else {
      t.streak = 0
    }
    // (f) 矛盾回溯（連續 persist 步且仍有額度）：
    //     「正確」＝ 無懲罰混合 w0 之 argmax（模型自身最優預測）；
    //     餘量 margin = ln w0[alt] − ln w0[o]（nats）。
    //     回溯點 k：殘差歷史視窗 argmax（層殘差首超標處；自動定位）。
    let len = toks.length()
    if t.streak >= cfg.persist && t.bt_left > 0 && len >= 2 {
      let wback = if len < decoder_window() { len } else { decoder_window() }
      let mut jmax = len - 1
      let mut rmax = -1.0
      for j in 0..<wback {
        let idx = len - wback + j
        if t.r_hist[idx] >= rmax {
          rmax = t.r_hist[idx]
          jmax = idx
        }
      }
      let k = len - jmax
      // 正確替代：w0 之 argmax（排除 o 本身）
      let mut alt = 0
      let mut qmax = -1.0
      for j in 0..<vs {
        if j != o && w0[j] > qmax {
          qmax = w0[j]
          alt = j
        }
      }
      let w0o = if w0[o] > 1.0e-300 { w0[o] } else { 1.0e-300 }
      let margin = @math.ln(if qmax > 1.0e-300 { qmax } else { 1.0e-300 }) -
        @math.ln(w0o)
      if margin > cfg.tau_attr && k >= 1 && k <= len {
        // accept：截斷 k token、還原快照、強制下一步採正確 token
        t.acc_n = t.acc_n + 1
        t.bt_left = t.bt_left - 1
        for _ in 0..<k {
          let _ = toks.pop()
          let _ = acts.pop()
          think_ring_pop(t)
        }
        let nl = toks.length()
        if nl < t.snaps.length() {
          let sn = t.snaps[nl]
          t.snaps = t.snaps[:nl].to_owned()
          decoder_restore(t.dc, sn)
          mu = decoder_snapshot_mu(sn)
        }
        t.force = alt
        t.streak = 0
        continue
      } else {
        t.abs_n = t.abs_n + 1
        t.streak = 0
      }
    }
    // (f) 接受 token
    toks.push(o)
    acts.push(a)
    n_acc = n_acc + 1
    if toks.length() - 1 < t.r_hist.length() {
      t.r_hist[toks.length() - 1] = lr_s
    }
    // (g) 狀態遞推 → 快照
    mu = decoder_state_mu(t.dc, o)
    think_ring_push(t, o)
    t.snaps.push(decoder_snapshot(t.dc, mu))
  }
  let _ = n_acc
  let n = if toks.length() > 0 { toks.length().to_double() } else { 1.0 }
  ThinkResult::{
    toks,
    acts,
    g_mean: g_sum / n,
    res_max,
    surp_mean: surp_sum / n,
    backtracks: cfg.max_backtracks - t.bt_left,
    accept: t.acc_n,
    abstain: t.abs_n,
    colgen_cols: t.cg_n,
    lp_gap: t.lp_gap,
  }
}

///|
/// 快照中的 μ（淺拷貝防外部別名修改：直接回傳複本）。
fn decoder_snapshot_mu(sn : DecSnap) -> Array[Double] {
  Array::makei(sn.mu.length(), fn(i) { sn.mu[i] })
}
