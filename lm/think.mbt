///|
/// ================================================================
/// ⑨ <think> 主動推理閉環（第五輪：world/ 四機制移植進 LM 思考段）
/// ---------------------------------------------------------------
/// 把 world/main.mbt 的四機制移植到「思考段」生成：
///   (1) 多步規劃：每步以狀態 μ 建 active-set 切片 Fep，動作 a = 溫度列
///       （τ ∈ temps），G(a) = @fep.g_expect；以受限母問題 LP（@ops.cg_solve）
///       最小化 Σ G_a x_a、Σ x_a = 1、Σ cost_a x_a + s = B
///       （cost_a = |τ_a − 1|·10、B = budget）；定價 rc_a = G_a − (y₀ + y₁·c_a)
///       由 @ops.cg_solve 求解、@ops.cg_certificate_gap 出憑證；某動作非最優列且
///       rc < −eps 時加列（colgen_cols++）——world colgen 之移植。
///   (2) 矛盾偵測：
///         s 表面：sheaf 滑動視窗殘差（週期 1/2，@sheaf.fn_restrict/fn_eq）；
///         l 層殘差：@fep.g_expect 塌縮殘差（|G(a) − H(nu)|，切片 Fep）——此即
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
///   T-lm-think-4 colgen 憑證：原始、對偶、強對偶缺口皆 ≈ 0（@ops.cg_certificate_gap）。
/// ================================================================

///|
/// 思考段設定。
pub struct ThinkCfg {
  n_plan : Int32 // 規劃步數
  tau_layer : Double // 層殘差門檻
  tau_attr : Double // 回溯接受門檻（margin）
  tau_surf : Double // 表面視窗門檻（0.5 = 週期 1/2）
  surp_hi : Double // 驚奇度門檻（nats；採樣到低機率 token → 矛盾）
  persist : Int32 // 連續矛盾步數門檻
  max_backtracks : Int32 // 回溯上限
  budget : Double // LP 預算 B
  seed : UInt64
  trace_key : UInt64 // 憑證鏈金鑰（runtime 持有；預設僅供測試，生產應覆寫）
}

///|
/// 省略的參數取預設值；不合法的組合即中止。
pub fn ThinkCfg::ThinkCfg(
  n_plan~ : Int32 = 24,
  tau_layer~ : Double = 0.35,
  tau_attr~ : Double = 0.05,
  tau_surf~ : Double = 0.5,
  surp_hi~ : Double = 4.9,
  persist~ : Int32 = 2,
  max_backtracks~ : Int32 = 3,
  budget~ : Double = 0.5,
  seed~ : UInt64 = 20261215UL,
  trace_key~ : UInt64 = 20261222UL,
) -> ThinkCfg {
  guard n_plan >= 0 && persist >= 1 && max_backtracks >= 0 && budget >= 0.0 else {
    abort("ThinkCfg: need n_plan, max_backtracks, budget >= 0 and persist >= 1")
  }
  {
    n_plan,
    tau_layer,
    tau_attr,
    tau_surf,
    surp_hi,
    persist,
    max_backtracks,
    budget,
    seed,
    trace_key,
  }
}

///|
/// 思考段結果。
pub struct ThinkResult {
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
  surps : Array[Double] // 逐步單次採樣 NLL（原始序列，可非單調）
  surp_bests : Array[Double] // best-so-far Δ_r = min_{j≤r} surps[j]（回溯截斷同步回滾）
  trace_ok : Bool // 憑證鏈自驗（trace_verify 於 plan 尾執行）
}

///|
/// 思考者（閉環）。
pub struct Thinker {
  dc : Decoder
  cfg : ThinkCfg
  rng : Rng
  ring : Array[Int32] // 表面視窗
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
  mut trace : Array[TraceRec] // 憑證鏈（append-only；plain/approval/gated）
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
    trace: [],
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
  @ops.Lp(a~, b~, c~)
}

///|
/// 列生成（world colgen 移植）：起始作用集 {a_select}；解 RMP → 對偶 y →
/// 全動作定價 rc_a = G_a − (y₀ + y₁·c_a)；最負 rc < −eps ⇒ 加列重解；
/// 最後以 @ops.cg_certificate_gap 出憑證。回傳 (LP 權重 x_for_act, act, 新增列數, gap)。
/// a_select 超出預算時另納入最省動作使起始 RMP 可行；全部超支（LP 不可行）
/// 時回傳最省動作且 gap = 1.0e300（無憑證）。
pub fn think_colgen(
  a_select : Int32,
  gs : Array[Double],
  costs : Array[Double],
  budget : Double,
) -> (Array[Double], Array[Int32], Int32, Double) {
  let n_act = gs.length()
  let mut cheapest = 0
  for a in 1..<n_act {
    if costs[a] < costs[cheapest] {
      cheapest = a
    }
  }
  if !(costs[cheapest] <= budget) {
    return ([1.0], [cheapest], 0, 1.0e300)
  }
  let act : Array[Int32] = [a_select]
  if !(costs[a_select] <= budget) {
    act.push(cheapest)
  }
  let mut added = 0
  let mut gap = 0.0
  let mut x_last : Array[Double] = [1.0]
  // 每輪至多加一個新列，n_act 輪內必收斂（末輪不再加列）
  for _it in 0..<=n_act {
    let lp = think_rmp_lp(act, gs, costs, budget)
    let mut cheap = 0
    for j in 1..<act.length() {
      if costs[act[j]] < costs[act[cheap]] {
        cheap = j
      }
    }
    let r = @ops.cg_solve(lp, [cheap, act.length()], 32 + 2 * act.length())
    gap = @ops.cg_certificate_gap(lp, r)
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
  (x_last, act, added, gap)
}

///|
/// 全詞表混合權重（溫度 τ_a ＋ thinker 視窗表面懲罰；混合式同 decode）。
fn think_mix_weights(
  t : Thinker,
  act : Array[Int32],
  mus : Array[Double],
  tau : Double,
) -> (Array[Double], Double) {
  let (w, _) = full_mixture_weights(t.dc, act, mus, tau, false)
  let mut s = 0.0
  for o in 0..<w.length() {
    w[o] = w[o] * ring_penalty(t.ring, t.rlen, o)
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
  t.trace = []
  // 層殘差歷史依位置索引：長度須覆蓋本次 n_plan（可大於 cfg.n_plan）
  let hlen = if n_plan > cfg.n_plan { n_plan } else { cfg.n_plan }
  t.r_hist = Array::make(hlen + 8, 0.0)
  let toks : Array[Int32] = []
  let acts : Array[Int32] = []
  let gs_kept : Array[Double] = [] // 與 toks 同步（回溯時一併截斷）
  let surp_kept : Array[Double] = []
  let surp_bests : Array[Double] = [] // best-so-far Δ（與 surp_kept 同步截斷）
  let mut res_max = 0.0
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
      gs[a] = @fep.g_expect(sl.fep, a)
      costs[a] = (t.dc.temps[a] - 1.0).abs() * 10.0
    }
    // 一把尺：同一 g_expect 泛函打分 → 共享 argmin（修 g_expect 塌縮分歧，§7）
    let av = Array::make(na, true)
    let a_sel = one_scale_pick(gs, av)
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
    let (w0, z0) = full_mixture_weights(
      t.dc,
      sl.act,
      mus_raw,
      t.dc.temps[a],
      false,
    )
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
    let surp = -@math.ln(if po <= 1.0e-300 { 1.0e-300 } else { po })
    // (e) 矛盾偵測：表面視窗 ＋ 層殘差 ＋ 驚奇度
    let ws = ring_window_residual(t.ring, t.rlen)
    let lr = decoder_layer_residual(t.dc)
    let lr_s = if lr.is_nan() || lr > 1.0 {
      1.0
    } else if lr < 0.0 {
      0.0
    } else {
      lr
    }
    if lr_s > res_max || lr_s.is_nan() {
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
      let w0o = if w0[o] <= 1.0e-300 { 1.0e-300 } else { w0[o] }
      let margin = @math.ln(if qmax <= 1.0e-300 { 1.0e-300 } else { qmax }) -
        @math.ln(w0o)
      if margin > cfg.tau_attr && k >= 1 && k <= len {
        // accept：截斷 k token、還原快照、強制下一步採正確 token
        t.acc_n = t.acc_n + 1
        t.bt_left = t.bt_left - 1
        // 憑證鏈：核准（margin > tau_attr；payload = margin µ罩位）→
        // 受閘回溯（kind 3 緊接 kind 2，閘規則由 trace_verify 驗）
        trace_append(
          t.trace,
          cfg.trace_key,
          t.trace.length(),
          3,
          (margin * 1000000.0).to_int(),
        )
        trace_append(t.trace, cfg.trace_key, t.trace.length(), 2, jmax)
        for _ in 0..<k {
          let _ = toks.pop()
          let _ = acts.pop()
          let _ = gs_kept.pop()
          let _ = surp_kept.pop()
          let _ = surp_bests.pop()
        }
        // 視窗為滑動截斷：由起始 token 與保留序列重建
        think_ring_clear(t)
        think_ring_push(t, start_tok)
        for tk in toks {
          think_ring_push(t, tk)
        }
        // snaps[j] = j 個 token 後之態：保留 0..nl
        let nl = toks.length()
        let sn = t.snaps[nl]
        t.snaps = t.snaps[:nl + 1].to_owned()
        decoder_restore(t.dc, sn)
        mu = decoder_snapshot_mu(sn)
        t.force = alt
        t.streak = 0
        continue
      } else {
        t.abs_n = t.abs_n + 1
        t.streak = 0
        trace_append(t.trace, cfg.trace_key, t.trace.length(), 1, 0)
      }
    }
    // (f) 接受 token
    toks.push(o)
    acts.push(a)
    gs_kept.push(g)
    surp_kept.push(surp)
    // best-so-far Δ_r = min_{j≤r} surps[j]（回溯 pop 同步回滾）
    let prev_b = if surp_bests.length() > 0 {
      surp_bests[surp_bests.length() - 1]
    } else {
      surp
    }
    surp_bests.push(if prev_b < surp { prev_b } else { surp })
    t.r_hist[toks.length() - 1] = lr_s
    trace_append(t.trace, cfg.trace_key, t.trace.length(), 1, o)
    // (g) 語法狀態推進 → 狀態遞推 → 快照（快照含 gstate，回溯一併回滾）
    decoder_observe(t.dc, o)
    mu = decoder_state_mu(t.dc, o)
    think_ring_push(t, o)
    t.snaps.push(decoder_snapshot(t.dc, mu))
  }
  let n = if toks.length() > 0 { toks.length().to_double() } else { 1.0 }
  let mut g_sum = 0.0
  let mut surp_sum = 0.0
  for i in 0..<toks.length() {
    g_sum = g_sum + gs_kept[i]
    surp_sum = surp_sum + surp_kept[i]
  }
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
    surps: surp_kept,
    surp_bests,
    trace_ok: trace_verify(t.trace, cfg.trace_key),
  }
}

///|
/// 快照中的 μ（淺拷貝防外部別名修改：直接回傳複本）。
fn decoder_snapshot_mu(sn : DecSnap) -> Array[Double] {
  Array::makei(sn.mu.length(), fn(i) { sn.mu[i] })
}
