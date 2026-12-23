///|
/// ================================================================
/// ⑥ 解碼器 v3（第四輪）：leaky 狀態遞推 × sheaf 滑動視窗檢查 × g_expect
/// ---------------------------------------------------------------
/// 生成模型＝範疇3 的主動推論 bandit 實例：
///   狀態 s ∈ {0..H−1}、結果 o ∈ {0..V−1}（token）、動作 a ∈ {0..A−1}
///   （解碼溫度列；A=5，τ ∈ {0.9,0.95,1.0,1.1,1.25}）。
/// 第四輪變更（對照 v2 的 mu := gate(token) 單詞回饋）：
///   (1) 狀態遞推：u = gate(token) → StateDyn 一步（leaky 遺忘因子 ρ、
///       慢層 ρ₂、過渡回饋 γ；OpenSys 串聯＋BSR）：mu = state_step(dyn,u)。
///       即「多詞上下文狀態」——前文以指數遺忘留在 μ 中。
///   (2) sheaf 滑動視窗檢查（reward）：最近 WH=8 個生成 token 形成視窗；
///       以函式層截面（token id 序列）比對「移位視窗」：
///         fn_restrict 取重疊段（[1..L−1] vs [0..L−2]）→ fn_eq 判等；
///         等 ⇒ 週期 1（同 token/空白洪泛）或週期 2（ABAB 重複片語）。
///       採樣前對候選 o 施加乘法懲罰（decoder_candidate_penalty）：
///         o == 前一 token → ×0.25；連續三同 → 再 ×0.1；
///         視窗內已出現同 bigram → ×0.5；同 trigram → ×0.25。
///       懲罰後重新歸一，再以逆 CDF 採樣（penalties/floods 計數於 Decoder）。
///   (3) active-set g_expect：H=256 全量 @fep.g_expect 每次 ~125ms（過慢）；
///       每步取 μ 的 top-k 狀態（k=16）與 q 的 top-K 結果（K=256）切片，
///       在切片 Fep 上呼叫 @fep.select_g / g_expect / g_collapse_residual /
///       predict_out（精確推斷塌縮 G = H(Q_slice)）；並回報捕獲質量。
///   (4) decoder_consistency 亦以切片 Fep 檢查 c1–c4（小模型切片=全量）。
/// 不變量（decode_test.mbt）：
///   T-lm-dec-1 建構：Fep 形狀正確、溫度核為隨機矩陣（切片）。
///   T-lm-dec-2 一致性：c1 隨機、c2 塌縮殘差、c3 分解殘差皆≈0。
///   T-lm-dec-3 Monte Carlo 自檢：經驗驚奇度均值與 g_expect 相符（z ≤ 5σ）。
///   T-lm-dec-4 生成：token/動作在範圍、塌縮殘差小、G>0。
///   T-lm-dec-5 確定性：同種子同序列；不同種子有差異。
///   T-lm-dec-6 sheaf 視窗：週期序列殘差 1.0／0.5；懲罰降低重複率。
///   T-lm-dec-7 leaky 狀態：連續兩 token 的 μ 不同（記憶存在），
///               且 state_reset 後重現初態（決定性）。
///   SSM 路徑：reset 回到建構時的 SSM 狀態；門控驚奇度用 surp_head。
/// ================================================================

///|
/// 解碼器（第四輪）。
pub struct Decoder {
  fep : @fep.Fep // 模板 Fep（mu = mu0；完整 H×V×A 溫度核）
  hd : Head
  temps : Array[Double]
  gate : @markov.Kernel // V×H 軟門控（token → 狀態分佈）
  mu0 : Array[Double] // 1×H 長期狀態分佈
  rng : Rng
  stdyn : StateDyn // leaky 級聯上下文狀態
  ring : Array[Int32] // sheaf 視窗（最近 WH 個 token；最近在後）
  mut ring_len : Int32
  mut penalties : Int32 // 觸發 sheaf 懲罰的次數
  mut floods : Int32 // 視窗殘差 ≥ 1 的次數（週期 1）
  k_active : Int32 // active-set 狀態數（0 = 全量）
  k_tokens : Int32 // active-set 結果數（0 = 全量）
  mut ssm : Ssm5? // 第五輪：驚奇度門控 SSM（Some 時取代 stdyn 遞推）
  mut mu_cur : Array[Double] // 當前狀態分佈（供驚奇度評估）
  surp_hd : Head // SSM 門控驚奇度所用的頭（須與訓練時一致；預設 = hd）
  ssm0 : Ssm5? // 建構時的 SSM 狀態副本（decoder_reset 還原用）
  // —— 引用白名單 W_t ＋語法狀態（decoder_enable_whitelist 啟用；預設關）——
  mut wl_on : Bool // 採樣前硬過濾開關（W_t 引用白名單層，§6.4）
  mut mask_on : Bool // ModelActionMask 疊層（§6.2 結構閘＋文法第二道閘，預設關）
  mut wl_base : Array[Bool] // 靜態閘（§6.2：unk/pad/bos/sep/system 與
  //                          注入專屬 <|information|>/<|tool_result|> 開永 false）
  mut wl_g : Grammar? // ZDD 語法（13 態合法狀態族）
  mut wl_spec : Array[String] // special id → 字面（非 special 為佔位 ""）
  mut wl_sb0 : Int32 // special 起始 id（chars+merges）
  mut gstate : Int32 // 目前語法狀態（位元遮罩；0 = ∅）
}

///|
/// 解碼器狀態快照（<think> 回溯用）。
pub struct DecSnap {
  mu : Array[Double]
  xf : Array[Double]
  xs : Array[Double]
  ssm : Ssm5?
  ring : Array[Int32]
  ring_len : Int32
  gstate : Int32 // 語法狀態（回溯一併回滾）
}

///|
/// sheaf 視窗長度（滑動多步）。
pub fn decoder_window() -> Int32 {
  8
}

///|
/// 建構解碼器（預設 leaky 動力學：ρ=0.1、mix=0.1 單層）。
pub fn decoder_new(
  hd : Head,
  gate : @markov.Kernel,
  mu0 : Array[Double],
  temps : Array[Double],
  seed : UInt64,
) -> Decoder {
  let sd = state_dyn_plain(hd.hsz, 0.1, 0.1)
  decoder_new_dyn(hd, gate, mu0, temps, seed, sd, 0, 0)
}

///|
/// 建構解碼器（指定 StateDyn；k_active/k_tokens 為 active-set 上限，0=全量）。
pub fn decoder_new_dyn(
  hd : Head,
  gate : @markov.Kernel,
  mu0 : Array[Double],
  temps : Array[Double],
  seed : UInt64,
  sd : StateDyn,
  k_active : Int32,
  k_tokens : Int32,
) -> Decoder {
  let hs = hd.hsz
  let vs = hd.vocab
  // pref（1×V）= unigram p1
  let pref_row = Array::make(vs, 0.0)
  let mut pz = 0.0
  for o in 0..<vs {
    let v = @math.exp(hd.log_p1[o])
    pref_row[o] = v
    pz = pz + v
  }
  for o in 0..<vs {
    pref_row[o] = pref_row[o] / pz
  }
  let pref = @markov.Kernel::flat(rows=1, cols=vs, pref_row)
  // 溫度核 likes_a[h][o] ∝ likes[h][o]^(1/τ)（行歸一）
  let likes_a : Array[@markov.Kernel] = []
  for t in 0..<temps.length() {
    let tau = temps[t]
    let buf = Array::make(hs * vs, 0.0)
    for h in 0..<hs {
      let mut z = 0.0
      for o in 0..<vs {
        let p = @markov.at(hd.likes[h], 0, o)
        let q = @math.exp(
          @math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p }) / tau,
        )
        buf[h * vs + o] = q
        z = z + q
      }
      for o in 0..<vs {
        buf[h * vs + o] = buf[h * vs + o] / z
      }
    }
    likes_a.push(@markov.Kernel::flat(rows=hs, cols=vs, buf))
  }
  let mu_k = @markov.Kernel::flat(rows=1, cols=hs, mu0)
  let fep = @fep.Fep(prior=mu_k, likes=likes_a, pref~)
  Decoder::{
    fep,
    hd,
    temps,
    gate,
    mu0,
    rng: rng_new(seed),
    stdyn: sd,
    ring: Array::make(decoder_window(), 0),
    ring_len: 0,
    penalties: 0,
    floods: 0,
    k_active,
    k_tokens,
    ssm: None,
    mu_cur: Array::makei(hs, fn(i) { mu0[i] }),
    surp_hd: hd,
    ssm0: None,
    wl_on: false,
    mask_on: false,
    wl_base: [],
    wl_g: None,
    wl_spec: [],
    wl_sb0: 0,
    gstate: 0,
  }
}

///|
/// 由 gate 取 token 的狀態分佈 u（1×H，歸一）。
pub fn decoder_gate_vec(dc : Decoder, tok : Int32) -> Array[Double] {
  let out = Array::make(dc.hd.hsz, 0.0)
  let mut z = 0.0
  for h in 0..<dc.hd.hsz {
    let g = @markov.at(dc.gate, tok, h)
    out[h] = g
    z = z + g
  }
  if z > 0.0 {
    for h in 0..<dc.hd.hsz {
      out[h] = out[h] / z
    }
  }
  out
}

///|
/// 狀態遞推一步：u = gate(tok) → μ（leaky＋級聯＋過渡回饋）。
/// 第五輪：若 dc.ssm 存在，改以驚奇度門控 SSM（多層堆疊＋槽庫）遞推；
/// 驚奇度 surp = −ln Σ_h μ_cur[h]·surp_hd.likes[h][tok]（@fep.surprisal 同式）。
pub fn decoder_state_mu(dc : Decoder, tok : Int32) -> Array[Double] {
  let u = decoder_gate_vec(dc, tok)
  match dc.ssm {
    Some(s) => {
      let hs = dc.hd.hsz
      let mut p = 0.0
      for h in 0..<hs {
        let mh = dc.mu_cur[h]
        if mh > 0.0 {
          p = p + mh * @markov.at(dc.surp_hd.likes[h], 0, tok)
        }
      }
      let surp = -@math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p })
      let mu = ssm5_step(s, u, surp)
      dc.mu_cur = Array::makei(hs, fn(i) { mu[i] })
      mu
    }
    None => {
      let mu = state_step(dc.stdyn, u)
      dc.mu_cur = Array::makei(dc.hd.hsz, fn(i) { mu[i] })
      mu
    }
  }
}

///|
/// 以驚奇度門控 SSM 建解碼器（第五輪）：取代固定 leaky 的 stdyn 遞推。
/// ssm 的現有狀態即初態（可為訓練段末的暖啟動）；decoder_reset 回到此狀態。
/// surp_head 為門控驚奇度所用的頭：SSM 以哪個頭的驚奇度訓練，就該傳哪個
/// （lm5_pretrain 用 head1）。
pub fn decoder_new_ssm(
  hd : Head,
  gate : @markov.Kernel,
  mu0 : Array[Double],
  temps : Array[Double],
  seed : UInt64,
  ssm : Ssm5,
  k_active : Int32,
  k_tokens : Int32,
  surp_head~ : Head = hd,
) -> Decoder {
  if surp_head.hsz != hd.hsz || surp_head.vocab != hd.vocab {
    abort("decoder_new_ssm: surp_head shape mismatch")
  }
  let sd = state_dyn_plain(hd.hsz, 0.1, 0.1)
  let dc = decoder_new_dyn(hd, gate, mu0, temps, seed, sd, k_active, k_tokens)
  { ..dc, ssm: Some(ssm), surp_hd: surp_head, ssm0: Some(ssm5_clone(ssm)), }
}

///|
/// 狀態快照：捕獲 μ、stdyn 快慢狀態、SSM 克隆、表面視窗（回溯還原用）。
pub fn decoder_snapshot(dc : Decoder, mu : Array[Double]) -> DecSnap {
  let hs = dc.hd.hsz
  DecSnap::{
    mu: Array::makei(hs, fn(i) { mu[i] }),
    xf: Array::makei(hs, fn(i) { dc.stdyn.xf[i] }),
    xs: Array::makei(hs, fn(i) { dc.stdyn.xs[i] }),
    ssm: match dc.ssm {
      Some(s) => Some(ssm5_clone(s))
      None => None
    },
    ring: Array::makei(dc.ring.length(), fn(i) { dc.ring[i] }),
    ring_len: dc.ring_len,
    gstate: dc.gstate,
  }
}

///|
/// 狀態還原：把快照寫回解碼器（ssm 以克隆還原，避免別名共享）。
pub fn decoder_restore(dc : Decoder, sn : DecSnap) -> Unit {
  let hs = dc.hd.hsz
  for i in 0..<hs {
    dc.stdyn.xf[i] = sn.xf[i]
    dc.stdyn.xs[i] = sn.xs[i]
    dc.mu_cur[i] = sn.mu[i]
  }
  match sn.ssm {
    Some(s) => dc.ssm = Some(ssm5_clone(s))
    None => dc.ssm = None
  }
  for i in 0..<dc.ring.length() {
    dc.ring[i] = if i < sn.ring.length() { sn.ring[i] } else { 0 }
  }
  dc.gstate = sn.gstate
  dc.ring_len = sn.ring_len
}

///|
/// 層殘差（第五輪）：SSM 路徑 = ssm.last_res（½‖acc − u‖₁，層殘差能量）；
/// 舊路徑 = ½‖xf − xs‖₁（快慢層分歧）。
pub fn decoder_layer_residual(dc : Decoder) -> Double {
  match dc.ssm {
    Some(s) => s.last_res
    None => {
      let hs = dc.hd.hsz
      let mut d = 0.0
      for i in 0..<hs {
        d = d + (dc.stdyn.xf[i] - dc.stdyn.xs[i]).abs()
      }
      d * 0.5
    }
  }
}

///|
/// 重設解碼器狀態（dyn 狀態、sheaf 視窗與計數）。
/// SSM 回到建構時的狀態（decoder_new_ssm）；其他情況清零。
pub fn decoder_reset(dc : Decoder) -> Unit {
  state_reset(dc.stdyn)
  match dc.ssm0 {
    Some(s0) => dc.ssm = Some(ssm5_clone(s0))
    None =>
      match dc.ssm {
        Some(s) => ssm5_reset(s)
        None => ()
      }
  }
  for i in 0..<dc.hd.hsz {
    dc.mu_cur[i] = dc.mu0[i]
  }
  dc.ring_len = 0
  dc.penalties = 0
  dc.floods = 0
  dc.gstate = 0 // 語法狀態回 ∅
  for i in 0..<dc.ring.length() {
    dc.ring[i] = 0
  }
}

///|
/// 推入一個 token 至 sheaf 視窗（滑動；最近在後）。
pub fn decoder_ring_push(dc : Decoder, tok : Int32) -> Unit {
  let w = decoder_window()
  if dc.ring_len < w {
    dc.ring[dc.ring_len] = tok
    dc.ring_len = dc.ring_len + 1
  } else {
    for i in 1..<w {
      dc.ring[i - 1] = dc.ring[i]
    }
    dc.ring[w - 1] = tok
  }
}

///|
/// sheaf 視窗殘差（函式層截面 + 限制 + 判等）：
///   截面 s_i = tok_i + 1（實數編碼）於視窗位置；
///   限制 rA = fn_restrict(s, all, tail)（位置 1..L−1）；
///   移位截面 t_i = tok_{i−1}+1 → rB = fn_restrict(t, all, tail)；
///   fn_eq(rA, rB) ⇒ 週期 1（同 token 洪泛）→ 回傳 1.0；
///   再比位置 2..L−1（位移 2）⇒ 週期 2（ABAB）→ 0.5；否則 0。
pub fn decoder_window_residual(dc : Decoder) -> Double {
  ring_window_residual(dc.ring, dc.ring_len)
}

///|
/// 視窗殘差本體（ring 前 l 項有效；解碼器與思考段共用）。
fn ring_window_residual(ring : Array[Int32], l : Int32) -> Double {
  if l < 3 {
    return 0.0
  }
  let w = decoder_window()
  let mask_all = (1 << l) - 1
  let sec = Array::make(w, 0.0)
  let sh1 = Array::make(w, 0.0)
  let sh2 = Array::make(w, 0.0)
  for i in 0..<l {
    sec[i] = (ring[i] + 1).to_double()
    if i >= 1 {
      sh1[i] = (ring[i - 1] + 1).to_double()
    }
    if i >= 2 {
      sh2[i] = (ring[i - 2] + 1).to_double()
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
/// 候選 token 的 sheaf 懲罰係數（乘法，≤ 1.0）：
///   立即重複 o==last → ×0.25；三連相同 → 再 ×0.1；
///   視窗內同 bigram 已出現 → ×0.5；同 trigram 已出現 → ×0.25。
pub fn decoder_candidate_penalty(dc : Decoder, o : Int32) -> Double {
  ring_penalty(dc.ring, dc.ring_len, o)
}

///|
/// 懲罰本體（ring 前 l 項有效；解碼器與思考段共用）。
/// bigram／trigram 之「已出現」僅排除以 ring[l−1] 結尾之最近一組。
fn ring_penalty(ring : Array[Int32], l : Int32, o : Int32) -> Double {
  if l == 0 {
    return 1.0
  }
  let mut pen = 1.0
  let last = ring[l - 1]
  if o == last {
    pen = pen * 0.25
    if l >= 2 && ring[l - 2] == last {
      pen = pen * 0.1
    }
  }
  // bigram (last, o) 是否在視窗較早位置出現
  if l >= 2 {
    let mut j = 0
    while j + 1 < l - 1 {
      if ring[j] == last && ring[j + 1] == o {
        pen = pen * 0.5
        break
      }
      j = j + 1
    }
  }
  // trigram (ring[l−2], ring[l−1], o) 是否已出現
  if l >= 3 {
    let mut j = 0
    while j + 2 < l - 1 {
      if ring[j] == ring[l - 2] &&
        ring[j + 1] == ring[l - 1] &&
        ring[j + 2] == o {
        pen = pen * 0.25
        break
      }
      j = j + 1
    }
  }
  pen
}

///|
/// 對扁平陣列前 n 項以 CDF 逆變換採樣。
fn sample_flat(w : Array[Double], n : Int32, u : Double) -> Int32 {
  let mut acc = 0.0
  let mut last = 0
  for j in 0..<n {
    let p = w[j]
    if p > 0.0 {
      acc = acc + p
      last = j
      if u < acc {
        return j
      }
    }
  }
  last
}

///|
/// 取 mu（長 H）的 top-k 索引（降序；平手取小 id）。
fn topk_indices(v : Array[Double], k : Int32) -> Array[Int32] {
  let n = v.length()
  let idx = Array::makei(n, fn(i) { i })
  idx.sort_by(fn(a, b) {
    if v[a] > v[b] {
      -1
    } else if v[a] < v[b] {
      1
    } else {
      a - b
    }
  })
  let kk = if k < n { k } else { n }
  Array::makei(kk, fn(i) { idx[i] })
}

///|
/// active-set 切片 Fep：μ 的 top-k 狀態 × q 的 top-K 結果。
/// 回傳 (fep, act_states, tok_list, q_slice)。
pub struct SliceFep {
  fep : @fep.Fep
  act : Array[Int32]
  toks : Array[Int32]
}

///|
pub fn build_slice_fep(
  dc : Decoder,
  mu : Array[Double],
  k_act : Int32,
  k_tok : Int32,
) -> SliceFep {
  let hs = dc.hd.hsz
  let vs = dc.hd.vocab
  let ka = if k_act <= 0 || k_act > hs { hs } else { k_act }
  let act = topk_indices(mu, ka)
  // 狀態切片正規化
  let mus = Array::make(ka, 0.0)
  let mut mz = 0.0
  for i in 0..<ka {
    mus[i] = mu[act[i]]
    mz = mz + mus[i]
  }
  if mz > 0.0 {
    for i in 0..<ka {
      mus[i] = mus[i] / mz
    }
  }
  // 結果切片：以基礎混合 q0 = Σ_h mus[h]·likes[h][o] 取 top-K
  let q0 = Array::make(vs, 0.0)
  for i in 0..<ka {
    let h = act[i]
    let w = mus[i]
    if w > 0.0 {
      for o in 0..<vs {
        q0[o] = q0[o] + w * @markov.at(dc.hd.likes[h], 0, o)
      }
    }
  }
  let kt = if k_tok <= 0 || k_tok > vs { vs } else { k_tok }
  let tk = topk_indices(q0, kt)
  // 切片核：mu'、likes_a'（每動作 k×kt，溫度硬化並行歸一）、pref'
  let mu_k = @markov.Kernel::flat(rows=1, cols=ka, mus)
  let na = dc.temps.length()
  let likes_sl : Array[@markov.Kernel] = []
  for a in 0..<na {
    let tau = dc.temps[a]
    let buf = Array::make(ka * kt, 0.0)
    for i in 0..<ka {
      let h = act[i]
      let mut z = 0.0
      for j in 0..<kt {
        let o = tk[j]
        let p = @markov.at(dc.hd.likes[h], 0, o)
        let q = @math.exp(
          @math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p }) / tau,
        )
        buf[i * kt + j] = q
        z = z + q
      }
      for j in 0..<kt {
        buf[i * kt + j] = buf[i * kt + j] / z
      }
    }
    likes_sl.push(@markov.Kernel::flat(rows=ka, cols=kt, buf))
  }
  let pref_row = Array::make(kt, 0.0)
  let mut pz = 0.0
  for j in 0..<kt {
    let v = @math.exp(dc.hd.log_p1[tk[j]])
    pref_row[j] = v
    pz = pz + v
  }
  for j in 0..<kt {
    pref_row[j] = pref_row[j] / pz
  }
  let pref = @markov.Kernel::flat(rows=1, cols=kt, pref_row)
  let fep = @fep.Fep(prior=mu_k, likes=likes_sl, pref~)
  SliceFep::{ fep, act, toks: tk, }
}

///|
/// 啟用引用白名單 `W_t` ＋語法硬過濾（§6.2/§6.4 生產接線；預設關閉，
/// 由生產入口 `train/main` 呼叫）。靜態閘：`<unk>`/`<|pad|>`/`<|bos|>`/
/// `<|sep|>`/`<|system|>` 永遮；`<|information|>`/`<|tool_result|>` 開關
/// 只准 runtime 注入（模型不得自產）；其餘 special 依 ZDD 13 態文法
/// 逐狀態判定，普通 token 恆真。
fn build_action_legality(dc : Decoder, b : BpeModel) -> Unit {
  let g = grammar_new()
  let sb0 = b.chars.length() + b.merges.length()
  let vs = dc.hd.vocab
  let base = Array::make(vs, true)
  let spec : Array[String] = []
  for s in b.specials {
    spec.push(s)
  }
  let unk_id = sb0 + b.specials.length()
  if unk_id < vs {
    base[unk_id] = false // <unk> 不入輸出（§5.1；修洞 1）
  }
  for i in 0..<b.specials.length() {
    let s = b.specials[i]
    if s == "<|pad|>" ||
      s == "<|bos|>" ||
      s == "<|sep|>" ||
      s == "<|system|>" ||
      s == "<|information|>" ||
      s == "<|tool_result|>" {
      if sb0 + i < vs {
        base[sb0 + i] = false // 靜態閘＋注入專屬開（修洞 2）
      }
    }
  }
  dc.wl_base = base
  dc.wl_g = Some(g)
  dc.wl_spec = spec
  dc.wl_sb0 = sb0
  dc.gstate = 0
}

///|
/// 啟用引用白名單 `W_t` 層（§6.4；預設關，生產入口呼叫）：無引用 KB 時
/// `W_t` 退化為合法集（不放行外來引用），過濾掛 `full_mixture_weights` 末端。
pub fn decoder_enable_whitelist(dc : Decoder, b : BpeModel) -> Unit {
  build_action_legality(dc, b)
  dc.wl_on = true
}

///|
/// 啟用 ModelActionMask 疊層（§6.2；與 `W_t` 分層、生產恆開）：靜態結構閘
/// （`<unk>`/`<|pad|>`/`<|bos|>`/`<|sep|>`/`<|system|>` 永遮；`<|information|>`/
/// `<|tool_result|>` 開關只准 runtime 注入）＋ ZDD 13 態文法第二道閘，
/// 於採樣前硬過濾（`full_mixture_weights`）與語法推進（`decoder_observe`）
/// 生效。兩層共用合法集儲存，可獨立開關供消融（T-lkri-6 機制開關）。
pub fn decoder_enable_action_mask(dc : Decoder, b : BpeModel) -> Unit {
  build_action_legality(dc, b)
  dc.mask_on = true
}

///|
/// 各自開關兩層過濾（消融用）；合法集須已由 `decoder_enable_*` 建好。
pub fn Decoder::set_filters(
  self : Decoder,
  whitelist~ : Bool,
  mask~ : Bool,
) -> Unit {
  self.wl_on = whitelist
  self.mask_on = mask
}

///|
/// 目前狀態的候選白名單 `W_t`：靜態閘 ∧（special 依 `grammar_step`、
/// 普通 token 恆真）。
pub fn decoder_whitelist(dc : Decoder) -> Array[Bool] {
  let vs = dc.hd.vocab
  let out = Array::make(vs, true)
  for i in 0..<vs {
    if !dc.wl_base[i] {
      out[i] = false
    }
  }
  match dc.wl_g {
    Some(g) => {
      let i0 = dc.wl_sb0
      for i in i0..<(i0 + dc.wl_spec.length()) {
        if i < vs && out[i] {
          if grammar_step(g, dc.gstate, dc.wl_spec[i - i0]) < 0 {
            out[i] = false
          }
        }
      }
    }
    None => ()
  }
  out
}

///|
/// 引用白名單硬過濾（§6.4 生產函式，T-lkri-2 驗）：非 `W_t` 候選置 0、
/// 過濾後分佈歸一；過濾質量全 0（退化）→ 白名單均勻；白名單為空 →
/// 全 0（呼叫端防禦，不得靜默放行外來引用）。
pub fn whitelist_filter(
  w : Array[Double],
  allowed : Array[Bool],
) -> Array[Double] {
  let n = w.length()
  let out = Array::make(n, 0.0)
  let mut z = 0.0
  for i in 0..<n {
    if allowed[i] {
      out[i] = w[i]
      z = z + w[i]
    }
  }
  if z > 0.0 {
    for i in 0..<n {
      out[i] = out[i] / z
    }
  } else {
    let mut c = 0
    for i in 0..<n {
      if allowed[i] {
        c = c + 1
      }
    }
    if c > 0 {
      let u = 1.0 / c.to_double()
      for i in 0..<n {
        if allowed[i] {
          out[i] = u
        }
      }
    }
  }
  out
}

///|
/// 採樣後推進語法狀態（僅 special；由白名單保證合法，非法不寫）。
pub fn decoder_observe(dc : Decoder, tok : Int32) -> Unit {
  if !dc.wl_on && !dc.mask_on {
    return
  }
  let i0 = dc.wl_sb0
  if tok >= i0 && tok < i0 + dc.wl_spec.length() {
    match dc.wl_g {
      Some(g) => {
        let ns = grammar_step(g, dc.gstate, dc.wl_spec[tok - i0])
        if ns >= 0 {
          dc.gstate = ns
        }
      }
      None => ()
    }
  }
}

///|
/// 一把尺政策（T-lkri-4 生產函式）：所有候選以**同一 G 泛函**
/// （`@fep.g_expect`，Risk+Amb 同量綱）打分後共享 argmin；平手取最小索引；
/// 不可用動作即使最低也不選；全不可用 → Abstain(5)。
pub fn one_scale_pick(g : Array[Double], avail : Array[Bool]) -> Int32 {
  let mut best = -1
  let mut bv = 0.0
  for i in 0..<g.length() {
    if avail[i] {
      if best < 0 || g[i] < bv {
        best = i
        bv = g[i]
      }
    }
  }
  if best < 0 {
    5
  } else {
    best
  }
}

///|
/// 由切片狀態與動作 a 產生全詞表取樣分佈（未歸一；經 sheaf 懲罰後採樣用）。
/// w[o] = Σ_{i<ka} mus[i]·exp(ln likes[act_i][o]/τ_a)·penalty(o)。
/// `wl_on` 時末端接白名單硬過濾（歸一後回傳，元素和=1 或退化均勻）。
/// 回傳 (weights, 元素和)。
fn full_mixture_weights(
  dc : Decoder,
  act : Array[Int32],
  mus_raw : Array[Double],
  tau : Double,
  apply_sheaf : Bool,
) -> (Array[Double], Double) {
  let vs = dc.hd.vocab
  let w = Array::make(vs, 0.0)
  let ka = act.length()
  let mut s = 0.0
  for i in 0..<ka {
    let h = act[i]
    let mh = mus_raw[i]
    if mh > 0.0 {
      for o in 0..<vs {
        let p = @markov.at(dc.hd.likes[h], 0, o)
        let q = @math.exp(
          @math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p }) / tau,
        )
        w[o] = w[o] + mh * q
      }
    }
  }
  for o in 0..<vs {
    if apply_sheaf {
      w[o] = w[o] * decoder_candidate_penalty(dc, o)
    }
    s = s + w[o]
  }
  if dc.wl_on || dc.mask_on {
    // 採樣前硬過濾：ModelActionMask 疊層 ∧ W_t 白名單層（§6.2/§6.4）
    let fw = whitelist_filter(w, decoder_whitelist(dc))
    let mut fs = 0.0
    for o in 0..<vs {
      fs = fs + fw[o]
    }
    return (fw, fs)
  }
  (w, s)
}

///|
/// 取樣式生成 n 步：
///   每步（a）μ 由 leaky 狀態遞推持有；
///        （b）active-set Fep → 同一 g_expect 打分＋one_scale_pick 選溫度
///             動作 a（一把尺；修 g_expect 塌縮分歧）、g_collapse_residual 檢查；
///        （c）全詞表混合 + sheaf 視窗懲罰 →（wl_on 時白名單硬過濾）
///             → 逆 CDF 採樣 o；
///        （d）μ ← state_step(gate(o))（自我一致：生成即再編碼）；
///        （e）推入 sheaf 視窗、語法狀態 decoder_observe 推進。
/// 回傳 (token 序列, 動作序列, 平均 G, 最大塌縮殘差, 平均驚奇度)。
pub fn decoder_generate(
  dc : Decoder,
  start_tok : Int32,
  n : Int32,
) -> (Array[Int32], Array[Int32], Double, Double, Double) {
  decoder_reset(dc)
  let toks : Array[Int32] = []
  let acts : Array[Int32] = []
  let mut g_sum = 0.0
  let mut c2_max = 0.0
  let mut surp_sum = 0.0
  // 初態：起點 token 的門控經狀態遞推
  let mut mu = decoder_state_mu(dc, start_tok)
  decoder_ring_push(dc, start_tok)
  for _ in 0..<n {
    let sl = build_slice_fep(dc, mu, dc.k_active, dc.k_tokens)
    // 一把尺：同一 g_expect 泛函對全部溫度候選打分（修 g_expect 塌縮分歧，
    // §7）→ 共享 argmin one_scale_pick（平手取小索引）
    let na = dc.temps.length()
    let gs = Array::make(na, 0.0)
    let av = Array::make(na, true)
    for ai in 0..<na {
      gs[ai] = @fep.g_expect(sl.fep, ai)
    }
    let a = one_scale_pick(gs, av)
    let g = gs[a]
    let c2 = @fep.g_collapse_residual(sl.fep, a)
    if c2 > c2_max || c2.is_nan() {
      c2_max = c2
    }
    g_sum = g_sum + g
    // 全詞表混合（含 sheaf 懲罰）→ 採樣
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
    let res_before = decoder_window_residual(dc)
    let (w, s) = full_mixture_weights(dc, sl.act, mus_raw, dc.temps[a], true)
    let mut o = 0
    let mut po = 1.0
    if s > 0.0 {
      for j in 0..<w.length() {
        w[j] = w[j] / s
      }
      o = sample_flat(w, dc.hd.vocab, rng_u01(dc.rng))
      po = w[o]
      // 統計 sheaf 事件（視窗殘差與重複懲罰）
      if decoder_candidate_penalty(dc, o) < 1.0 {
        dc.penalties = dc.penalties + 1
      }
      if res_before >= 1.0 {
        dc.floods = dc.floods + 1
      }
    }
    surp_sum = surp_sum + -@math.ln(if po <= 1.0e-300 { 1.0e-300 } else { po })
    toks.push(o)
    acts.push(a)
    decoder_observe(dc, o) // 語法狀態沿合法路徑推進（白名單已保證合法）
    // 狀態遞推（leaky 遺忘＋級聯＋回饋）與 sheaf 視窗
    mu = decoder_state_mu(dc, o)
    decoder_ring_push(dc, o)
  }
  let den = if toks.length() > 0 { toks.length().to_double() } else { 1.0 }
  (toks, acts, g_sum / den, c2_max, surp_sum / den)
}

///|
/// 解碼一致性自檢（切片 Fep；小模型切片=全量）：
/// (c1) Q 隨機；(c2) G 塌縮殘差；(c3) G 分解殘差；
/// (c4) Monte Carlo：Q 抽 K 樣本之經驗驚奇度均值 vs g_expect（z ≤ 5σ）。
/// 回傳 (c1, c2max, c3max, c4max)。
pub fn decoder_consistency(
  dc : Decoder,
  mu : Array[Double],
) -> (Bool, Double, Double, Double) {
  let sl = build_slice_fep(dc, mu, dc.k_active, dc.k_tokens)
  let fep = sl.fep
  let vs = sl.toks.length()
  let mut c1 = true
  let mut c2max = 0.0
  let mut c3max = 0.0
  let mut c4max = 0.0
  let n_mc = 512
  let mc_rng = rng_new(987654321UL)
  for a in 0..<fep.na {
    let q = @fep.predict_out(fep, a)
    if !@markov.is_stochastic(q) {
      c1 = false
    }
    let c2 = @fep.g_collapse_residual(fep, a)
    if c2 > c2max || c2.is_nan() {
      c2max = c2
    }
    let c3 = @fep.g_decomp_residual(fep, a)
    if c3 > c3max || c3.is_nan() {
      c3max = c3
    }
    let mut acc = 0.0
    let mut acc2 = 0.0
    for _ in 0..<n_mc {
      let o = sample_flat(@markov.contiguous_buf(q), vs, rng_u01(mc_rng))
      let p = @markov.at(q, 0, o)
      let s = -@math.ln(if p <= 1.0e-300 { 1.0e-300 } else { p })
      acc = acc + s
      acc2 = acc2 + s * s
    }
    let mean = acc / n_mc.to_double()
    let vc = acc2 / n_mc.to_double() - mean * mean
    let se = (vc.max(0.0) / n_mc.to_double()).sqrt()
    let g = @fep.g_expect(fep, a)
    let gap = (mean - g).abs() / (se + 1.0e-9)
    if gap > c4max || gap.is_nan() {
      c4max = gap
    }
  }
  (c1, c2max, c3max, c4max)
}

///|
/// 切片捕獲質量審計：回傳 (狀態質量, 結果質量) 佔全量的比例（1×H μ 與
/// Σ_h μ_h·likes[h] 混合分佈上，top-k 切片所捕獲）。
pub fn decoder_slice_mass(dc : Decoder, mu : Array[Double]) -> (Double, Double) {
  let hs = dc.hd.hsz
  let vs = dc.hd.vocab
  let ka = if dc.k_active <= 0 || dc.k_active > hs { hs } else { dc.k_active }
  let act = topk_indices(mu, ka)
  let mut sm = 0.0
  let mut tot = 0.0
  for h in 0..<hs {
    tot = tot + mu[h]
  }
  for i in 0..<ka {
    sm = sm + mu[act[i]]
  }
  let smass = if tot > 0.0 { sm / tot } else { 1.0 }
  let q0 = Array::make(vs, 0.0)
  for i in 0..<ka {
    let h = act[i]
    let w = mu[h]
    if w > 0.0 {
      for o in 0..<vs {
        q0[o] = q0[o] + w * @markov.at(dc.hd.likes[h], 0, o)
      }
    }
  }
  let kt = if dc.k_tokens <= 0 || dc.k_tokens > vs { vs } else { dc.k_tokens }
  let tk = topk_indices(q0, kt)
  let mut qs = 0.0
  let mut qt = 0.0
  for o in 0..<vs {
    qt = qt + q0[o]
  }
  for j in 0..<kt {
    qs = qs + q0[tk[j]]
  }
  let tmass = if qt > 0.0 { qs / qt } else { 1.0 }
  (smass, tmass)
}

///|
/// 決定性亂數（LCG；與 world 模組同族）。
pub struct Rng {
  mut s : UInt64
}

///|
pub fn rng_new(seed : UInt64) -> Rng {
  Rng::{ s: seed * 6364136223846793005UL + 1442695040888963407UL, }
}

///|
pub fn rng_u01(r : Rng) -> Double {
  r.s = r.s * 6364136223846793005UL + 1442695040888963407UL
  (r.s >> 11).to_double() / 9007199254740992.0
}
