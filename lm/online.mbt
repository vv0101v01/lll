///|
/// ================================================================
/// ⑩ 推理期線上自然梯度（第五輪：快權重投影層）
/// ---------------------------------------------------------------
/// 取代「靜態記憶」：推論前以 1–3 步帶 Fisher 阻尼的線上自然梯度
/// （@fep.sypack_pack / @fep.e_sypack packed matvec ＋ CG）把
/// 「上下文結構」直接編碼進快權重投影層 ΔW（hsz×d，零初始化）：
///   p_h(o) = softmax_o( (W_h + ΔW_h)·e_o + ln p1[o] )      （投影似然）
///   上下文序列（自監督）：ctx_i → 目標 ctx_{i+1}；
///   每步對質量最大 n_cal 個狀態 h：
///     g_h  = (1/mass_h)·Σ_i μ_i[h]·Eᵀ(p_{h,i} − onehot(ctx_{i+1}))
///     p̄_h  = (1/mass_h)·Σ_i μ_i[h]·p_{h,i}
///     F_h  = Eᵀ diag(p̄_h|top-Kf) E − (Eᵀp̄_h)(Eᵀp̄_h)ᵀ + damp·I
///     F_h 打包上三角（@fep.sypack_pack）→ CG（@fep.e_sypack）解 F_h Δ = g_h
///     ΔW_h ← ΔW_h − lr·Δ
/// 不變量（online_test.mbt）：
///   T-lm-online-1 適應下降：重複上下文上 NLL_after ≤ NLL_before（1–3 步）。
///   T-lm-online-2 sypack/CG：CG 解殘差小；packed matvec 與稠密等值。
///   T-lm-online-3 零步不動：steps=0 ⇒ ΔW 全零、NLL 不變（靜態極限）。
///   T-lm-online-4 上下文編碼：反覆適應 A→B 後 p_online(B | μ) 上升。
/// ================================================================

///|
/// 線上自然梯度快權重層（ΔW 疊加在 Head.w 之上）。
pub(all) struct OnlineNg {
  hsz : Int32
  d : Int32
  vocab : Int32
  e : Array[Array[Double]] // 嵌入表拷貝（vsz×d）
  mut dw : Array[Double] // hsz×d 快權重（Δ；零初始化）
  kf : Int32 // 截斷費雪 token 數
  damp : Double // 對角阻尼
  lr : Double // 學習率
  iters : Int32 // 每步 CG 迭代
  n_cal : Int32 // 每步更新狀態數（質量 top）
  mut steps_done : Int32
  mut last_resid : Double // 最後一步 CG 殘差
}

///|
pub fn online_new(
  hsz : Int32,
  d : Int32,
  vocab : Int32,
  e : Array[Array[Double]],
  kf : Int32,
  lr : Double,
  damp : Double,
  iters : Int32,
  n_cal : Int32,
) -> OnlineNg {
  OnlineNg::{
    hsz,
    d,
    vocab,
    e,
    dw: Array::make(hsz * d, 0.0),
    kf,
    lr,
    damp,
    iters,
    n_cal,
    steps_done: 0,
    last_resid: 0.0,
  }
}

///|
/// 取狀態 h 的線上投影權重（W_h + ΔW_h，拷貝 d 長）。
fn online_wrow(ol : OnlineNg, hd : Head, h : Int32) -> Array[Double] {
  let d = ol.d
  let w = Array::make(d, 0.0)
  for k in 0..<d {
    w[k] = hd.w[h * d + k] + ol.dw[h * d + k]
  }
  w
}

///|
/// 投影分佈 p_h(o) = softmax((W_h+ΔW_h)·e_o + ln p1[o])（全詞表）。
pub fn online_row_prob(ol : OnlineNg, hd : Head, h : Int32) -> Array[Double] {
  let vs = ol.vocab
  let d = ol.d
  let w = online_wrow(ol, hd, h)
  let z = Array::make(vs, 0.0)
  let mut mx = -1.0e300
  for o in 0..<vs {
    let eo = ol.e[o]
    let mut acc = hd.log_p1[o]
    for k in 0..<d {
      acc = acc + w[k] * eo[k]
    }
    z[o] = acc
    if acc > mx {
      mx = acc
    }
  }
  let p = Array::make(vs, 0.0)
  let mut s = 0.0
  for o in 0..<vs {
    let e = @math.exp(z[o] - mx)
    p[o] = e
    s = s + e
  }
  if s > 0.0 {
    for o in 0..<vs {
      p[o] = p[o] / s
    }
  }
  p
}

///|
/// 由 LmModel 嵌入表建二維嵌入（拷貝；供 online_new）。
pub fn lm_embed_e2(m : LmModel) -> Array[Array[Double]] {
  Array::makei(m.vocab, fn(o) {
    Array::makei(m.emb.d, fn(k) { embed_get(m.emb, o, k) })
  })
}

///|
/// 混合 NLL：p(o) = Σ_h μ[h]·p_h(o)（線上快權重），對 (mu_seq, targets)。
pub fn online_nll(
  ol : OnlineNg,
  hd : Head,
  mu_seq : Array[Double],
  n : Int32,
  targets : Array[Int32],
) -> Double {
  let hs = ol.hsz
  let mut tot = 0.0
  for i in 0..<n {
    let o = targets[i]
    let mut p = 0.0
    for h in 0..<hs {
      let mh = mu_seq[i * hs + h]
      if mh > 0.0 {
        let row = online_row_prob(ol, hd, h)
        p = p + mh * row[o]
      }
    }
    tot = tot - @math.ln(if p > 1.0e-300 { p } else { 1.0e-300 })
  }
  tot / n.to_double()
}

///|
/// 線上自然梯度適應：對 (mu_seq, targets) 執行 `steps`（1–3）步。
/// 回傳 (loss_before, loss_after, cg_resid)。
pub fn online_adapt(
  ol : OnlineNg,
  hd : Head,
  mu_seq : Array[Double],
  n : Int32,
  targets : Array[Int32],
  steps : Int32,
) -> (Double, Double, Double) {
  let loss0 = online_nll(ol, hd, mu_seq, n, targets)
  let hs = ol.hsz
  let d = ol.d
  let vs = ol.vocab
  let mut cg_res = 0.0
  for _st in 0..<steps {
    // 狀態質量 mass[h] = Σ_i μ_i[h]（取 top n_cal）
    let mass = Array::make(hs, 0.0)
    for i in 0..<n {
      for h in 0..<hs {
        mass[h] = mass[h] + mu_seq[i * hs + h]
      }
    }
    let order = Array::makei(hs, fn(h) { h })
    order.sort_by(fn(a, b) {
      if mass[a] > mass[b] {
        -1
      } else if mass[a] < mass[b] {
        1
      } else {
        a - b
      }
    })
    let ncal = if ol.n_cal < hs && ol.n_cal > 0 { ol.n_cal } else { hs }
    for ci in 0..<ncal {
      let h = order[ci]
      if mass[h] <= 1.0e-12 {
        continue
      }
      // 累積梯度 g 與混合預測 p̄
      let g = Array::make(d, 0.0)
      let pbar = Array::make(vs, 0.0)
      let p = online_row_prob(ol, hd, h)
      for i in 0..<n {
        let w = mu_seq[i * hs + h]
        if w <= 0.0 {
          continue
        }
        for o in 0..<vs {
          pbar[o] = pbar[o] + w * p[o]
        }
      }
      for o in 0..<vs {
        pbar[o] = pbar[o] / mass[h]
      }
      // 梯度 g = (1/mass_h) Σ_i w_i Eᵀ(p − onehot(t_i))
      //        = Eᵀ(p̄_h − (1/mass_h) Σ_i w_i onehot(t_i))
      let tbar = Array::make(vs, 0.0)
      for i in 0..<n {
        let w = mu_seq[i * hs + h]
        if w > 0.0 {
          tbar[targets[i]] = tbar[targets[i]] + w
        }
      }
      for o in 0..<vs {
        let diff = pbar[o] - tbar[o] / mass[h]
        if diff != 0.0 {
          let eo = ol.e[o]
          for k in 0..<d {
            g[k] = g[k] + diff * eo[k]
          }
        }
      }
      // 截斷費雪：p̄ 最大 Kf 個 token
      let idx = Array::makei(vs, fn(o) { o })
      idx.sort_by(fn(a, b) {
        if pbar[a] > pbar[b] {
          -1
        } else if pbar[a] < pbar[b] {
          1
        } else {
          a - b
        }
      })
      let kf = if ol.kf < vs { ol.kf } else { vs }
      let f = Array::make(d * d, 0.0)
      let mvec = Array::make(d, 0.0)
      for t2 in 0..<kf {
        let o = idx[t2]
        let pk = pbar[o]
        if pk > 0.0 {
          let eo = ol.e[o]
          for a in 0..<d {
            mvec[a] = mvec[a] + pk * eo[a]
            for b in 0..<d {
              f[a * d + b] = f[a * d + b] + pk * eo[a] * eo[b]
            }
          }
        }
      }
      for a in 0..<d {
        for b in 0..<d {
          f[a * d + b] = f[a * d + b] - mvec[a] * mvec[b]
        }
        f[a * d + a] = f[a * d + a] + ol.damp
      }
      // 打包上三角 → CG（@fep.e_sypack 做 packed matvec）
      let fpack = @fep.sypack_pack(f, d)
      let dlt = online_cg(fpack, d, g, ol.iters)
      cg_res = online_cg_resid(fpack, d, dlt, g)
      for k in 0..<d {
        ol.dw[h * d + k] = ol.dw[h * d + k] - ol.lr * dlt[k]
      }
    }
    ol.steps_done = ol.steps_done + 1
  }
  ol.last_resid = cg_res
  let loss1 = online_nll(ol, hd, mu_seq, n, targets)
  (loss0, loss1, cg_res)
}

///|
/// CG（packed 上三角；@fep.e_sypack matvec）：解 FΔ = b。
fn online_cg(
  packed : Array[Double],
  n : Int32,
  b : Array[Double],
  iters : Int32,
) -> Array[Double] {
  let x = Array::make(n, 0.0)
  let r = Array::makei(n, fn(i) { b[i] })
  let dv = Array::makei(n, fn(i) { b[i] })
  let mut rr = 0.0
  for i in 0..<n {
    rr = rr + r[i] * r[i]
  }
  if rr < 1.0e-24 {
    return x
  }
  let mut stop = false
  for _it in 0..<iters {
    if stop {
      break
    }
    let ad = @fep.e_sypack(packed, n, dv)
    let mut dad = 0.0
    for i in 0..<n {
      dad = dad + dv[i] * ad[i]
    }
    if dad.abs() < 1.0e-300 {
      break
    }
    let alpha = rr / dad
    for i in 0..<n {
      x[i] = x[i] + alpha * dv[i]
      r[i] = r[i] - alpha * ad[i]
    }
    let mut rr2 = 0.0
    for i in 0..<n {
      rr2 = rr2 + r[i] * r[i]
    }
    if rr2 < 1.0e-24 {
      stop = true
    } else {
      let beta = rr2 / rr
      for i in 0..<n {
        dv[i] = r[i] + beta * dv[i]
      }
      rr = rr2
    }
  }
  x
}

///|
/// CG 解殘差：max|FΔ − b|（packed matvec）。
fn online_cg_resid(
  packed : Array[Double],
  n : Int32,
  x : Array[Double],
  b : Array[Double],
) -> Double {
  let fx = @fep.e_sypack(packed, n, x)
  let mut mx = 0.0
  for i in 0..<n {
    let r = (fx[i] - b[i]).abs()
    if r > mx {
      mx = r
    }
  }
  mx
}

///|
/// 線上投影列（狀態 h；詞表分佈）：softmax((W_h+ΔW_h)Eᵀ+ln p1)。
pub fn online_likes(ol : OnlineNg, hd : Head, h : Int32) -> Array[Double] {
  online_row_prob(ol, hd, h)
}

///|
/// 快權重歸零（重設線上記憶）。
pub fn online_reset(ol : OnlineNg) -> Unit {
  for i in 0..<ol.dw.length() {
    ol.dw[i] = 0.0
  }
  ol.steps_done = 0
  ol.last_resid = 0.0
}

///|
/// 由 LmModel 建線上 NG 層（參數同 head2 校準：kf=128、lr=0.5、damp=0.05）。
pub fn online_new_for_model(m : LmModel) -> OnlineNg {
  online_new(
    m.head.hsz,
    m.head.d,
    m.head.vocab,
    lm_embed_e2(m),
    128,
    0.5,
    0.05,
    8,
    8,
  )
}

///|
/// 端到端：以 m 的狀態動力學在上下文 ctx（長 ≥ 2）上建 (mu_seq, targets)，
/// 執行 steps 步線上 NG（@fep.e_sypack）。回傳 (loss_before, loss_after, cg_resid)。
pub fn lm_online_context_adapt(
  m : LmModel,
  ol : OnlineNg,
  ctx : Array[Int32],
  steps : Int32,
) -> (Double, Double, Double) {
  let hs = m.head.hsz
  let n = ctx.length() - 1
  if n <= 0 {
    return (0.0, 0.0, 0.0)
  }
  let sd = state_dyn_clone(m.stdyn)
  let mus = Array::make(n * hs, 0.0)
  let tgts = Array::make(n, 0)
  for i in 0..<n {
    let mu = state_step(sd, gate_vec(m.gate, ctx[i], hs))
    for h in 0..<hs {
      mus[i * hs + h] = mu[h]
    }
    tgts[i] = ctx[i + 1]
  }
  online_adapt(ol, m.head, mus, n, tgts, steps)
}

///|
/// 由 LmModel5 建線上 NG 層（嵌入表取自 m.emb；參數同 head2 校準）。
pub fn online_new_for_model5(m : LmModel5) -> OnlineNg {
  online_new(
    m.head.hsz,
    m.head.d,
    m.head.vocab,
    lm_embed_e2_5(m),
    128,
    0.5,
    0.05,
    8,
    8,
  )
}

///|
/// 由 LmModel5 嵌入表建二維嵌入（拷貝）。
pub fn lm_embed_e2_5(m : LmModel5) -> Array[Array[Double]] {
  Array::makei(m.vocab, fn(o) {
    Array::makei(m.emb.d, fn(k) { embed_get(m.emb, o, k) })
  })
}
