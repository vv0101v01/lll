///|
/// ================================================================
/// ⑤′ 投影頭（第四輪升級）：截斷嶺迴歸（top-K）＋自然梯度校準（e_sypack×CG）
/// ---------------------------------------------------------------
/// 舊 head_new（全域嶺迴歸，全 token 加權 Gram）在 H=256、d=128 下病態
/// （NLL 70–90、|logit| 數千）；第四輪改為：
///   (1) 每狀態只取權重最大的 top-K token（K=256）建立加權 Gram：
///         G_h = Σ_{o∈topK} w_o e_o e_oᵀ,  b_h = Σ w_o e_o r_o,
///         λ_h = ridge_frac · tr(G_h)/d（相對嶺），解 (G_h + λ_h I) w_h = b_h；
///   (2) 自然梯度校準（world 的 zc 套路）：對計數權重最大的 n_cal 個狀態，
///       目標 t_h = likes[h]，模型 p_h = softmax(W_h Eᵀ + log p1)；
///       梯度 g = Eᵀ(p−t)，費雪 F = Eᵀ diag(p) E − (Eᵀp)(Eᵀp)ᵀ；
///       只取 top-Kf（Kf=128）概率 token 建 F（截斷費雪，對角阻尼 damp）；
///       F 打包成上三角 packed（@fep.sypack_pack）後以共軛梯度
///       （@fep.e_sypack 做 packed matvec）解 F Δ = g，
///       W_h ← W_h − lr·Δ。3 輪 × 32 狀態。
/// 不變量（head2_test.mbt）：
///   T-lm-head2-1 截斷嶺：投影權重有限（無 NaN/Inf）、每列 softmax 行和 1；
///   T-lm-head2-2 自然梯度：校準後每受訓狀態 NLL 不升；
///   T-lm-head2-3 packed CG：sypack 打包/解包一致（CG 解殘差小）。
/// ================================================================

///|
/// head2 超參數（預設值與 Python 原型相同）。
pub(all) struct Head2Cfg {
  topk : Int32 // 截斷 token 數 K
  ridge_frac : Double // 相對嶺 λ = ridge_frac·tr(G)/d
  n_cal : Int32 // 自然梯度校準狀態數
  cal_iters : Int32 // 校準輪數
  cal_kf : Int32 // 截斷費雪 token 數 Kf
  cal_lr : Double // 學習率
  cal_damp : Double // Fisher 對角阻尼
}

///|
pub fn head2_cfg_default() -> Head2Cfg {
  Head2Cfg::{
    topk: 256,
    ridge_frac: 0.03,
    n_cal: 32,
    cal_iters: 3,
    cal_kf: 128,
    cal_lr: 0.5,
    cal_damp: 0.05,
  }
}

///|
/// 從 head2 專用原型：全 head 由 W 與 E、log p1 計算。
fn softmax_rows_into(out : Array[Double], z : Array[Double], n : Int32) -> Unit {
  let mut mx = -1.0e300
  for i in 0..<n {
    if z[i] > mx {
      mx = z[i]
    }
  }
  let mut s = 0.0
  for i in 0..<n {
    let e = @math.exp(z[i] - mx)
    out[i] = e
    s = s + e
  }
  if s > 0.0 {
    for i in 0..<n {
      out[i] = out[i] / s
    }
  }
}

///|
/// packed 上三角 matvec（與 @fep.sypack_matvec 同式；供 CG 內部使用，
/// 也可直接用 @fep.e_sypack）。
fn pk_matvec(
  packed : Array[Double],
  n : Int32,
  x : Array[Double],
) -> Array[Double] {
  @fep.e_sypack(packed, n, x)
}

///|
/// 共軛梯度公開入口（測試／審計用）：解 FΔ = b（F 為對稱上三角 packed）。
pub fn head2_cg_solve(
  packed : Array[Double],
  n : Int32,
  b : Array[Double],
  iters : Int32,
) -> Array[Double] {
  cg_packed(packed, n, b, iters)
}

///|
/// 共軛梯度：解 (F) Δ = b，F 以對稱上三角 packed 存儲（n×n）。
/// 回傳 Δ（n）。
fn cg_packed(
  packed : Array[Double],
  n : Int32,
  b : Array[Double],
  iters : Int32,
) -> Array[Double] {
  let x = Array::make(n, 0.0)
  let r = Array::makei(n, fn(i) { b[i] })
  let d = Array::makei(n, fn(i) { b[i] })
  let mut rr = dot2(r)
  if rr < 1.0e-24 {
    return x
  }
  let mut stop = false
  for _it in 0..<iters {
    if stop {
      break
    }
    let ad = pk_matvec(packed, n, d)
    let dad = dot2d(d, ad)
    if dad.abs() < 1.0e-300 {
      break
    }
    let alpha = rr / dad
    for i in 0..<n {
      x[i] = x[i] + alpha * d[i]
      r[i] = r[i] - alpha * ad[i]
    }
    let rr2 = dot2(r)
    if rr2 < 1.0e-24 {
      stop = true
    } else {
      let beta = rr2 / rr
      for i in 0..<n {
        d[i] = r[i] + beta * d[i]
      }
      rr = rr2
    }
  }
  x
}

///|
/// 內積 v·v。
fn dot2(v : Array[Double]) -> Double {
  let mut s = 0.0
  for i in 0..<v.length() {
    s = s + v[i] * v[i]
  }
  s
}

///|
/// 內積 a·b。
fn dot2d(a : Array[Double], b : Array[Double]) -> Double {
  let mut s = 0.0
  for i in 0..<a.length() {
    s = s + a[i] * b[i]
  }
  s
}

///|
/// 完整投影頭（第四輪）：回傳 Head 結構（likes 計數似然、likes_proj 投影似然、
/// log_p1、logtab）。
pub fn head_new2(
  cnt : Array[Array[Double]],
  p1 : Array[Double],
  emb_e : @markov.Kernel,
  alpha : Double,
  cfg : Head2Cfg,
) -> Head {
  let hsz = cnt.length()
  let vsz = p1.length()
  let d = emb_e.cols
  // log p1
  let log_p1 = Array::make(vsz, 0.0)
  for o in 0..<vsz {
    let po = if p1[o] > 1.0e-300 { p1[o] } else { 1.0e-300 }
    log_p1[o] = @math.ln(po)
  }
  // 計數似然 (H×V)
  let likes : Array[@markov.Kernel] = []
  let likes_d : Array[Array[Double]] = []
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
    likes_d.push(row)
    likes.push(@markov.mk_flat(1, vsz, row))
  }
  // E 拷貝為二維陣列（加快存取）
  let e2 = Array::makei(vsz, fn(o) {
    Array::makei(d, fn(k) { @markov.at(emb_e, o, k) })
  })
  // 每狀態：top-K 截斷嶺迴歸
  let wmat = Array::make(hsz * d, 0.0)
  for h in 0..<hsz {
    // 權重 w_o = cnt + alpha p1；取 top-K（平手取 id 小者——以排序穩定法）
    let wv = Array::makei(vsz, fn(o) { cnt[h][o] + alpha * p1[o] })
    // 以部分選擇（重複掃描取最大）避免全排序：K 次 O(V)：方便但 K·V
    // 此處直接用完整排序（V=2099，H=256 → 256×O(V log V) 可接受）
    let idx = Array::makei(vsz, fn(o) { o })
    idx.sort_by(fn(a, b) {
      if wv[a] > wv[b] {
        -1
      } else if wv[a] < wv[b] {
        1
      } else {
        a - b
      }
    })
    let kk = if cfg.topk < vsz { cfg.topk } else { vsz }
    // Gram G = Σ w e eᵀ（d×d）與 rhs b = Σ w e r
    let g = Array::make(d * d, 0.0)
    let rhs = Array::make(d, 0.0)
    for t in 0..<kk {
      let o = idx[t]
      let wt = wv[o]
      if wt > 0.0 {
        let lk = likes_d[h][o]
        let r = @math.ln(if lk > 1.0e-300 { lk } else { 1.0e-300 }) - log_p1[o]
        let eo = e2[o]
        for a in 0..<d {
          let ea = eo[a]
          rhs[a] = rhs[a] + wt * ea * r
          for b in 0..<d {
            g[a * d + b] = g[a * d + b] + wt * ea * eo[b]
          }
        }
      }
    }
    // 相對嶺：λ = ridge_frac · tr(G)/d
    let mut tr = 0.0
    for a in 0..<d {
      tr = tr + g[a * d + a]
    }
    let lam = cfg.ridge_frac * tr / d.to_double()
    for a in 0..<d {
      g[a * d + a] = g[a * d + a] + lam
    }
    // 解線性系統（Cholesky；失敗退回高斯消去）
    let w = @fep.solve_linear(
      Array::makei(d, fn(a) { Array::makei(d, fn(b) { g[a * d + b] }) }),
      rhs,
    )
    for a in 0..<d {
      wmat[h * d + a] = w[a]
    }
  }
  // 自然梯度校準
  let ng = calibrate_ng(wmat, cnt, likes_d, e2, log_p1, hsz, vsz, d, cfg)
  // 投影似然：Z = W Eᵀ + log p1 → 行 softmax
  let likes_proj : Array[@markov.Kernel] = []
  let z = Array::make(vsz, 0.0)
  let pr = Array::make(vsz, 0.0)
  for h in 0..<hsz {
    for o in 0..<vsz {
      let mut acc = log_p1[o]
      let eo = e2[o]
      for k in 0..<d {
        acc = acc + ng[h * d + k] * eo[k]
      }
      z[o] = acc
    }
    softmax_rows_into(pr, z, vsz)
    likes_proj.push(@markov.mk_flat(1, vsz, Array::makei(vsz, fn(o) { pr[o] })))
  }
  let logtab = @fep.mk_logtab(1.0e-6, 1.0, 4096)
  Head::{ w: ng, hsz, d, vocab: vsz, likes, likes_proj, log_p1, logtab, }
}

///|
/// 自然梯度校準（見檔頭）：對 cnt 權重最大 n_cal 個狀態，3 輪 NG。
fn calibrate_ng(
  wmat : Array[Double],
  cnt : Array[Array[Double]],
  likes_d : Array[Array[Double]],
  e2 : Array[Array[Double]],
  log_p1 : Array[Double],
  hsz : Int32,
  vsz : Int32,
  d : Int32,
  cfg : Head2Cfg,
) -> Array[Double] {
  let w = Array::makei(hsz * d, fn(i) { wmat[i] })
  if cfg.n_cal <= 0 || cfg.cal_iters <= 0 {
    return w
  }
  // 狀態排序：cnt 行和降序（平手取小 id）
  let mass = Array::makei(hsz, fn(h) {
    let mut s = 0.0
    for o in 0..<vsz {
      s = s + cnt[h][o]
    }
    s
  })
  let horder = Array::makei(hsz, fn(h) { h })
  horder.sort_by(fn(a, b) {
    if mass[a] > mass[b] {
      -1
    } else if mass[a] < mass[b] {
      1
    } else {
      a - b
    }
  })
  let ncal = if cfg.n_cal < hsz { cfg.n_cal } else { hsz }
  let z = Array::make(vsz, 0.0)
  let p = Array::make(vsz, 0.0)
  let gvec = Array::make(d, 0.0)
  let fpack = Array::make(d * (d + 1) / 2, 0.0)
  for _it in 0..<cfg.cal_iters {
    for ci in 0..<ncal {
      let h = horder[ci]
      // p = softmax(W_h Eᵀ + log p1)
      for o in 0..<vsz {
        let mut acc = log_p1[o]
        let eo = e2[o]
        for k in 0..<d {
          acc = acc + w[h * d + k] * eo[k]
        }
        z[o] = acc
      }
      softmax_rows_into(p, z, vsz)
      // g = Eᵀ(p − t)
      for k in 0..<d {
        gvec[k] = 0.0
      }
      for o in 0..<vsz {
        let diff = p[o] - likes_d[h][o]
        if diff != 0.0 {
          let eo = e2[o]
          for k in 0..<d {
            gvec[k] = gvec[k] + diff * eo[k]
          }
        }
      }
      // 截斷費雪：取 p 最大的 Kf 個 token
      let idx = Array::makei(vsz, fn(o) { o })
      idx.sort_by(fn(a, b) {
        if p[a] > p[b] {
          -1
        } else if p[a] < p[b] {
          1
        } else {
          a - b
        }
      })
      let kf = if cfg.cal_kf < vsz { cfg.cal_kf } else { vsz }
      // F = Σ pk ek ekᵀ − m mᵀ，m = Σ pk ek；對角 + damp
      let f = Array::make(d * d, 0.0)
      let mvec = Array::make(d, 0.0)
      for t in 0..<kf {
        let o = idx[t]
        let pk = p[o]
        if pk > 0.0 {
          let eo = e2[o]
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
        f[a * d + a] = f[a * d + a] + cfg.cal_damp
      }
      // packed 上三角
      let mut t0 = 0
      for a in 0..<d {
        for b in 0..<(a + 1) {
          fpack[t0] = f[a * d + b]
          t0 = t0 + 1
        }
      }
      let dlt = cg_packed(fpack, d, gvec, 2 * d)
      for k in 0..<d {
        w[h * d + k] = w[h * d + k] - cfg.cal_lr * dlt[k]
      }
    }
  }
  w
}

///|
/// 對數線性頭（NG 校準前後）的全域驗證 NLL（stride 抽樣）：
/// mu 序列（val 長 × H，扁平）→ Σ −ln Σ_h mu_t[h]·P[o | h]。
pub fn head2_seq_nll(
  hd : Head,
  mu_seq : Array[Double],
  hdim : Int32,
  targets : Array[Int32],
  stride : Int32,
  use_proj : Bool,
) -> (Double, Int32) {
  let nt = targets.length()
  let mut tot = 0.0
  let mut n = 0
  let mut i = 0
  while i < nt {
    let o = targets[i]
    let mut q = 0.0
    for h in 0..<hdim {
      let muh = mu_seq[i * hdim + h]
      if muh > 0.0 {
        let row = if use_proj { hd.likes_proj[h] } else { hd.likes[h] }
        q = q + muh * @markov.at(row, 0, o)
      }
    }
    tot = tot - @math.ln(if q > 1.0e-300 { q } else { 1.0e-300 })
    n = n + 1
    i = i + stride
  }
  (tot / n.to_double(), n)
}
