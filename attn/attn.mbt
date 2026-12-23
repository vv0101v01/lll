// 注意力層（規劃書 §4）：五格各自實作，由 attend_step 串成一步。
// 格1 查詢／鍵／值   ＝ cat2 並聯透鏡（頭切片）＋ cat1 投影核（matmul）＋ cat5 KV 環（ring）
// 格2 注意力權重     ＝ cat1 權重核（normalize_rows，即 softmax）＋ 相對位置偏置表
// 格3 窗口           ＝ min-heap top-K（O(V log K)；§7）
// 格4 段落級注意力   ＝ cat4 覆蓋（段落劃分、限制到最佳段）＋ cat5 粗化（ops.push_partition）
// 格5 反向寫入 put   ＝ cat2 put（精度加權回寫）＋ cat3 精度（fep.e_precision）
// 計數一律用 Int32（本版 MoonBit 無 Int↔Int32 直接轉換）；索引經陣列 Int32 下標。

///|
/// 注意力參數（投影權重與相對位置偏置表，偏置表長 max_dist）。
pub struct AttnWeights {
  wq : Array[Double] // D×D row-major
  wk : Array[Double]
  wv : Array[Double]
  bias : Array[Double] // 長 max_dist；距離 δ 用 bias[min(δ, max_dist-1)]
}

///|
/// 三個投影須同為 D×D；偏置表省略時為零（無相對位置偏置）。
pub fn AttnWeights::AttnWeights(
  wq~ : Array[Double],
  wk~ : Array[Double],
  wv~ : Array[Double],
  bias? : Array[Double] = Array::make(max_dist, 0.0),
) -> AttnWeights {
  if wq.length() != wk.length() || wq.length() != wv.length() {
    abort("AttnWeights: wq、wk、wv 須同為 D×D")
  }
  if bias.length() != max_dist {
    abort("AttnWeights: bias 長度須等於 max_dist")
  }
  { wq, wk, wv, bias }
}

///|
/// 相對位置偏置表長度。
pub let max_dist : Int32 = 16

///|
/// 注意力格參數與消融開關。
pub struct AttnCfg {
  heads : Int32 // 並聯透鏡數（格1，cat2）
  d : Int32 // 每頭維度；總寬 D = heads*d
  window : Int32 // 窗口 K（格3）
  seg : Int32 // 段落大小（格4）
  gamma : Array[Double] // 精度 Γ 對角，長 D（格5）
  eta : Double // 寫入步長（格5）
  tau : Double // 驗證門檻（格5）：eᵀΓe ≤ τ 才寫入，否則棄權
  use_window : Bool // 消融：拆走格3（窗口取全部）
  use_segment : Bool // 消融：拆走格4
  use_put : Bool // 消融：拆走格5
}

///|
/// 每頭維度 d 由 gamma 長度（= D）與頭數推得。
pub fn AttnCfg::AttnCfg(
  heads~ : Int32,
  gamma~ : Array[Double],
  window~ : Int32,
  seg~ : Int32,
  eta~ : Double,
  tau~ : Double,
  use_window? : Bool = true,
  use_segment? : Bool = true,
  use_put? : Bool = true,
) -> AttnCfg {
  if heads < 1 || gamma.is_empty() || gamma.length() % heads != 0 {
    abort("AttnCfg: gamma 長度須為 heads 的正倍數")
  }
  if window < 0 || seg < 1 {
    abort("AttnCfg: 須 window ≥ 0 且 seg ≥ 1")
  }
  let d = gamma.length() / heads
  {
    heads,
    d,
    window,
    seg,
    gamma,
    eta,
    tau,
    use_window,
    use_segment,
    use_put,
  }
}

///|
/// KV 環（cat5 OpenSys 狀態）：容量 cap 固定，滿了丟最舊位置。
/// 只有前 len 格有效；keys／vals 長度恆為 cap。
pub struct KvRing {
  cap : Int32
  mut len : Int32
  pos : Array[Int32]
  keys : Array[Array[Double]]
  vals : Array[Array[Double]]
}

///|
pub fn KvRing::KvRing(cap : Int32) -> KvRing {
  if cap < 1 {
    abort("KvRing: 容量須 ≥ 1")
  }
  let pos : Array[Int32] = []
  let keys : Array[Array[Double]] = []
  let vals : Array[Array[Double]] = []
  for _i in 0..<cap {
    pos.push(0)
    keys.push([])
    vals.push([])
  }
  KvRing::{ cap, len: 0, pos, keys, vals, }
}

///|
/// 推入一個位置（時間戳 t、鍵 k、值 v）；滿則整環左移，丟最舊。
pub fn ring_push(
  r : KvRing,
  t : Int32,
  k : Array[Double],
  v : Array[Double],
) -> Unit {
  let mut slot = r.len
  if r.len == r.cap {
    for i in 0..<(r.cap - 1) {
      r.pos[i] = r.pos[i + 1]
      r.keys[i] = r.keys[i + 1]
      r.vals[i] = r.vals[i + 1]
    }
    slot = r.cap - 1
  } else {
    r.len = r.len + 1
  }
  r.pos[slot] = t
  r.keys[slot] = k
  r.vals[slot] = v
}

///|
/// 第 h 頭的 q·k（頭切片 [h·d, (h+1)·d)）。
fn dot_head(
  q : Array[Double],
  k : Array[Double],
  h : Int32,
  d : Int32,
) -> Double {
  let mut acc = 0.0
  for j in 0..<d {
    let jj = h * d + j
    acc = acc + q[jj] * k[jj]
  }
  acc
}

///|
/// 格1：查詢／鍵／值。x 為 1×D 行向量，W 為 D×D；回傳 (q, k, v)，各長 D。
/// 多頭＝D 上的並聯切片（cat2 並聯透鏡）。
pub fn cell1_qkv(
  x : Array[Double],
  wq : Array[Double],
  wk : Array[Double],
  wv : Array[Double],
  dim : Int32,
) -> (Array[Double], Array[Double], Array[Double]) {
  let xm = @markov.Kernel::flat(rows=1, cols=dim, x)
  let proj = fn(w : Array[Double]) -> Array[Double] {
    @markov.contiguous_buf(@markov.matmul(xm, @markov.Kernel::flat(rows=dim, cols=dim, w)))
  }
  (proj(wq), proj(wk), proj(wv))
}

///|
/// 格2：權重 α = softmax(s + bias[min(δ, max_dist-1)])，於 m 個被定址位置上。
/// sc：分數，dist：距離 t−pos（皆長 m）。回傳長 m，和為 1。
pub fn cell2_weights(
  sc : Array[Double],
  dist : Array[Int32],
  bias : Array[Double],
  m : Int32,
) -> Array[Double] {
  let adj : Array[Double] = []
  let mut mx = -1.0e300
  for i in 0..<m {
    let di = if dist[i] < max_dist { dist[i] } else { max_dist - 1 }
    let a = sc[i] + bias[di.to_int()]
    adj.push(a)
    if a > mx {
      mx = a
    }
  }
  let e : Array[Double] = []
  for i in 0..<m {
    e.push(@math.exp(adj[i] - mx))
  }
  @markov.contiguous_buf(@markov.normalize_rows(@markov.Kernel::flat(rows=1, cols=m, e)))
}

///|
/// 格3：窗口 top-K 以 **min-heap** 選取（O(V log K)；§7 目標落地，
/// 取代舊列生成 LP——LP 於 V=16,385 曾慢約 2,313×）。
/// 回傳長 n 的遮罩（true＝入窗）；k = 0 為空窗口，k < 0 中止，
/// k ≥ n 全入；平手取較小索引（確定性）。
pub fn cell3_window(
  scores : Array[Double],
  n : Int32,
  k : Int32,
) -> Array[Bool] {
  if k < 0 {
    abort("cell3_window: k 須 ≥ 0")
  }
  if n == 0 {
    return []
  }
  let mask = Array::make(n, false)
  let kk = if k > n { n } else { k }
  if kk == 0 {
    return mask
  }
  // min-heap：root = 當前入窗者中「最差」（分數最低；同分取較大索引）。
  let hs : Array[Double] = []
  let hi : Array[Int32] = []
  // x 是否比 y 差（低分優先出根；同分大索引為差）
  let worse = fn(x_s : Double, x_i : Int32, y_s : Double, y_i : Int32) -> Bool {
    if x_s != y_s {
      x_s < y_s
    } else {
      x_i > y_i
    }
  }
  let sift_up = fn(pos : Int32) -> Unit {
    let mut p = pos
    while p > 0 {
      let par = (p - 1) / 2
      if worse(hs[p], hi[p], hs[par], hi[par]) {
        let ts = hs[p]
        let ti = hi[p]
        hs[p] = hs[par]
        hi[p] = hi[par]
        hs[par] = ts
        hi[par] = ti
        p = par
      } else {
        break
      }
    }
  }
  let sift_down = fn(pos : Int32) -> Unit {
    let mut p = pos
    while true {
      let l = 2 * p + 1
      let r = l + 1
      let mut worst = p
      if l < hs.length() && worse(hs[l], hi[l], hs[worst], hi[worst]) {
        worst = l
      }
      if r < hs.length() && worse(hs[r], hi[r], hs[worst], hi[worst]) {
        worst = r
      }
      if worst == p {
        break
      }
      let ts = hs[p]
      let ti = hi[p]
      hs[p] = hs[worst]
      hi[p] = hi[worst]
      hs[worst] = ts
      hi[worst] = ti
      p = worst
    }
  }
  let mut i : Int32 = 0
  while i < n {
    let sc = scores[i]
    if hs.length() < kk {
      hs.push(sc)
      hi.push(i)
      sift_up(hs.length() - 1)
    } else if worse(hs[0], hi[0], sc, i) {
      // 候選優於根（更高分；同分取更小索引）→ 替換
      hs[0] = sc
      hi[0] = i
      sift_down(0)
    }
    i = i + 1
  }
  for j in 0..<hi.length() {
    mask[hi[j]] = true
  }
  mask
}

///|
/// 格4：段落級。以段落劃分（cat4 覆蓋，ops.mk_partition）把窗口權重粗化
/// （cat5 ops.push_partition），限制到質量最大的段（cat4 限制映射）。
pub fn cell4_segment(
  scores : Array[Double],
  mask : Array[Bool],
  n : Int32,
  seg : Int32,
) -> Array[Bool] {
  if seg < 1 {
    abort("cell4_segment: seg 須 ≥ 1")
  }
  if n == 0 {
    return []
  }
  let nseg = (n + seg - 1) / seg
  let class_of : Array[Int32] = []
  for i in 0..<n {
    class_of.push(i / seg)
  }
  let part = @ops.Partition(class_of)
  // 窗口內的 softmax 質量 μ（Dist）
  let mut mx = -1.0e300
  for i in 0..<n {
    if mask[i] && scores[i] > mx {
      mx = scores[i]
    }
  }
  let mu : Array[Double] = []
  let mut tot = 0.0
  for i in 0..<n {
    let w = if mask[i] { @math.exp(scores[i] - mx) } else { 0.0 }
    mu.push(w)
    tot = tot + w
  }
  if tot <= 0.0 {
    // 窗口為空：無質量可粗化，保持空遮罩
    return mask
  }
  for i in 0..<n {
    mu[i] = mu[i] / tot
  }
  let coarse = @ops.push_partition(@markov.Kernel::flat(rows=1, cols=n, mu), part)
  let mut best : Int32 = 0
  for c in 0..<nseg {
    if @markov.at(coarse, 0, c) > @markov.at(coarse, 0, best) {
      best = c
    }
  }
  let out : Array[Bool] = []
  for i in 0..<n {
    out.push(mask[i] && class_of[i] == best)
  }
  out
}

///|
/// 格5：反向寫入（put）。δ＝目標−輸出，能量 e＝δᵀΓδ（cat3 精度）。
/// 只有 e ≤ τ（驗證通過）且有被定址位置才寫；寫入只觸及 α_i > 0 的被定址位置，
/// 增量 η·α_i·Γ_j·δ_j（cat2 put 的精度加權回寫）。回傳 (是否寫入, e)。
pub fn cell5_put(
  vals : Array[Array[Double]],
  alpha : Array[Double],
  n : Int32,
  delta : Array[Double],
  gamma : Array[Double],
  dim : Int32,
  eta : Double,
  tau : Double,
) -> (Bool, Double) {
  let e = @fep.e_precision(gamma, delta)
  if !(e <= tau) {
    return (false, e) // 含 NaN 能量：一律棄權
  }
  let mut touched = false
  for i in 0..<n {
    if alpha[i] > 0.0 {
      touched = true
      for j in 0..<dim {
        vals[i][j] = vals[i][j] + eta * alpha[i] * gamma[j] * delta[j]
      }
    }
  }
  // 驗證通過但無被定址位置時，不算寫入
  (touched, e)
}

///|
/// 一步注意力：格1 → 格3（窗口）→ 格4（段落）→ 格2（權重）→ 格5（寫入）。
/// target 為 None 時不寫入（推理模式）。回傳 (輸出 D 維, 是否寫入, 寫入能量)。
/// t 不得早於環中任何既有位置（偏置表以距離 t − pos ≥ 0 下標），否則中止。
pub fn attend_step(
  cfg : AttnCfg,
  w : AttnWeights,
  ring : KvRing,
  x : Array[Double],
  t : Int32,
  target : Array[Double]?,
) -> (Array[Double], Bool, Double) {
  let dim = cfg.heads * cfg.d
  if w.wq.length() != dim * dim {
    abort("attend_step: 投影須為 D×D，D = heads·d")
  }
  match target {
    Some(tg) =>
      if tg.length() != dim.to_int() {
        abort("attend_step: target 長度須等於 D")
      }
    None => ()
  }
  for i in 0..<ring.len {
    if ring.pos[i] > t {
      abort("attend_step: t 不得早於環中既有位置")
    }
  }
  let (q, k, v) = cell1_qkv(x, w.wq, w.wk, w.wv, dim)
  ring_push(ring, t, k, v)
  let n = ring.len
  // 共用定址分數：各頭 q·k / √d 之和
  let scale = cfg.d.to_double().sqrt()
  let s : Array[Double] = []
  for i in 0..<n {
    let mut acc = 0.0
    for h in 0..<cfg.heads {
      acc = acc + dot_head(q, ring.keys[i], h, cfg.d)
    }
    s.push(acc / scale)
  }
  let mut mask : Array[Bool] = []
  for _i in 0..<n {
    mask.push(true)
  }
  if cfg.use_window {
    mask = cell3_window(s, n, cfg.window)
  }
  if cfg.use_segment {
    mask = cell4_segment(s, mask, n, cfg.seg)
  }
  // 被定址位置清單與距離
  let idx : Array[Int32] = []
  let dist : Array[Int32] = []
  let mut m : Int32 = 0
  for i in 0..<n {
    if mask[i] {
      idx.push(i)
      dist.push(t - ring.pos[i])
      m = m + 1
    }
  }
  // 格2：逐頭權重與輸出（並聯透鏡），α 取各頭平均作為寫入權重
  let out : Array[Double] = []
  for _j in 0..<dim {
    out.push(0.0)
  }
  let alpha : Array[Double] = []
  for _i in 0..<n {
    alpha.push(0.0)
  }
  // 窗口為空（K=0 或全遮）時輸出為零向量，不呼叫權重核
  for h in 0..<(if m > 0 { cfg.heads } else { 0 }) {
    let sc : Array[Double] = []
    for p in 0..<m {
      sc.push(dot_head(q, ring.keys[idx[p]], h, cfg.d) / scale)
    }
    let ah = cell2_weights(sc, dist, w.bias, m)
    for p in 0..<m {
      let i = idx[p]
      alpha[i] = alpha[i] + ah[p] / cfg.heads.to_double()
      for j in 0..<cfg.d {
        let jj = h * cfg.d + j
        out[jj] = out[jj] + ah[p] * ring.vals[i][jj]
      }
    }
  }
  // 格5：反向寫入（僅在提供目標且開啟時）
  match target {
    Some(tg) if cfg.use_put => {
      let delta : Array[Double] = []
      for j in 0..<dim {
        delta.push(tg[j] - out[j])
      }
      let (wrote, e) = cell5_put(
        ring.vals,
        alpha,
        n,
        delta,
        cfg.gamma,
        dim,
        cfg.eta,
        cfg.tau,
      )
      (out, wrote, e)
    }
    _ => (out, false, 0.0)
  }
}
