///|
/// ================================================================
/// 可微 CE 訓練步 ＋ 同後端逐位 checkpoint（§11 P3）
/// ---------------------------------------------------------------
/// 參數範圍：有序融合 FactorEmb（leaf/γ/A/B vals）＋ `b_vocab` bias；
/// 狀態 h 為外部輸入（讀出投影不在本層）。反向：`dL/dlogits`（ce_grad）
/// → 逐詞元 `e_grad = g·h` → merge DAG 逆拓撲（子女 id < 本點，故 id
/// 降序一遍）分攤 A^T/B^T/γ → 葉累積；動量 SGD（`m ← β·m + g`、
/// `θ ← θ − lr·m`）→ `e_cache_refresh`（version+1）。
/// checkpoint 含 RNG 狀態、optimizer 動量、E_cache 版本號——restore
/// 後同後端逐位可續（P3 閘）。
/// ================================================================

///|
/// CE 訓練狀態（BPE 模型參照＋參數＋optimizer 動量＋RNG＋步數）。
pub(all) struct CeTrainState {
  b : BpeModel
  fe : FusionEmb
  ec : ECache
  bias : Array[Double] // b_vocab（V+1，可學）
  mom_leaf : Array[Double]
  mom_gamma : Array[Double]
  mom_a : Array[Double]
  mom_b : Array[Double]
  mom_bias : Array[Double]
  mut rng : Rng
  mut steps : Int64
  mut lr : Double
  mut beta : Double
}

///|
/// 建立訓練狀態（動量零初始化；RNG 以 seed 起鏈）。
pub fn ce_train_new(
  b : BpeModel,
  d : Int32,
  seed : Int64,
  rng_seed : UInt64,
  lr : Double,
  beta : Double,
) -> CeTrainState {
  let fe = fusion_emb_new(b, d, seed)
  let ec = e_cache_build(fe, b)
  let vsz = bpe_vocab(b) + 1
  CeTrainState::{
    b,
    fe,
    ec,
    bias: Array::make(vsz, 0.0),
    mom_leaf: Array::make(fe.nleaf * fe.d, 0.0),
    mom_gamma: Array::make(fe.d, 0.0),
    mom_a: Array::make(fe.d * fe.nnz_row, 0.0),
    mom_b: Array::make(fe.d * fe.nnz_row, 0.0),
    mom_bias: Array::make(vsz, 0.0),
    rng: rng_new(rng_seed),
    steps: 0,
    lr,
    beta,
  }
}

///|
/// 訓練一步（h = 外部狀態、target、w = loss 權重）。
/// `w = 0` → 遮罩段：無任何參數更新（梯度精確 0）。
pub fn ce_train_step(
  ts : CeTrainState,
  h : Array[Double],
  target : Int32,
  w : Double,
) -> Unit {
  if w == 0.0 {
    return
  }
  let fe = ts.fe
  let ec = ts.ec
  let d = fe.d
  let vsz = ec.vsz
  let c = ts.b.chars.length()
  let sb0 = c + ts.b.merges.length()
  let g = ce_grad(ec, h, ts.bias, target, w)
  // e_grad[v] = g[v]·h（初值）
  let egrad : Array[Double] = []
  for v in 0..<vsz {
    for k in 0..<d {
      egrad.push(g[v] * h[k])
    }
  }
  let gleaf : Array[Double] = Array::make(fe.nleaf * d, 0.0)
  let ggamma : Array[Double] = Array::make(d, 0.0)
  let ga : Array[Double] = Array::make(d * fe.nnz_row, 0.0)
  let gb : Array[Double] = Array::make(d * fe.nnz_row, 0.0)
  // 逆拓撲：merge id 降序（子女 < 本點 → 降序時子 Grad 已完整）
  let mut id = sb0 - 1
  while id >= c {
    let p = ts.b.merges[id - c]
    let a = p.0
    let bc = p.1
    let u : Array[Double] = Array::make(d, 0.0)
    for i in 0..<d {
      let mut acc = 0.0
      for k in 0..<fe.nnz_row {
        let j = fusion_col(i, k, d, fe.nnz_row)
        acc = acc + fe.a_val[i * fe.nnz_row + k] * ec.tab[a * d + j]
        acc = acc + fe.b_val[i * fe.nnz_row + k] * ec.tab[bc * d + j]
      }
      u[i] = acc
    }
    // dL/du = γ ⊙ e_grad[id]；dL/dγ += u ⊙ e_grad
    let dl_du : Array[Double] = Array::make(d, 0.0)
    for i in 0..<d {
      let ge = egrad[id * d + i]
      dl_du[i] = fe.gamma[i] * ge
      ggamma[i] = ggamma[i] + u[i] * ge
      for k in 0..<fe.nnz_row {
        let j = fusion_col(i, k, d, fe.nnz_row)
        ga[i * fe.nnz_row + k] = ga[i * fe.nnz_row + k] +
          dl_du[i] * ec.tab[a * d + j]
        gb[i * fe.nnz_row + k] = gb[i * fe.nnz_row + k] +
          dl_du[i] * ec.tab[bc * d + j]
        // 分攤到子女 e_grad
        egrad[a * d + j] = egrad[a * d + j] +
          fe.a_val[i * fe.nnz_row + k] * dl_du[i]
        egrad[bc * d + j] = egrad[bc * d + j] +
          fe.b_val[i * fe.nnz_row + k] * dl_du[i]
      }
    }
    id = id - 1
  }
  // 直接詞元 → 葉累積：bytes（leaf row = id）、specials/unk（leaf row = c + (id−sb0)）
  for v in 0..<c {
    for k in 0..<d {
      gleaf[v * d + k] = gleaf[v * d + k] + egrad[v * d + k]
    }
  }
  for v in sb0..<vsz {
    let row = c + (v - sb0)
    for k in 0..<d {
      gleaf[row * d + k] = gleaf[row * d + k] + egrad[v * d + k]
    }
  }
  // 動量 SGD 更新（m ← β·m + g；θ ← θ − lr·m）
  for i in 0..<fe.leaf.length() {
    ts.mom_leaf[i] = ts.beta * ts.mom_leaf[i] + gleaf[i]
    fe.leaf[i] = fe.leaf[i] - ts.lr * ts.mom_leaf[i]
  }
  for i in 0..<fe.gamma.length() {
    ts.mom_gamma[i] = ts.beta * ts.mom_gamma[i] + ggamma[i]
    fe.gamma[i] = fe.gamma[i] - ts.lr * ts.mom_gamma[i]
  }
  for i in 0..<fe.a_val.length() {
    ts.mom_a[i] = ts.beta * ts.mom_a[i] + ga[i]
    fe.a_val[i] = fe.a_val[i] - ts.lr * ts.mom_a[i]
  }
  for i in 0..<fe.b_val.length() {
    ts.mom_b[i] = ts.beta * ts.mom_b[i] + gb[i]
    fe.b_val[i] = fe.b_val[i] - ts.lr * ts.mom_b[i]
  }
  for i in 0..<ts.bias.length() {
    ts.mom_bias[i] = ts.beta * ts.mom_bias[i] + g[i]
    ts.bias[i] = ts.bias[i] - ts.lr * ts.mom_bias[i]
  }
  e_cache_refresh(ec, fe, ts.b)
  ts.steps = ts.steps + 1
}

///|
/// checkpoint 快照（RNG／optimizer 動量／E_cache 版本號／全參數）。
pub(all) struct CeCheckpoint {
  leaf : Array[Double]
  gamma : Array[Double]
  a_val : Array[Double]
  b_val : Array[Double]
  bias : Array[Double]
  mom_leaf : Array[Double]
  mom_gamma : Array[Double]
  mom_a : Array[Double]
  mom_b : Array[Double]
  mom_bias : Array[Double]
  rng_s : UInt64
  steps : Int64
  ec_version : Int32
  lr : Double
  beta : Double
}

///|
/// 拍快照（深拷貝；供跨段續跑逐位比對）。
pub fn ce_checkpoint_take(ts : CeTrainState) -> CeCheckpoint {
  CeCheckpoint::{
    leaf: copy_d(ts.fe.leaf),
    gamma: copy_d(ts.fe.gamma),
    a_val: copy_d(ts.fe.a_val),
    b_val: copy_d(ts.fe.b_val),
    bias: copy_d(ts.bias),
    mom_leaf: copy_d(ts.mom_leaf),
    mom_gamma: copy_d(ts.mom_gamma),
    mom_a: copy_d(ts.mom_a),
    mom_b: copy_d(ts.mom_b),
    mom_bias: copy_d(ts.mom_bias),
    rng_s: ts.rng.s,
    steps: ts.steps,
    ec_version: ts.ec.version,
    lr: ts.lr,
    beta: ts.beta,
  }
}

///|
/// 復原快照（參數/動量逐位寫回；E_cache 以參數重算=同位元、
/// version 還原為快照值；RNG 狀態還原）。
pub fn ce_checkpoint_restore(cp : CeCheckpoint, ts : CeTrainState) -> Unit {
  for i in 0..<cp.leaf.length() {
    ts.fe.leaf[i] = cp.leaf[i]
  }
  for i in 0..<cp.gamma.length() {
    ts.fe.gamma[i] = cp.gamma[i]
  }
  for i in 0..<cp.a_val.length() {
    ts.fe.a_val[i] = cp.a_val[i]
  }
  for i in 0..<cp.b_val.length() {
    ts.fe.b_val[i] = cp.b_val[i]
  }
  for i in 0..<cp.bias.length() {
    ts.bias[i] = cp.bias[i]
  }
  for i in 0..<cp.mom_leaf.length() {
    ts.mom_leaf[i] = cp.mom_leaf[i]
  }
  for i in 0..<cp.mom_gamma.length() {
    ts.mom_gamma[i] = cp.mom_gamma[i]
  }
  for i in 0..<cp.mom_a.length() {
    ts.mom_a[i] = cp.mom_a[i]
  }
  for i in 0..<cp.mom_b.length() {
    ts.mom_b[i] = cp.mom_b[i]
  }
  for i in 0..<cp.mom_bias.length() {
    ts.mom_bias[i] = cp.mom_bias[i]
  }
  ts.rng.s = cp.rng_s
  ts.steps = cp.steps
  ts.lr = cp.lr
  ts.beta = cp.beta
  e_cache_refresh(ts.ec, ts.fe, ts.b)
  ts.ec.version = cp.ec_version
}

///|
fn copy_d(a : Array[Double]) -> Array[Double] {
  let out : Array[Double] = []
  for x in a {
    out.push(x)
  }
  out
}
