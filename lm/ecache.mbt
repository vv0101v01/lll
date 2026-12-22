///|
/// ================================================================
/// §4.2/§5.1 E_cache ＋有序融合 FactorEmb ＋可微 CE（P2 新設計）
/// ---------------------------------------------------------------
/// 葉表 `nleaf×d`（288 口徑 = 256 byte + 31 special + 1 unk，`<unk>`
/// 葉非零）；有序融合 `e_ab = γ_emb ⊙ (A·e_left + B·e_right)`，A/B 同
/// 凍結拓撲（每列 `nnz_row = min(16,d)` 個非零）但 vals 異種初始化
/// （A≠B → `e_ab ≠ e_ba`，修「順序盲」）。
/// `E_cache`：`vsz×d` 派生快取（非可學權重），按 merge DAG 拓撲序
/// 刷新（先葉後內點，id 升序即拓撲序：子女 id < 本點），`version`
/// 隨刷新遞增；logits = `E_cache·state + b_vocab`（`<unk>` 列遮罩
/// −1e300，輸出層無 unk，§5.1）。可微 CE 於 loss 層吃 `w_loss`
/// （遮罩段 loss=0、logit 梯度精確 0）。
/// ================================================================

///|
/// 有序融合因子嵌入（可學：leaf、γ_emb、A/B vals；拓撲凍結）。
pub(all) struct FusionEmb {
  d : Int32 // 向量維
  nleaf : Int32 // 256 + 31 + 1(unk)
  leaf : Array[Double] // nleaf×d（row-major）
  gamma : Array[Double] // γ_emb（d）
  nnz_row : Int32 // 每列非零數 = min(16, d)
  a_val : Array[Double] // A vals（d×nnz_row，對應 a_col）
  b_val : Array[Double] // B vals（d×nnz_row，對應 b_col；與 A 異種）
}

///|
/// 凍結拓撲：列 i 的第 k 個非零欄位（A/B 共用；行內必異，nnz_row ≤ d）。
fn fusion_col(i : Int32, k : Int32, d : Int32, nnz_row : Int32) -> Int32 {
  (i * nnz_row + k) % d
}

///|
/// 建立有序融合嵌入（leaf ±0.1 確定性偽隨機；A/B 以異種 seed 初始化
/// 保證 A≠B；γ_emb = 1）。
pub fn fusion_emb_new(b : BpeModel, d : Int32, seed : Int64) -> FusionEmb {
  let nleaf = b.chars.length() + b.specials.length() + 1 // +1 = <unk> 葉
  let nnz_row = if d < 16 { d } else { 16 }
  let mut s = seed
  let next = fn() -> Double {
    s = s * 6364136223846793005L + 1442695040888963407L
    let u = ((s >> 11) & 0xFFFFFFL).to_double() / 16777216.0
    (u - 0.5) * 0.2
  }
  let leaf : Array[Double] = []
  for _ in 0..<(nleaf * d) {
    leaf.push(next())
  }
  let gamma : Array[Double] = []
  for _ in 0..<d {
    gamma.push(1.0)
  }
  let a_val : Array[Double] = []
  for _ in 0..<(d * nnz_row) {
    a_val.push(next())
  }
  let b_val : Array[Double] = []
  for _ in 0..<(d * nnz_row) {
    b_val.push(next())
  }
  FusionEmb::{ d, nleaf, leaf, gamma, nnz_row, a_val, b_val, }
}

///|
/// 參數量（nnz 口徑：leaf 全非零 + A/B 各 d×nnz_row + γ d）。
pub fn fusion_param_count(fe : FusionEmb) -> Int32 {
  fe.nleaf * fe.d + 2 * fe.d * fe.nnz_row + fe.d
}

///|
/// 有序融合一步：`out = γ ⊙ (A·left + B·right)`（A≠B → 順序敏感）。
pub fn fusion_combine(
  fe : FusionEmb,
  left : Array[Double],
  right : Array[Double],
) -> Array[Double] {
  let d = fe.d
  let out = Array::make(d, 0.0)
  for i in 0..<d {
    let mut acc = 0.0
    for k in 0..<fe.nnz_row {
      let j = fusion_col(i, k, d, fe.nnz_row)
      acc = acc + fe.a_val[i * fe.nnz_row + k] * left[j]
      acc = acc + fe.b_val[i * fe.nnz_row + k] * right[j]
    }
    out[i] = fe.gamma[i] * acc
  }
  out
}

///|
/// 直算詞元向量（非快取路徑；葉直取、merge 依 id 升序=拓撲序、
/// special 直取對應葉、`<unk>` 取第 288 葉非零）。
pub fn fusion_token_vec(
  fe : FusionEmb,
  b : BpeModel,
  id : Int32,
) -> Array[Double] {
  let c = b.chars.length()
  let ns = b.specials.length()
  let sb0 = c + b.merges.length()
  let d = fe.d
  if id >= 0 && id < c {
    let out = Array::make(d, 0.0)
    for k in 0..<d {
      out[k] = fe.leaf[id * d + k]
    }
    return out
  }
  if id >= c && id < sb0 {
    let p = b.merges[id - c]
    let l = fusion_token_vec(fe, b, p.0)
    let r = fusion_token_vec(fe, b, p.1)
    return fusion_combine(fe, l, r)
  }
  if id >= sb0 && id < sb0 + ns {
    let li = c + (id - sb0)
    let out = Array::make(d, 0.0)
    for k in 0..<d {
      out[k] = fe.leaf[li * d + k]
    }
    return out
  }
  // <unk>（id = sb0+ns = vocab）：第 288 葉非零
  let li = c + ns
  let out = Array::make(d, 0.0)
  for k in 0..<d {
    out[k] = fe.leaf[li * d + k]
  }
  out
}

///|
/// E_cache 派生快取（非可學；version 供 P3 checkpoint 版本號）。
pub(all) struct ECache {
  d : Int32
  vsz : Int32 // V+1（含 <unk> 列）
  tab : Array[Double] // vsz×d（row-major）
  mut version : Int32
}

///|
/// 構建 E_cache（merge DAG 拓撲序：id 升序一次成型；version = 0）。
pub fn e_cache_build(fe : FusionEmb, b : BpeModel) -> ECache {
  let vsz = bpe_vocab(b) + 1
  let ec = ECache::{
    d: fe.d,
    vsz,
    tab: Array::make(vsz * fe.d, 0.0),
    version: 0,
  }
  e_cache_fill(ec, fe, b)
  ec
}

///|
/// 拓撲序填充（先葉後內點；子女 id < 本點故單遍升序即合法）。
fn e_cache_fill(ec : ECache, fe : FusionEmb, b : BpeModel) -> Unit {
  let c = b.chars.length()
  let ns = b.specials.length()
  let sb0 = c + b.merges.length()
  let d = fe.d
  let mut id = 0
  while id < ec.vsz {
    let src : Array[Double] = if id < c {
      let out = Array::make(d, 0.0)
      for k in 0..<d {
        out[k] = fe.leaf[id * d + k]
      }
      out
    } else if id < sb0 {
      let p = b.merges[id - c]
      let l = Array::make(d, 0.0)
      let r = Array::make(d, 0.0)
      for k in 0..<d {
        l[k] = ec.tab[p.0 * d + k]
        r[k] = ec.tab[p.1 * d + k]
      }
      fusion_combine(fe, l, r)
    } else if id < sb0 + ns {
      let li = c + (id - sb0)
      let out = Array::make(d, 0.0)
      for k in 0..<d {
        out[k] = fe.leaf[li * d + k]
      }
      out
    } else {
      let li = c + ns
      let out = Array::make(d, 0.0)
      for k in 0..<d {
        out[k] = fe.leaf[li * d + k]
      }
      out
    }
    for k in 0..<d {
      ec.tab[id * d + k] = src[k]
    }
    id = id + 1
  }
}

///|
/// 參數更新後刷新（拓撲序重算；`version += 1`，P3 checkpoint 核對）。
pub fn e_cache_refresh(ec : ECache, fe : FusionEmb, b : BpeModel) -> Unit {
  e_cache_fill(ec, fe, b)
  ec.version = ec.version + 1
}

///|
/// 綁定讀出 logits = `E_cache·state + bias`；`<unk>` 列（vsz−1）
/// 遮罩 −1e300（輸出層無 unk，§5.1）。
pub fn e_cache_logits(
  ec : ECache,
  state : Array[Double],
  bias : Array[Double],
) -> Array[Double] {
  let out = Array::make(ec.vsz, 0.0)
  for v in 0..<ec.vsz {
    let mut acc = bias[v]
    for k in 0..<ec.d {
      acc = acc + ec.tab[v * ec.d + k] * state[k]
    }
    out[v] = acc
  }
  out[ec.vsz - 1] = -1.0e300
  out
}

///|
/// 可微 CE（loss 層吃 `w_loss`）：回傳 `(Σ w·NLL, Σ w)`。
/// w=0 段 loss 精確 0（遮罩段不進 loss）。
pub fn ce_forward(
  ec : ECache,
  state : Array[Double],
  bias : Array[Double],
  targets : Array[Int32],
  w_loss : Array[Double],
) -> (Double, Double) {
  let n = targets.length()
  let mut s = 0.0
  let mut wt = 0.0
  for t in 0..<n {
    let w = w_loss[t]
    if w == 0.0 {
      continue
    }
    let logits = e_cache_logits(ec, state, bias)
    let tgt = targets[t]
    let mut mx = -1.0e300
    for v in 0..<ec.vsz {
      if logits[v] > mx {
        mx = logits[v]
      }
    }
    let mut z = 0.0
    for v in 0..<ec.vsz {
      z = z + @math.exp(logits[v] - mx)
    }
    let nll = -(logits[tgt] - mx - @math.ln(z))
    s = s + w * nll
    wt = wt + w
  }
  (s, wt)
}

///|
/// 單步 CE 對 logits 的梯度：`w·(softmax − onehot)`；w=0 → 精確全 0
/// （遮罩段梯度=0，P2 閘）。
pub fn ce_grad(
  ec : ECache,
  state : Array[Double],
  bias : Array[Double],
  target : Int32,
  w : Double,
) -> Array[Double] {
  let g = Array::make(ec.vsz, 0.0)
  if w == 0.0 {
    return g
  }
  let logits = e_cache_logits(ec, state, bias)
  let mut mx = -1.0e300
  for v in 0..<ec.vsz {
    if logits[v] > mx {
      mx = logits[v]
    }
  }
  let mut z = 0.0
  for v in 0..<ec.vsz {
    z = z + @math.exp(logits[v] - mx)
  }
  for v in 0..<ec.vsz {
    let p = @math.exp(logits[v] - mx) / z
    g[v] = w * (p - (if v == target { 1.0 } else { 0.0 }))
  }
  g
}
