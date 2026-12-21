///|
/// ================================================================
/// §5.1 因子化嵌入與綁定輸出頭
/// ---------------------------------------------------------------
/// 詞嵌入不用 V×d 大表：只存「葉」向量（256 位元組＋18 特殊 token，共 274 列），
/// 每個詞元的向量＝其 BPE 合併樹所有葉的向量之和（樹葉合成）。
/// 參數量 = 葉數 × d，與詞表大小 V 無關（V 只影響合併表，不影響參數）。
/// 輸出頭綁定同一組合成向量：logit_v = <狀態投影, vec(v)> ＋ unigram 偏置[v]。
/// （稀疏搭配核 BSR 另由 sheaf.bsr_* 承擔，此處不含。）
/// ================================================================

///|
/// 因子化嵌入：葉表（row-major，nleaf×d）與每個詞元的葉清單快取。
pub(all) struct FactorEmb {
  d : Int32
  nleaf : Int32
  leaf : Array[Double]
  leaves_of : Array[Array[Int32]] // 詞元 id → 葉 id 清單（含 <unk> 為空）
}

///|
/// 葉 id：位元組 b → b（0–255）；特殊 token 第 k 個 → 256 + k。
fn factor_leaves_expand(b : BpeModel, id : Int32, out : Array[Int32]) -> Unit {
  let c = b.chars.length()
  let sb0 = c + b.merges.length()
  if id >= 0 && id < c {
    out.push(id)
  } else if id >= c && id < sb0 {
    let p = b.merges[id - c]
    factor_leaves_expand(b, p.0, out)
    factor_leaves_expand(b, p.1, out)
  } else if id >= sb0 && id < sb0 + b.specials.length() {
    out.push(c + (id - sb0))
  }
}

///|
/// 建立因子化嵌入（葉向量以確定性偽隨機初始化，振幅 ±0.1）。
pub fn factor_emb_new(b : BpeModel, d : Int32, seed : Int64) -> FactorEmb {
  let nleaf = b.chars.length() + b.specials.length()
  let mut s = seed
  let leaf : Array[Double] = []
  for _ in 0..<(nleaf * d) {
    s = s * 6364136223846793005L + 1442695040888963407L
    let u = ((s >> 11) & 0xFFFFFFL).to_double() / 16777216.0
    leaf.push((u - 0.5) * 0.2)
  }
  let v = bpe_vocab(b)
  let leaves_of : Array[Array[Int32]] = []
  for id in 0..<v {
    let out : Array[Int32] = []
    factor_leaves_expand(b, id, out)
    leaves_of.push(out)
  }
  leaves_of.push([]) // <unk>
  FactorEmb::{ d, nleaf, leaf, leaves_of, }
}

///|
/// 參數量（非零權重數口徑：葉數 × d）。
pub fn factor_param_count(fe : FactorEmb) -> Int32 {
  fe.nleaf * fe.d
}

///|
/// 詞元向量：其葉向量之和。
pub fn factor_token_vec(fe : FactorEmb, id : Int32) -> Array[Double] {
  let out = Array::make(fe.d, 0.0)
  for lf in fe.leaves_of[id] {
    for k in 0..<fe.d {
      out[k] = out[k] + fe.leaf[lf * fe.d + k]
    }
  }
  out
}

///|
/// 綁定輸出頭：logit_v = <state, vec(v)> + bias[v]（v 含 <unk>，長度 V+1）。
pub fn factor_logits(
  fe : FactorEmb,
  state : Array[Double],
  bias : Array[Double],
) -> Array[Double] {
  let n = fe.leaves_of.length()
  let out : Array[Double] = []
  for v in 0..<n {
    let tv = factor_token_vec(fe, v)
    let mut acc = bias[v]
    for k in 0..<fe.d {
      acc = acc + state[k] * tv[k]
    }
    out.push(acc)
  }
  out
}
