///|
/// ---------------- 範疇4：超圖餘層黏合（cosheaf gluing over hypergraph） ----------------
/// 預層（限制）的對偶：餘層把各超邊上的局部資料（勢函式 φ_e）沿包含
/// 【共變】推送並相乘黏合成全域，再經邊緣化／歸一得聯合與分割函數。
///   glue：Z = Σ_x Π_e φ_e(x|_e)；聯合 p(x) = Π_e φ_e(x|_e) / Z。
/// 演算法：
///   直接法 —— 枚舉 2^n 求積求和（小 n 基準）。
///   消去法 —— `@markov.sum_product`：逐變數求和，成本只取決於誘導寬度。
/// 定理：
///   T4-coh-1 【餘層黏合 = 乘積核算】消去法 Z = 直接法 Z（殘差 0）。
///   T4-coh-2 【邊緣保真】黏合聯合在每超邊之邊緣 ∝ φ_e·其餘（以直接
///             邊緣化比對；殘差 0）。
///   T4-coh-3 【黏合結合律】因子相乘黏合可任意分組（(φ₁φ₂)φ₃ = φ₁(φ₂φ₃)）。

///|
/// 餘層資料：超圖 + 每超邊一條勢函式。
pub struct Cosheaf {
  h : Hypergraph
  pots : Array[@markov.Potential]
  res : @markov.Kernel? // 黏合聯合預計算；None＝逾枚舉規模上限，run 時動態計算
}

///|
/// 建構：pots[i] 的變數集須 = h.edges[i]。
pub fn Cosheaf::Cosheaf(
  h : Hypergraph,
  pots : Array[@markov.Potential],
) -> Cosheaf {
  if pots.length() != h.edges.length() {
    abort("Cosheaf: one potential per hyperedge")
  }
  for i, p in pots {
    if p.vars != @markov.mask_bits(h.edges[i]) {
      abort("Cosheaf: potential scope must equal hyperedge")
    }
  }
  let c : Cosheaf = { h, pots, res: None, }
  // 黏合須枚舉全部指派（2^n 格）：逾此界者不可建構時枚舉，
  // 大模型仍須可建構以便消去法求分割函數，故留待 run 動態計算。
  if h.n <= 20 {
    { ..c, res: Some(glue_cosheaf(c)), }
  } else {
    c
  }
}

///|
/// 分割函數（消去法）。不在任何超邊之頂點勢恆為 1，各貢獻因子 2。
pub fn partition_elimination(c : Cosheaf) -> Double {
  let z = @markov.sum_product(c.pots, keep=[]).exact()[0]
  let covered = c.h.edges.fold(init=0, (m, e) => m | e)
  z * (1L << (c.h.n - covered.popcnt())).to_double()
}

///|
/// 直接法聯合權重表（未歸一）：長 2^n 的全域位元表。
pub fn glue_weights(c : Cosheaf) -> Array[Double] {
  let n = c.h.n
  let total = 1 << n
  Array::makei(total, fn(col) {
    let mut p = 1.0
    for f in c.pots {
      p = p * f.lo[@markov.cell_of(f.vars, v => (col >> v) & 1)]
    }
    p
  })
}

///|
/// 餘層黏合：歸一聯合（1×2^n Kernel）。
pub fn glue_cosheaf(c : Cosheaf) -> @markov.Kernel {
  let w = glue_weights(c)
  let mut z = 0.0
  for x in w {
    z = z + x
  }
  if z <= 1.0e-300 {
    abort("glue_cosheaf: zero partition function")
  }
  @markov.Kernel::flat(
    rows=1,
    cols=w.length(),
    Array::makei(w.length(), fn(t) { w[t] / z }),
  )
}

///|
/// T4-coh-1 殘差：|Z_elim − Z_direct| / (1 + Z_direct)。
pub fn cosheaf_glue_residual(c : Cosheaf) -> Double {
  let direct = glue_weights(c).fold(init=0.0, (a, b) => a + b)
  (direct - partition_elimination(c)).abs() / (1.0 + direct)
}

///|
/// T4-coh-2 邊緣保真殘差：全表邊緣 vs 只保留超邊 k 的消去結果（歸一後）。
pub fn cosheaf_edge_residual(c : Cosheaf, k : Int32) -> Double {
  let j = glue_cosheaf(c)
  let e = c.h.edges[k]
  let direct = @markov.restrict(j, j.cols - 1, e)
  let got = @markov.sum_product(c.pots, keep=c.pots[k].vars).exact()
  let z = got.fold(init=0.0, (a, b) => a + b)
  tab_gap(
    got.map(x => x / z),
    Array::makei(direct.cols, i => @markov.at(direct, 0, i)),
  )
}

///|
/// T4-coh-3 結合律殘差：((φ₁φ₂)φ₃) 與 (φ₁(φ₂φ₃)) 之表差。
pub fn pot_product_assoc_residual(
  a : @markov.Potential,
  b : @markov.Potential,
  c : @markov.Potential,
) -> Double {
  tab_gap(a.join(b).join(c).lo, a.join(b.join(c)).lo)
}
