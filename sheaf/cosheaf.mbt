///|
/// ---------------- 範疇4：超圖餘層黏合（cosheaf gluing over hypergraph） ----------------
/// 預層（限制）的對偶：餘層把各超邊上的局部資料（勢函式 φ_e）沿包含
/// 【共變】推送並相乘黏合成全域，再經邊緣化／歸一得聯合與分割函數。
///   glue：Z = Σ_x Π_e φ_e(x|_e)；聯合 p(x) = Π_e φ_e(x|_e) / Z。
/// 演算法：
///   直接法 —— 枚舉 2^n 求積求和（小 n 基準）。
///   消去法 —— 因子連接（join）＋沿消去序逐變數求和（樹分解友好；
///             消去序取自 junction_tree 之 PEO）。
/// 定理：
///   T4-coh-1 【餘層黏合 = 乘積核算】消去法 Z = 直接法 Z（殘差 0）。
///   T4-coh-2 【邊緣保真】黏合聯合在每超邊之邊緣 ∝ φ_e·其餘（以直接
///             邊緣化比對；殘差 0）。
///   T4-coh-3 【黏合結合律】因子相乘黏合可任意分組（(φ₁φ₂)φ₃ = φ₁(φ₂φ₃)）。

///|
/// 餘層資料：超圖 + 每超邊一條勢函式（rank 編碼因子）。
pub struct Cosheaf {
  h : Hypergraph
  pots : Array[Factor]
}

///|
/// 建構：pots[i].mask 須 = h.edges[i]。
pub fn Cosheaf::Cosheaf(h : Hypergraph, pots : Array[Factor]) -> Cosheaf {
  if pots.length() != h.edges.length() {
    abort("Cosheaf: one potential per hyperedge")
  }
  for i in 0..<pots.length() {
    if pots[i].mask != h.edges[i] {
      abort("Cosheaf: potential mask must equal hyperedge")
    }
  }
  Cosheaf::{ h, pots, }
}

///|
/// 因子連接（不同遮罩）：結果遮罩 = 聯集；表值 = 兩表依 rank 投影相乘。
pub fn factor_join(a : Factor, b : Factor) -> Factor {
  let m = a.mask | b.mask
  let sz = 1 << popc(m)
  let out = Array::make(sz, 0.0)
  for t in 0..<sz {
    let key = @markov.expand_key(t, m)
    out[t] = a.tab[@markov.rank_of(key & a.mask, a.mask)] *
      b.tab[@markov.rank_of(key & b.mask, b.mask)]
  }
  Factor::{ mask: m, tab: out, }
}

///|
/// 因子總和（消去全部變數，留純量）。
pub fn factor_total(f : Factor) -> Double {
  f.tab.fold(init=0.0, fn(acc, x) { acc + x })
}

///|
/// 消去法分割函數：沿 elim_order 依序 Σ_{v}（每次先 join 所有含 v 之因子）。
/// 不在任何超邊之頂點勢恆為 1、各貢獻因子 2；elim_order 未盡之變數於末尾
/// 一併求和，故結果與消去序無關。
pub fn partition_elimination(c : Cosheaf, elim_order : Array[Int32]) -> Double {
  let fs = Array::makei(c.pots.length(), fn(i) { c.pots[i] })
  for v in elim_order {
    // 收集含 v 之因子，逐一 join 成一個，再 eliminate
    let cur = Array::make(0, c.pots[0]) // 佔位（下方重填）
    cur.clear()
    let rest = Array::make(0, c.pots[0])
    rest.clear()
    for f in fs {
      if ((f.mask >> v) & 1) == 1 {
        cur.push(f)
      } else {
        rest.push(f)
      }
    }
    if cur.length() > 0 {
      let mut acc = cur[0]
      for i in 1..<cur.length() {
        acc = factor_join(acc, cur[i])
      }
      acc = eliminate(acc, v)
      rest.push(acc)
    }
    fs.clear()
    for f in rest {
      fs.push(f)
    }
  }
  // 剩餘因子可能共享未消去之變數：先 join 再求和
  let mut z = 1.0
  if fs.length() > 0 {
    let mut acc = fs[0]
    for i in 1..<fs.length() {
      acc = factor_join(acc, fs[i])
    }
    z = factor_total(acc)
  }
  let mut covered = 0
  for f in c.pots {
    covered = covered | f.mask
  }
  for v in 0..<c.h.n {
    if ((covered >> v) & 1) == 0 {
      z = z * 2.0
    }
  }
  z
}

///|
/// 直接法聯合權重表（未歸一）：長 2^n 的全域位元表。
pub fn glue_weights(c : Cosheaf) -> Array[Double] {
  let n = c.h.n
  let total = 1 << n
  Array::makei(total, fn(col) {
    let mut p = 1.0
    for f in c.pots {
      p = p * f.tab[@markov.rank_of(col & f.mask, f.mask)]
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
/// T4-coh-1 殘差：|Z_elim − Z_direct|（以 PEO 消去序）。
pub fn cosheaf_glue_residual(c : Cosheaf) -> Double {
  let w = glue_weights(c)
  let mut zd = 0.0
  for x in w {
    zd = zd + x
  }
  // 消去序 = primal 之 PEO（樹分解友好）
  let ord = mcs_order(primal_graph(c.h))
  let ze = partition_elimination(c, ord)
  (zd - ze).abs() / (1.0 + zd)
}

///|
/// T4-coh-2 邊緣保真殘差：黏合聯合對每超邊遮罩之直接邊緣 vs 消去路徑邊緣。
/// （以 join-then-eliminate 剩餘遮罩因子之歸一表比對全表邊緣。）
pub fn cosheaf_edge_residual(c : Cosheaf, k : Int32) -> Double {
  let j = glue_cosheaf(c)
  let e = c.h.edges[k]
  let marg_direct = @markov.restrict(j, j.cols - 1, e)
  // 消去其餘變數：加入全部勢函式，消去除 e 之位元
  let ord = mcs_order(primal_graph(c.h))
  let fs = Array::makei(c.pots.length(), fn(i) { c.pots[i] })
  let kept = Array::make(0, c.pots[0])
  kept.clear()
  let mut acc = fs[0]
  for i in 1..<fs.length() {
    acc = factor_join(acc, fs[i])
  }
  for v in ord {
    if ((e >> v) & 1) == 0 {
      if ((acc.mask >> v) & 1) == 1 {
        acc = eliminate(acc, v)
      }
    }
  }
  // 對 acc（遮罩 ⊇ e）取 e 邊緣 → 歸一 → 比對
  let mut z = 0.0
  for x in acc.tab {
    z = z + x
  }
  let sz = 1 << popc(e)
  let got = Array::make(sz, 0.0)
  for t in 0..<(1 << popc(acc.mask)) {
    let key = @markov.expand_key(t, acc.mask)
    if (key & acc.mask) == key {
      got[@markov.rank_of(key & e, e)] = got[@markov.rank_of(key & e, e)] +
        acc.tab[t] / z
    }
  }
  let mut mx = 0.0
  for i in 0..<sz {
    // 兩側皆為緊密 rank 打包（restrict 回傳 2^{|e|} 表）
    let d = (got[i] - @markov.at(marg_direct, 0, i)).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-coh-3 結合律殘差：((φ₁φ₂)φ₃) 與 (φ₁(φ₂φ₃)) 之表差（同遮罩）。
pub fn pot_product_assoc_residual(a : Factor, b : Factor, c : Factor) -> Double {
  let l = factor_join(factor_join(a, b), c)
  let r = factor_join(a, factor_join(b, c))
  if l.mask != r.mask || l.tab.length() != r.tab.length() {
    return 1.0e300
  }
  let mut mx = 0.0
  for i in 0..<l.tab.length() {
    let d = (l.tab[i] - r.tab[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}
