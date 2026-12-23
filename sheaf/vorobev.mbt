///|
/// ---------------- 範疇4：沃羅比約夫定理與語境性 ----------------
/// 語境 = 變數集與其上的邊緣分佈。問題：這些邊緣是否來自同一個聯合分佈？
/// 定理：
///   T4-vorobev-1a 語境族有連結樹時，兩兩相容 ⟹ 聯合存在。
///   T4-vorobev-1b 沒有連結樹時可能兩兩相容而無聯合（語境性；三角環即是）。
///   T4-vorobev-2 【團樹化約】語境族三角化後的團族有連結樹，故「聯合存在」等價於
///           「存在一組團邊緣 q_K ≥ 0，沿樹兩兩相容，且限制到各語境為 μ_C」。
///           未知數由 2^n 降為 Σ_K 2^{|K|}。
///   T4-vorobev-3 【貝爾不等式即法卡斯憑證】無解時的憑證 y 滿足
///             max_x Σ_C y_C(x_C) ≤ 0 < Σ_C ⟨y_C, μ_C⟩，
///           即一條被資料違反的貝爾型不等式。推導：把每個團的對偶不等式相加，
///           分離集的乘子兩兩抵銷。違反量可用 `bell_violation` 獨立驗算。
///   T4-vorobev-4 【最小衝突核】聯合存在對取子集封閉，故 QuickXplain 給出極小的
///           不相容語境集；`repair_contexts` 給出撤回代價最小、其餘即有聯合的集合
///           （T-fk-3）。

///|
/// 語境族的黏合結果。
pub enum Gluing {
  /// 沿連結樹兩兩相容的團邊緣：聯合分佈的因式形式
  Joint(Array[@markov.Potential])
  /// 每個語境一張係數表 y_C：被違反的不等式 Σ_C y_C ≤ 0
  Contextual(Array[Array[Double]])
}

///|
/// p 在子集 `over` 上的邊緣表。
fn project(p : @markov.Potential, over : Array[Int32]) -> Array[Double] {
  @markov.sum_product([p], keep=over).exact()
}

///|
/// 兩兩相容性。不相容時回憑證：在差異最大的格 s 上取 y_i = 1[x_S = s]、
/// y_j = −1[x_S = s]，其和恆為 0 而期望值為正。
fn pairwise_clash(ctx : Array[@markov.Potential]) -> Array[Array[Double]]? {
  for i, a in ctx {
    for j in 0..<i {
      let b = ctx[j]
      let both = a.vars.filter(v => b.vars.contains(v))
      let (pa, pb) = (project(a, both), project(b, both))
      for s, x in pa {
        let gap = x - pb[s]
        if gap.abs() > 1.0e-9 {
          let mark = (p : @markov.Potential, w) => {
            Array::makei(p.lo.length(), t => {
              let bit = v => (t >> p.vars.search(v).unwrap()) & 1
              if @markov.cell_of(both, bit) == s {
                w
              } else {
                0.0
              }
            })
          }
          let w = if gap > 0.0 { 1.0 } else { -1.0 }
          return Some(
            ctx.mapi((k, p) => {
              if k == i {
                mark(p, w)
              } else if k == j {
                mark(p, -w)
              } else {
                Array::make(p.lo.length(), 0.0)
              }
            }),
          )
        }
      }
    }
  }
  None
}

///|
/// T4-vorobev-1..3 完整判定語境邊緣能否黏合。各 μ_C 須為精確的機率表。
pub fn glue_marginals(ctx : Array[@markov.Potential]) -> Gluing {
  for m in ctx {
    guard m.is_exact() && (m.total().lo - 1.0).abs() <= 1.0e-9 else {
      abort("glue_marginals: each context needs a probability table")
    }
  }
  if pairwise_clash(ctx) is Some(y) {
    return Contextual(y)
  }
  let scopes = ctx.map(m => m.vars)
  if @markov.join_tree(scopes) is Some(_) {
    return Joint(ctx.copy())
  }
  let bags = @markov.clique_cover(scopes)
  guard @markov.join_tree(bags) is Some(tree) else {
    abort("glue_marginals: clique family must have a join tree")
  }
  // 欄 = (團 K, 其組態)；列 = 語境格與分離集格。項：±1
  let base = Array::make(bags.length() + 1, 0)
  for k, bag in bags {
    base[k + 1] = base[k] + (1 << bag.length())
  }
  let rows : Array[(Array[(Int32, Double)], Double)] = []
  let tie = (parts : Array[(Int32, Double)], over : Array[Int32], rhs) => {
    for s in 0..<(1 << over.length()) {
      let row = []
      for part in parts {
        let (k, w) = part
        for t in 0..<(1 << bags[k].length()) {
          let bit = v => (t >> bags[k].search(v).unwrap()) & 1
          if @markov.cell_of(over, bit) == s {
            row.push((base[k] + t, w))
          }
        }
      }
      rows.push((row, rhs(s)))
    }
  }
  for m in ctx {
    let home = bags
      .search_by(b => m.vars.all(v => b.contains(v)))
      .unwrap_or_else(() => abort("glue_marginals: context not covered"))
    tie([(home, 1.0)], m.vars, s => m.lo[s])
  }
  for e in tree {
    let (k, up) = e
    if up >= 0 {
      let cut = bags[k].filter(v => bags[up].contains(v))
      tie([(k, 1.0), (up, -1.0)], cut, _ => 0.0)
    }
  }
  let width = base[bags.length()]
  let a = Array::make(rows.length() * width, 0.0)
  for i, r in rows {
    for e in r.0 {
      a[i * width + e.0] = e.1
    }
  }
  let system = @markov.Kernel::flat(rows=rows.length(), cols=width, a)
  match @markov.farkas(system, rows.map(r => r.1)) {
    Point(x) =>
      Joint(
        bags.mapi((k, bag) => {
          @markov.Potential(bag, x[base[k]:base[k + 1]].to_owned())
        }),
      )
    Refuted(y) => {
      let mut at = 0
      Contextual(
        ctx.map(m => {
          let part = y[at:at + m.lo.length()].to_owned()
          at += m.lo.length()
          part
        }),
      )
    }
  }
}

///|
/// T4-vorobev-3 違反量 Σ_C ⟨y_C, μ_C⟩ − max_x Σ_C y_C(x_C)。
/// 為正即證明這些邊緣沒有聯合分佈；只依賴 y 與 μ，與求解過程無關。
pub fn bell_violation(
  ctx : Array[@markov.Potential],
  y : Array[Array[Double]],
) -> Double {
  let mut value = 0.0
  for k, m in ctx {
    for t, p in m.lo {
      value = value + y[k][t] * p
    }
  }
  value - @markov.max_sum(ctx.mapi((k, m) => (m.vars, y[k])))
}

///|
/// T4-vorobev-4 極小的不相容語境集；有聯合時回 `None`。
/// 先以貝爾憑證的支撐縮小範圍（支撐外的語境與矛盾無關）。
pub fn conflict_contexts(ctx : Array[@markov.Potential]) -> Array[Int32]? {
  guard glue_marginals(ctx) is Contextual(y) else { return None }
  let all = Array::makei(ctx.length(), k => k)
  let hot = all.filter(k => y[k].any(c => c.abs() > 1.0e-9))
  @markov.conflict_core(all, hint=hot, gluable(ctx))
}

///|
/// T4-vorobev-4 撤回代價最小的語境集；已有聯合時為空。代價預設每個語境為 1。
pub fn repair_contexts(
  ctx : Array[@markov.Potential],
  cost~ : Array[Double] = Array::make(ctx.length(), 1.0),
) -> Array[Int32] {
  guard cost.length() == ctx.length() else {
    abort("repair_contexts: one cost per context")
  }
  // 空語境族必有聯合，故修復必存在
  @markov.cheapest_repair(cost, gluable(ctx)).unwrap()
}

///|
fn gluable(ctx : Array[@markov.Potential]) -> (Array[Int32]) -> Bool {
  ids => glue_marginals(ids.map(k => ctx[k])) is Joint(_)
}

///|
/// 沿連結樹次序黏合邊緣的稠密對照：joint_{t} = glue2(joint_{t−1}, marg_t)。
/// 要求各邊緣與當前累積聯集之交集一致（相容性由呼叫端保證）。
pub fn glue_along_tree(
  margs : Array[@markov.Kernel],
  masks : Array[Int32],
  order : Array[Int32],
) -> @markov.Kernel {
  let m = margs.length()
  if masks.length() != m || order.length() != m {
    abort("glue_along_tree: shape mismatch")
  }
  let mut joint = margs[order[0]]
  let mut mask_u = masks[order[0]]
  for oi in order[1:] {
    joint = @markov.glue2(joint, mask_u, margs[oi], masks[oi])
    mask_u = mask_u | masks[oi]
  }
  joint
}

///|
/// 兩個 ±1 變數、均勻邊緣、相關係數 e 的分佈（變數編號 u < v）。
pub fn correlated(u : Int32, v : Int32, e : Double) -> @markov.Potential {
  let (same, differ) = ((1.0 + e) / 4.0, (1.0 - e) / 4.0)
  @markov.Potential([u, v], [same, differ, differ, same])
}
