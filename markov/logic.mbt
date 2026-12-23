///|
/// ================================================================
/// 命題規則：同一條規則的兩種編譯
/// ---------------------------------------------------------------
/// 規則 `Clause(body, head)` 讀作 ⋀body → ⋁head，變數以編號表示。
///   head 為空：完整性約束（body 不可同時為真）；body 為空：事實／選言。
/// 一階規則的接地就是對論域的每組代入各產生一條 `Clause`。
///
/// 兩個後端各有所長，結果必須相同：
///   決策圖  `compile`：全體模型的 ZDD；原子獨立時一次掃描得全部後驗，
///           適合規則多而結構規律（圖小但誘導寬度大）的情形。
///   勢表    `Clause::factor`：每條規則一張 0/1 勢表，可與 BN 的 CPD 相乘，
///           交給 `sum_product`；原子之間有機率相依時用它。
/// 定理：
///   T-lg-1 【兩後端一致】Σ_{x⊨R} Π p(x) = sum_product(CPD ∪ 規則勢表)。
///   T-lg-2 【規則即證據】以規則條件化等於貝氏更新；單元規則退化為觀測。
///   T-lg-3 【最小衝突規則】可滿足性對取子集封閉，`rule_conflict` 給出去掉任一條
///          即可滿足的核。
///   T-lg-4 【最省修復】`rule_repair` 給出撤回代價最小、其餘即可滿足的規則集
///          （T-fk-3；規則集與模型族都不展開）。
/// BN 也能整個交給決策圖（T-zdd-5，`wmc_posterior`）：規則與條件機率同圖。

///|
/// ⋀body → ⋁head。
pub struct Clause {
  body : Array[Int32]
  head : Array[Int32]
}

///|
pub fn Clause::Clause(body : Array[Int32], head : Array[Int32]) -> Clause {
  guard (body + head).all(v => v >= 0) else {
    abort("Clause: negative variable")
  }
  { body, head, }
}

///|
/// 規則提及的變數（可重複）。
pub fn Clause::scope(self : Clause) -> Array[Int32] {
  self.body + self.head
}

///|
/// 指示勢表 1[規則成立]。
pub fn Clause::factor(self : Clause) -> Potential {
  Potential::tabulate(self.scope(), bit => {
    if self.body.all(v => bit(v) == 1) && self.head.all(v => bit(v) == 0) {
      0.0
    } else {
      1.0
    }
  })
}

///|
/// 滿足全部規則的模型族（集合 = 為真的原子）。每條規則從族中剔除一個方體。
pub fn compile(z : Zdd, rules : Array[Clause]) -> Int32 {
  rules.fold(init=zdd_cube(z), (f, r) => {
    zdd_diff(z, f, zdd_cube(z, yes=r.body, no=r.head))
  })
}

///|
/// T-lg-3 極小的不可滿足規則集（規則編號）；可滿足時回 `None`。
pub fn rule_conflict(n : Int32, rules : Array[Clause]) -> Array[Int32]? {
  conflict_core(Array::makei(rules.length(), k => k), satisfiable(n, rules))
}

///|
/// T-lg-4 撤回代價最小的規則集（規則編號）；已可滿足時為空。代價預設每條為 1。
pub fn rule_repair(
  n : Int32,
  rules : Array[Clause],
  cost~ : Array[Double] = Array::make(rules.length(), 1.0),
) -> Array[Int32] {
  guard cost.length() == rules.length() else {
    abort("rule_repair: one cost per rule")
  }
  // 空規則集必可滿足，故修復必存在
  cheapest_repair(cost, satisfiable(n, rules)).unwrap()
}

///|
/// 判定編號為 ids 的規則能否同時成立；各次判定共用同一張唯一表。
fn satisfiable(n : Int32, rules : Array[Clause]) -> (Array[Int32]) -> Bool {
  let z = Zdd(n)
  ids => compile(z, ids.map(k => rules[k])) != 0
}

///|
/// 父節點先於子節點的次序。
fn topo_order(dag : Dag) -> Array[Int32] {
  let done = Array::make(dag.n, false)
  let out = []
  while out.length() < dag.n {
    for v in 0..<dag.n {
      if !done[v] && dag.par[v].all(p => done[p]) {
        done[v] = true
        out.push(v)
      }
    }
  }
  out
}

///|
/// T-zdd-5 決策圖後端的 BN 推論：回傳 P(規則成立) 與每個節點的 P(X_v=1 | 規則)。
/// 規則機率為 0 時回 `None`。與逐節點呼叫 `cf_query(rules=)` 同值；這裡一次編譯、
/// 一次掃描得到全部節點，代價是圖的大小取決於原子次序而非誘導寬度。
pub fn wmc_posterior(
  dag : Dag,
  cpds : Array[Kernel],
  rules~ : Array[Clause] = [],
) -> (Double, Array[Double])? {
  check_cpds(dag, cpds)
  // 每個節點的參數原子緊接在其狀態原子之前，圖才會窄
  let (w, out) : (Array[Double], Array[Double]) = ([], [])
  let state = Array::make(dag.n, 0)
  for v in topo_order(dag) {
    for r in 0..<cpds[v].rows {
      w.push(at(cpds[v], r, 1))
      out.push(at(cpds[v], r, 0))
    }
    state[v] = w.length()
    w.push(1.0)
    out.push(1.0)
  }
  guard rules.all(r => r.scope().all(v => v < dag.n)) else {
    abort("wmc_posterior: rule out of range")
  }
  let z = Zdd(w.length())
  let mut root = zdd_cube(z)
  let forbid = (yes, no) => root = zdd_diff(z, root, zdd_cube(z, yes~, no~))
  for v in 0..<dag.n {
    let rows = cpds[v].rows
    for r in 0..<rows {
      let theta = state[v] - rows + r
      let (yes, no) = ([], [])
      for i, p in dag.par[v] {
        if ((r >> i) & 1) == 1 {
          yes.push(state[p])
        } else {
          no.push(state[p])
        }
      }
      forbid([..yes, theta], [..no, state[v]])
      forbid([..yes, state[v]], [..no, theta])
    }
  }
  for r in rules {
    forbid(r.body.map(v => state[v]), r.head.map(v => state[v]))
  }
  let (total, mass) = zdd_marginals(z, root, w, out~)
  if total > 0.0 {
    Some((total, state.map(id => mass[id] / total)))
  } else {
    None
  }
}
