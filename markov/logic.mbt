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
  let z = Zdd(n)
  conflict_core(Array::makei(rules.length(), k => k), ids => {
    compile(z, ids.map(k => rules[k])) != 0
  })
}
