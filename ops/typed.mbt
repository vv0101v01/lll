///|
/// ---------------- 範疇5.1：有型算子 SMC（TypedOp）----------------
/// 實作結構直接奠基於範疇1 `@markov.Kernel`（零重寫矩陣積／張量／編織／伴隨）：
///   - `TypedOp { inn, out, m }` 表示行向量作用之線性算子 `ℝ^inn → ℝ^out`（`m : out × inn`）；
///   - 所有 SMC 基本運算（id, ∘, ⊗, σ, †, max_diff）直接委派 `@markov`；
///   - 實作 `OperadMorphism` trait，提供 `TypedOp::compose`/`tensor`/`adjoint`/`apply` 方法語法；
///   - 顯式建立範疇1↔範疇5 協變函子 `op_from_markov(k) = kᵀ`（列隨機核 ↦ 行隨機算子）；
///   - 由範疇1 第一同構定理（`@markov.first_iso`/`orth_factor`/`dual_adjoint`）
///     衍生三空間分解演算法（正交投影／對偶配對／商空間低秩瓶頸壓縮）。
///
/// 定理：
///   T5-typed-1 交換律：(f'⊗g')∘(f⊗g) = (f'∘f)⊗(g'∘g)。
///   T5-typed-2 編織對合與自然性：σ∘σ = id、σ∘(f⊗g) = (g⊗f)∘σ；左右單位律。
///   T5-typed-3 範疇1↔5 函子性：op_from_markov(g ∘_M f) = op_from_markov(g) ∘ op_from_markov(f)。
///   T5-typed-4 三空間特化（正交／對偶／商）：`op_orth_check`、`op_dual_check`、`op_quot_check`。

///|
pub(all) struct TypedOp {
  inn : Int32
  out : Int32
  m : @markov.Kernel // out × inn（行向量作用：v ↦ m · v）
}

///|
pub impl OperadMorphism for TypedOp with fn dom(self) -> Int32 {
  self.inn
}

///|
pub impl OperadMorphism for TypedOp with fn cod(self) -> Int32 {
  self.out
}

///|
pub impl OperadMorphism for TypedOp with fn to_kernel(self) -> @markov.Kernel {
  self.m
}

///|
/// 零拷貝包覆既有核 `m`（rows == out, cols == inn）。
pub fn mk_op_view(inn : Int32, out : Int32, m : @markov.Kernel) -> TypedOp {
  guard inn >= 1 && out >= 1 && m.rows == out && m.cols == inn else {
    abort("mk_op_view: shape mismatch")
  }
  TypedOp::{ inn, out, m, }
}

///|
/// 從平面列主序緩衝（out × inn）建立 `TypedOp`。
pub fn mk_op(inn : Int32, out : Int32, vals : Array[Double]) -> TypedOp {
  guard inn >= 1 && out >= 1 && vals.length() == out * inn else {
    abort("mk_op: shape mismatch")
  }
  TypedOp::{ inn, out, m: @markov.mk_flat(out, inn, vals), }
}

///|
/// 取元素 (r, c)。
pub fn op_at(op : TypedOp, r : Int32, c : Int32) -> Double {
  @markov.at(op.m, r, c)
}

///|
/// 單位算子 id_n（委派 `@markov.idn`）。
pub fn op_id(n : Int32) -> TypedOp {
  guard n >= 1 else { abort("op_id: n must be >= 1") }
  TypedOp::{ inn: n, out: n, m: @markov.idn(n), }
}

///|
/// 順序複合 f ∘ g（先 g 後 f；委派 `@markov.matmul`）。
pub fn op_compose(f : TypedOp, g : TypedOp) -> TypedOp {
  guard f.inn == g.out else {
    abort("op_compose: shape mismatch (f.inn != g.out)")
  }
  TypedOp::{ inn: g.inn, out: f.out, m: @markov.matmul(f.m, g.m), }
}

///|
/// 平行張量 f ⊗ g（委派 `@markov.tensor`）。
pub fn op_tensor(f : TypedOp, g : TypedOp) -> TypedOp {
  TypedOp::{
    inn: f.inn * g.inn,
    out: f.out * g.out,
    m: @markov.tensor(f.m, g.m),
  }
}

///|
/// 編織算子 σ_{m,n} : (m ⊗ n) → (n ⊗ m)（委派 `@markov.swap(n, m)`）。
pub fn op_swap(m : Int32, n : Int32) -> TypedOp {
  guard m >= 1 && n >= 1 else { abort("op_swap: sizes must be >= 1") }
  TypedOp::{ inn: m * n, out: n * m, m: @markov.swap(n, m), }
}

///|
/// 伴隨算子 f†（轉置；委派 `@markov.dual_adjoint`）。
pub fn op_adjoint(f : TypedOp) -> TypedOp {
  TypedOp::{ inn: f.out, out: f.inn, m: @markov.dual_adjoint(f.m), }
}

///|
/// 兩算子最大元素絕對差（委派 `@markov.max_diff`）。
pub fn op_max_diff(x : TypedOp, y : TypedOp) -> Double {
  guard x.inn == y.inn && x.out == y.out else {
    abort("op_max_diff: shape mismatch")
  }
  @markov.max_diff(x.m, y.m)
}

///|
/// 算子作用於行向量：`op · v`。
pub fn TypedOp::apply(self : TypedOp, v : Array[Double]) -> Array[Double] {
  guard v.length() == self.inn else { abort("TypedOp::apply: length mismatch") }
  [
    for r in 0..<self.out => {
      let mut acc = 0.0
      for c in 0..<self.inn {
        acc = acc + @markov.at(self.m, r, c) * v[c]
      }
      acc
    }
  ]
}

///|
/// 現代方法語法別名：`f.compose(g)` 表 `f ∘ g`。
pub fn TypedOp::compose(self : TypedOp, g : TypedOp) -> TypedOp {
  op_compose(self, g)
}

///|
/// 現代方法語法別名：`f.tensor(g)` 表 `f ⊗ g`。
pub fn TypedOp::tensor(self : TypedOp, g : TypedOp) -> TypedOp {
  op_tensor(self, g)
}

///|
/// 現代方法語法別名：`f.adjoint()` 表 `f†`。
pub fn TypedOp::adjoint(self : TypedOp) -> TypedOp {
  op_adjoint(self)
}

///|
/// ---------------- 範疇1 ↔ 範疇5 顯式協變函子 ----------------
/// 馬可夫核 `k : X → Y`（列作用 `μ ↦ μ·k`）之轉置 `kᵀ`（行作用 `v ↦ kᵀ·v`）
/// 為從 `FinStoch` 映入 `TypedOp` 之精確單範疇函子：
///   `(f · g)ᵀ = gᵀ · fᵀ` ⟹ `op_from_markov(compose(g, f)) = op_compose(op_from_markov(g), op_from_markov(f))`。
pub fn op_from_markov(k : @markov.Kernel) -> TypedOp {
  TypedOp::{ inn: k.rows, out: k.cols, m: @markov.transpose(k), }
}

///|
/// 逆函子：將 `TypedOp` 映回範疇1 `@markov.Kernel`（rows = inn, cols = out）。
pub fn op_to_markov(op : TypedOp) -> @markov.Kernel {
  @markov.transpose(op.m)
}

///|
/// T5-typed-3 殘差：驗證 `op_from_markov` 保複合與張量積（Cat 1 ↔ Cat 5 橋接）。
pub fn op_markov_functor_residual(
  f : @markov.Kernel,
  g : @markov.Kernel,
) -> Double {
  let lhs = op_from_markov(@markov.compose(g, f))
  let rhs = op_compose(op_from_markov(g), op_from_markov(f))
  let tlhs = op_from_markov(@markov.tensor(f, g))
  let trhs = op_tensor(op_from_markov(f), op_from_markov(g))
  max_err(op_max_diff(lhs, rhs), op_max_diff(tlhs, trhs))
}

///|
/// ---------------- SMC 公理殘差（T5-typed-1 / T5-typed-2）----------------
/// T5-typed-1 交換律殘差：‖(f'⊗g')∘(f⊗g) − (f'∘f)⊗(g'∘g)‖（參數序 f, g, f', g'）。
pub fn interchange_residual(
  f : TypedOp,
  g : TypedOp,
  fp : TypedOp,
  gp : TypedOp,
) -> Double {
  let lhs = op_compose(op_tensor(fp, gp), op_tensor(f, g))
  let rhs = op_tensor(op_compose(fp, f), op_compose(gp, g))
  op_max_diff(lhs, rhs)
}

///|
/// T5-typed-2(a) 編織對合殘差：‖σ_{n,m} ∘ σ_{m,n} − id_{m·n}‖。
pub fn swap_involution_residual(m : Int32, n : Int32) -> Double {
  op_max_diff(op_compose(op_swap(n, m), op_swap(m, n)), op_id(m * n))
}

///|
/// T5-typed-2(b) 編織自然性殘差：‖σ_{out_f, out_g} ∘ (f⊗g) − (g⊗f) ∘ σ_{in_f, in_g}‖。
pub fn swap_natural_residual(f : TypedOp, g : TypedOp) -> Double {
  let lhs = op_compose(op_swap(f.out, g.out), op_tensor(f, g))
  let rhs = op_compose(op_tensor(g, f), op_swap(f.inn, g.inn))
  op_max_diff(lhs, rhs)
}

///|
/// T5-typed-2(c) 左右單位律殘差：max(‖id∘f − f‖, ‖f∘id − f‖)。
pub fn unital_residual(f : TypedOp) -> Double {
  max_err(
    op_max_diff(op_compose(op_id(f.out), f), f),
    op_max_diff(op_compose(f, op_id(f.inn)), f),
  )
}

///|
/// ---------------- 三空間特化（衍生自範疇1 第一同構定理）----------------
/// [正交空間] 正交分解 `op = C · Q`（Q 行正交 `Q Qᵀ = I_r`），委派 `@markov.orth_factor`。
pub fn op_orth_factor(op : TypedOp) -> (TypedOp, TypedOp) {
  let (c, q) = @markov.orth_factor(op.m)
  let r = q.rows
  (mk_op_view(r, op.out, c), mk_op_view(op.inn, r, q))
}

///|
/// [正交空間] 輸入列空間之正交投影 `P = Qᵀ Q`（`P² = P, Pᵀ = P`）。
pub fn op_orth_projector(op : TypedOp) -> TypedOp {
  let (_, q) = op_orth_factor(op)
  op_compose(op_adjoint(q), q)
}

///|
/// [對偶空間] Hilbert 內積配對殘差：`|⟨op·x, y⟩ − ⟨x, op†·y⟩|`。
pub fn op_dual_pairing_residual(
  op : TypedOp,
  x : Array[Double],
  y : Array[Double],
) -> Double {
  guard x.length() == op.inn && y.length() == op.out else {
    abort("op_dual_pairing_residual: length mismatch")
  }
  let ox = op.apply(x)
  let oty = op.adjoint().apply(y)
  let mut lhs = 0.0
  for i in 0..<op.out {
    lhs = lhs + ox[i] * y[i]
  }
  let mut rhs = 0.0
  for j in 0..<op.inn {
    rhs = rhs + x[j] * oty[j]
  }
  (lhs - rhs).abs()
}

///|
/// [商空間] 第一同構低秩瓶頸分解 `op = mono ∘ epi`（委派 `@markov.first_iso`）：
/// 回傳 `(mono : r→out, epi : inn→r, rank)`，FLOPs 自 `out·inn` 降為 `r·(out+inn)`。
pub fn op_quot_factor(op : TypedOp) -> (TypedOp, TypedOp, Int32) {
  let fa = @markov.first_iso(op.m)
  let r = if fa.rank == 0 { 1 } else { fa.rank }
  (mk_op_view(r, op.out, fa.epi), mk_op_view(op.inn, r, fa.mono), fa.rank)
}

///|
/// [正交空間] T5-typed-4a 見證：正交分解重構、Q Qᵀ = I、投影對稱冪等。
pub fn op_orth_check() -> Bool {
  let op = mk_op(4, 3, [
    1.0, 2.0, 0.0, 1.0, 0.0, 1.0, 1.0, 2.0, 1.0, 3.0, 1.0, 3.0,
  ])
  let (c, q) = op_orth_factor(op)
  let recon = op_max_diff(op_compose(c, q), op)
  let qqt = op_max_diff(op_compose(q, op_adjoint(q)), op_id(q.out))
  let p = op_orth_projector(op)
  let idem = op_max_diff(op_compose(p, p), p)
  let sym = op_max_diff(op_adjoint(p), p)
  recon < 1.0e-10 && qqt < 1.0e-10 && idem < 1.0e-10 && sym < 1.0e-10
}

///|
/// [對偶空間] T5-typed-4b 見證：配對恆等式 + 反同態 (g∘f)† = f†∘g† + 對合 f†† = f。
pub fn op_dual_check() -> Bool {
  let f = mk_op(3, 2, [0.5, -1.0, 2.0, 1.5, 0.25, -0.5])
  let g = mk_op(2, 3, [1.0, 0.5, -0.5, 2.0, 0.0, 1.0])
  let pair_e = op_dual_pairing_residual(f, [1.0, -2.0, 0.5], [0.7, -1.3])
  let chain_e = op_max_diff(
    op_adjoint(op_compose(g, f)),
    op_compose(op_adjoint(f), op_adjoint(g)),
  )
  let invol_e = op_max_diff(op_adjoint(op_adjoint(f)), f)
  pair_e < 1.0e-12 && chain_e < 1.0e-12 && invol_e < 1.0e-12
}

///|
/// [商空間] T5-typed-4c 見證：6×6 秩 2 算子經第一同構分解為 6×2 ∘ 2×6，
/// 精確重構且 FLOPs 由 36 降為 2·(6+6) = 24。
pub fn op_quot_check() -> Bool {
  // 6×6 秩 2 矩陣：row i = (i+1)·u + ((i%2)+1)·v
  let u = [1.0, 0.0, 2.0, -1.0, 0.5, 1.0]
  let v = [0.0, 1.0, -1.0, 2.0, 1.0, -0.5]
  let vals = [
    for t in 0..<36 => {
      (t / 6 + 1).to_double() * u[t % 6] +
      (t / 6 % 2 + 1).to_double() * v[t % 6]
    }
  ]
  let op = mk_op(6, 6, vals)
  let (mono, epi, r) = op_quot_factor(op)
  let recon = op_max_diff(op_compose(mono, epi), op)
  let dense_cost = op.inn * op.out
  let fact_cost = r * (op.inn + op.out)
  r == 2 && recon < 1.0e-10 && fact_cost < dense_cost
}
