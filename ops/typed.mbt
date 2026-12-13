///|
/// ---------------- 範疇5：有型操作元 / 對稱多範疇 ----------------
/// 有型操作元 f : A → B（inn = dim A、out = dim B、矩陣 out×inn row-major）。
/// 複合 = 矩陣乘；張量 = Kronecker 積；交換 = 置換矩陣 τ_{m,n}。
/// 此即自由對稱單oidal 範疇（Vect 之子結構）之可執行模型；
/// 多範疇結構：n 元運算 = A₁⊗…⊗Aₙ → B 之操作元（配對經張量+複合）。
/// 定理：
///   T5-typed-1 交換律 (f'⊗g')∘(f⊗g) = (f'∘f)⊗(g'∘g)（殘差 0）。
///   T5-typed-2 對稱公理：τ∘τ = id、自然性 (g⊗f)∘τ = τ∘(f⊗g)（殘差 0）；
///           單位律 id∘f = f = f∘id。

///|
pub(all) struct TypedOp {
  inn : Int32
  out : Int32
  m : Array[Double] // out×inn row-major
}

///|
pub fn mk_op(inn : Int32, out : Int32, m : Array[Double]) -> TypedOp {
  if inn < 1 || out < 1 || m.length() != out * inn {
    abort("mk_op: shape mismatch")
  }
  TypedOp::{ inn, out, m, }
}

///|
pub fn op_id(n : Int32) -> TypedOp {
  mk_op(
    n,
    n,
    Array::makei(n * n, fn(t) { if t / n == t % n { 1.0 } else { 0.0 } }),
  )
}

///|
/// 複合 f ∘ g（f : B → C、g : A → B；結果 A → C）。
pub fn op_compose(f : TypedOp, g : TypedOp) -> TypedOp {
  if f.inn != g.out {
    abort("op_compose: type mismatch")
  }
  let a = g.inn
  let b = g.out
  let c = f.out
  mk_op(
    a,
    c,
    Array::makei(c * a, fn(t) {
      let i = t / a
      let j = t % a
      let mut s = 0.0
      let mut k = 0
      while k < b {
        s = s + f.m[i * b + k] * g.m[k * a + j]
        k = k + 1
      }
      s
    }),
  )
}

///|
/// 張量（Kronecker 積）f ⊗ g：(A⊗C) → (B⊗D)。
pub fn op_tensor(f : TypedOp, g : TypedOp) -> TypedOp {
  let m = f.out
  let n = f.inn
  let p = g.out
  let q = g.inn
  mk_op(
    n * q,
    m * p,
    Array::makei(m * p * n * q, fn(t) {
      let rc = n * q
      let i = t / rc / p // f 行
      let r2 = t / rc % p // g 行
      let j = t % rc / q // f 列
      let c2 = t % rc % q // g 列
      f.m[i * n + j] * g.m[r2 * q + c2]
    }),
  )
}

///|
/// 交換 τ_{m,n} : (m⊗n) → (n⊗m)；輸入索引 a·n+b ↦ 輸出 b·m+a。
pub fn op_swap(m : Int32, n : Int32) -> TypedOp {
  mk_op(
    m * n,
    n * m,
    Array::makei(n * m * m * n, fn(t) {
      let rc = m * n
      let r = t / rc
      let c = t % rc
      // r = b·m + a（a<m, b<n）⟹ a = r % m、b = r / m；要求 c = a·n + b
      let a = r % m
      let b = r / m
      if c == a * n + b {
        1.0
      } else {
        0.0
      }
    }),
  )
}

///|
/// 操作元最大差（同形）。
pub fn op_max_diff(x : TypedOp, y : TypedOp) -> Double {
  if x.inn != y.inn || x.out != y.out || x.m.length() != y.m.length() {
    return 1.0e300 // 形狀不同：巨大殘差
  }
  let mut mx = 0.0
  for i in 0..<x.m.length() {
    let d = (x.m[i] - y.m[i]).abs()
    if d > mx {
      mx = d
    }
  }
  mx
}

///|
/// T5-typed-1 交換律殘差：(f'⊗g')∘(f⊗g) 與 (f'∘f)⊗(g'∘g)。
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
/// T5-typed-2(1) 對稱對合：τ_{n,m}∘τ_{m,n} = id_{m⊗n}。
pub fn swap_involution_residual(m : Int32, n : Int32) -> Double {
  let lhs = op_compose(op_swap(n, m), op_swap(m, n))
  op_max_diff(lhs, op_id(m * n))
}

///|
/// T5-typed-2(2) 對稱自然性：(g⊗f)∘τ_{a,c} = τ_{b,d}∘(f⊗g)
/// （f : a→b、g : c→d）。
pub fn swap_natural_residual(f : TypedOp, g : TypedOp) -> Double {
  let lhs = op_compose(op_tensor(g, f), op_swap(f.inn, g.inn))
  let rhs = op_compose(op_swap(f.out, g.out), op_tensor(f, g))
  op_max_diff(lhs, rhs)
}

///|
/// T5-typed-2(3) 單位律：id∘f = f = f∘id。
pub fn unital_residual(f : TypedOp) -> Double {
  let l = op_max_diff(op_compose(op_id(f.out), f), f)
  let r = op_max_diff(op_compose(f, op_id(f.inn)), f)
  if l > r {
    l
  } else {
    r
  }
}
