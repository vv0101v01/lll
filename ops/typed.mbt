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
  m : @markov.Kernel // out×inn view（可為共享緩衝之零拷貝視圖）
}

///|
pub fn mk_op(inn : Int32, out : Int32, m : Array[Double]) -> TypedOp {
  if inn < 1 || out < 1 || m.length() != out * inn {
    abort("mk_op: shape mismatch")
  }
  TypedOp::{ inn, out, m: @markov.mk_flat(out, inn, m), }
}

///|
/// 由視圖建構操作元（零拷貝）：k 須為 out×inn。
pub fn mk_op_view(inn : Int32, out : Int32, k : @markov.Kernel) -> TypedOp {
  if inn < 1 || out < 1 || k.rows != out || k.cols != inn {
    abort("mk_op_view: shape mismatch")
  }
  TypedOp::{ inn, out, m: k, }
}

///|
/// 操作元元素讀取（矩陣 (i,j) = 輸出 i、輸入 j）。
pub fn op_at(f : TypedOp, i : Int32, j : Int32) -> Double {
  @markov.at(f.m, i, j)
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
        s = s + @markov.at(f.m, i, k) * @markov.at(g.m, k, j)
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
      @markov.at(f.m, i, j) * @markov.at(g.m, r2, c2)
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
  if x.inn != y.inn || x.out != y.out {
    return 1.0e300 // 形狀不同：巨大殘差
  }
  let mut mx = 0.0
  for i in 0..<x.out {
    for j in 0..<x.inn {
      let d = (op_at(x, i, j) - op_at(y, i, j)).abs()
      if d > mx || d.is_nan() {
        mx = d
      }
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
