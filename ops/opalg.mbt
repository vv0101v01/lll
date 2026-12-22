///|
/// ---------------- 範疇5：操作元代數 ----------------
/// 由操作元生成之代數結構：
///   (1) 馬可夫算子（列隨機矩陣）在複合下封閉 —— 隨機矩陣半群；
///   (2) 伴隨（轉置）為反同態：(f∘g)* = g*∘f*、(f⊗g)* = f*⊗g*、(f*)* = f。
/// 定理：
///   T5-opalg-1 馬可夫算子複合封閉（行和 −1 殘差 0、非負）。
///   T5-opalg-2 伴隨反同態 + 張量相容 + 對合（殘差 0）。

///|
/// 判定：列隨機（每行之元素和 = 1、元素 ≥ 0；行 = 定義域狀態）。
pub fn is_markov_op(f : TypedOp) -> Bool {
  if f.inn != f.out {
    return false
  }
  for i in 0..<f.out {
    let mut s = 0.0
    for j in 0..<f.inn {
      let v = op_at(f, i, j)
      if !(v >= -1.0e-12) {
        return false
      }
      s = s + v
    }
    if !((s - 1.0).abs() <= 1.0e-9) {
      return false
    }
  }
  true
}

///|
/// 馬可夫算子生成器（列隨機，由非負權重正規化）。
/// 負值、NaN、或列和非正／非有限即中止（否則產生非馬可夫算子）。
pub fn markov_op(weights : Array[Double], n : Int32) -> TypedOp {
  if weights.length() != n * n {
    abort("markov_op: shape mismatch")
  }
  let m = Array::make(n * n, 0.0)
  for i in 0..<n {
    let mut s = 0.0
    for j in 0..<n {
      let w = weights[i * n + j]
      if !(w >= 0.0) {
        abort("markov_op: weights must be non-negative")
      }
      s = s + w
    }
    if !(s > 0.0) || s.is_inf() {
      abort("markov_op: each row needs a positive finite weight sum")
    }
    for j in 0..<n {
      m[i * n + j] = weights[i * n + j] / s
    }
  }
  mk_op(n, n, m)
}

///|
/// 伴隨（轉置）：f* : B → A。
pub fn op_adjoint(f : TypedOp) -> TypedOp {
  mk_op(
    f.out,
    f.inn,
    Array::makei(f.inn * f.out, fn(t) {
      let i = t / f.out
      let j = t % f.out
      op_at(f, j, i)
    }),
  )
}

///|
/// T5-opalg-1 複合封閉：鏈式複合馬可夫算子後仍列隨機。
/// 回傳 max|行和 − 1| 與負值違例（0 = 封閉）。
pub fn markov_closure_residual(ops : Array[TypedOp]) -> Double {
  let mut acc : TypedOp? = None
  for op in ops {
    if !is_markov_op(op) {
      return 1.0e300
    }
    acc = match acc {
      None => Some(op)
      Some(prev) => Some(op_compose(op, prev))
    }
  }
  let p = match acc {
    None => return 1.0e300
    Some(q) => q
  }
  let mut mx = 0.0
  for i in 0..<p.out {
    let mut s = 0.0
    for j in 0..<p.inn {
      let v = op_at(p, i, j)
      if v < 0.0 && -v > mx {
        mx = -v
      }
      s = s + v
    }
    let d = (s - 1.0).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T5-opalg-2(1) 伴隨反同態：(f∘g)* = g*∘f*。
pub fn adjoint_compose_residual(f : TypedOp, g : TypedOp) -> Double {
  let lhs = op_adjoint(op_compose(f, g))
  let rhs = op_compose(op_adjoint(g), op_adjoint(f))
  op_max_diff(lhs, rhs)
}

///|
/// T5-opalg-2(2) 張量相容：(f⊗g)* = f*⊗g*。
pub fn adjoint_tensor_residual(f : TypedOp, g : TypedOp) -> Double {
  op_max_diff(
    op_adjoint(op_tensor(f, g)),
    op_tensor(op_adjoint(f), op_adjoint(g)),
  )
}

///|
/// T5-opalg-2(3) 對合：(f*)* = f。
pub fn adjoint_involution_residual(f : TypedOp) -> Double {
  op_max_diff(op_adjoint(op_adjoint(f)), f)
}

///|
/// 秩一馬可夫投影 P（均勻分佈投影）：P² = P（冪等）。
pub fn markov_projector_idempotent_residual(n : Int32) -> Double {
  let w = Array::make(n * n, 1.0)
  let p = markov_op(w, n)
  op_max_diff(op_compose(p, p), p)
}
