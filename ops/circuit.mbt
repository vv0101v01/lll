///|
/// ---------------- 範疇5：線路圖操作元 ----------------
/// 線路圖 = 串聯（鏈）與並聯（層 = 張量積）之組合；語意函式：
///   chain：依次複合；layer：層內張量、層間複合。
/// 圖重寫：
///   (1) 串聯融合 chain(A⧺B) = chain(A)∘chain(B)（語意不變）；
///   (2) 恆等線插入不改變語意。
/// 定理：
///   T5-circuit-1 融合重寫不變語意（殘差 0）。
///   T5-circuit-2 恆等線插入語意不變（殘差 0）。

///|
/// 鏈語意：依次複合（要求相鄰型別相接）；空鏈 = 單位（需基維度）。
pub fn chain_semantics(base : Int32, ops : Array[TypedOp]) -> TypedOp {
  let mut acc = op_id(base)
  for op in ops {
    acc = op_compose(op, acc)
  }
  acc
}

///|
/// 層語意：每層為並聯（張量），層間串聯。
pub fn layer_semantics(base : Int32, layers : Array[Array[TypedOp]]) -> TypedOp {
  let mut acc = op_id(base)
  for layer in layers {
    let mut par = op_id(1)
    for op in layer {
      par = op_tensor(par, op)
    }
    acc = op_compose(par, acc)
  }
  acc
}

///|
/// T5-circuit-1 融合重寫：chain(A⧺B) 與 compose(chain A, chain B)。
fn composed(ops : Array[TypedOp]) -> TypedOp {
  if ops.length() == 0 {
    return op_id(1)
  }
  let mut acc = ops[0]
  for i in 1..<ops.length() {
    acc = op_compose(ops[i], acc)
  }
  acc
}

///|
fn fuse_compose(a : Array[TypedOp], b : Array[TypedOp]) -> TypedOp {
  if a.length() == 0 {
    return composed(b)
  }
  if b.length() == 0 {
    return composed(a)
  }
  let head = Array::make(0, op_id(1))
  for i in 0..<(a.length() - 1) {
    head.push(a[i])
  }
  // 邊界融合：把 a 末元與 b 首元壓成單一算子
  head.push(op_compose(b[0], a[a.length() - 1]))
  for i in 1..<b.length() {
    head.push(b[i])
  }
  composed(head)
}

///|
pub fn fuse_rewrite_residual(a : Array[TypedOp], b : Array[TypedOp]) -> Double {
  if a.length() == 0 || b.length() == 0 {
    return 1.0e300
  }
  let both = Array::make(0, op_id(1))
  for op in a {
    both.push(op)
  }
  for op in b {
    both.push(op)
  }
  // 串接鏈 ≅ 先後複合（結合律）；融合前後語意相同
  let lhs = composed(both)
  let rhs = op_compose(composed(b), composed(a))
  let fused = fuse_compose(a, b)
  let d1 = op_max_diff(lhs, rhs)
  let d2 = op_max_diff(fused, lhs)
  if d1 > d2 {
    d1
  } else {
    d2
  }
}

///|
/// T5-circuit-2 恆等線插入：在位置 p（0..len）插入 id 不改語意。
pub fn id_wire_residual(ops : Array[TypedOp], p : Int32) -> Double {
  if ops.length() == 0 || p < 0 || p > ops.length() {
    return 1.0e300
  }
  let base = ops[0].inn
  let wire = if p == 0 {
    ops[0].inn
  } else if p == ops.length() {
    ops[ops.length() - 1].out
  } else {
    ops[p].inn
  }
  let withid = Array::make(0, op_id(1))
  let mut i = 0
  while i < ops.length() {
    if i == p {
      withid.push(op_id(wire))
    }
    withid.push(ops[i])
    i = i + 1
  }
  if p == ops.length() {
    withid.push(op_id(wire))
  }
  op_max_diff(chain_semantics(base, withid), chain_semantics(base, ops))
}
