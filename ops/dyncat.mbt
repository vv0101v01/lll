///|
/// ---------------- 範疇5：動力系統雙範疇 ----------------
/// 雙範疇 Stril：
///   物件 = 維度；水平 1-胞 = 線性系統（矩陣 A : n→n，語意為時間-1 映射）；
///   垂直 1-胞 = 座標變換（可逆 S）；
///   2-胞 α : A ⇒ B（以 S 表示）＝ 交換方陣 S·A = B·S（纏繞/共軛）。
/// 複合：垂直 = 矩陣乘；水平（張量）= Kronecker；
/// 2-胞垂直複合封閉、水平複合封閉；交換律（interchange）：
///   (S₂S₁)⊗(T₂T₁) = (S₂⊗T₂)(S₁⊗T₁)。
/// 定理：
///   T5-dyncat-1 2-胞垂直複合封閉 + 單位 2-胞（id_A）。
///   T5-dyncat-2 交換律（kron 乘法性，殘差 0）+ 水平封閉。

///|
/// 判定：S 為 A ⇒ B 之 2-胞（S·A = B·S）。
pub fn is_intertwiner(
  s : Array[Double],
  a : Array[Double],
  b : Array[Double],
  n : Int32,
) -> Bool {
  let sa = mat_mul_flat(s, n, n, a, n, n)
  let bs = mat_mul_flat(b, n, n, s, n, n)
  for i in 0..<(n * n) {
    if !((sa[i] - bs[i]).abs() <= 1.0e-9) {
      return false
    }
  }
  true
}

///|
/// T5-dyncat-1(1) 垂直複合封閉：S : A⇒B、T : B⇒C ⟹ TS : A⇒C。
pub fn intertwiner_vertical_residual(
  s : Array[Double],
  t : Array[Double],
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
  n : Int32,
) -> Double {
  if !is_intertwiner(s, a, b, n) || !is_intertwiner(t, b, c, n) {
    return 1.0e300
  }
  let ts = mat_mul_flat(t, n, n, s, n, n)
  if is_intertwiner(ts, a, c, n) {
    0.0
  } else {
    1.0
  }
}

///|
/// T5-dyncat-1(2) 單位 2-胞：id 對任意 A 是 id_A : A ⇒ A。
pub fn intertwiner_identity_residual(a : Array[Double], n : Int32) -> Double {
  let id = Array::makei(n * n, fn(u) { if u / n == u % n { 1.0 } else { 0.0 } })
  if is_intertwiner(id, a, a, n) {
    0.0
  } else {
    1.0
  }
}

///|
/// T5-dyncat-2(1) 水平（張量）封閉：S : A₁⇒B₁、T : A₂⇒B₂
/// ⟹ S⊗T : A₁⊗A₂ ⇒ B₁⊗B₂。
pub fn intertwiner_horizontal_residual(
  s : Array[Double],
  t : Array[Double],
  a1 : Array[Double],
  b1 : Array[Double],
  a2 : Array[Double],
  b2 : Array[Double],
  n1 : Int32,
  n2 : Int32,
) -> Double {
  if !is_intertwiner(s, a1, b1, n1) || !is_intertwiner(t, a2, b2, n2) {
    return 1.0e300
  }
  let st = @markov.contiguous_buf(
    op_tensor(mk_op(n1, n1, s), mk_op(n2, n2, t)).m,
  )
  let a12 = @markov.contiguous_buf(
    op_tensor(mk_op(n1, n1, a1), mk_op(n2, n2, a2)).m,
  )
  let b12 = @markov.contiguous_buf(
    op_tensor(mk_op(n1, n1, b1), mk_op(n2, n2, b2)).m,
  )
  let n = n1 * n2
  if is_intertwiner(st, a12, b12, n) {
    0.0
  } else {
    1.0
  }
}

///|
/// T5-dyncat-2(2) 交換律：(S₂⊗T₂)·(S₁⊗T₁) = (S₂S₁)⊗(T₂T₁)。
pub fn interchange_law_residual(
  s1 : Array[Double],
  s2 : Array[Double],
  t1 : Array[Double],
  t2 : Array[Double],
  n1 : Int32,
  n2 : Int32,
) -> Double {
  let left = op_tensor(mk_op(n1, n1, s2), mk_op(n2, n2, t2))
  let right = op_tensor(mk_op(n1, n1, s1), mk_op(n2, n2, t1))
  let lhs = @markov.contiguous_buf(op_compose(left, right).m)
  let s2s1 = mat_mul_flat(s2, n1, n1, s1, n1, n1)
  let t2t1 = mat_mul_flat(t2, n2, n2, t1, n2, n2)
  let rhs = @markov.contiguous_buf(
    op_tensor(mk_op(n1, n1, s2s1), mk_op(n2, n2, t2t1)).m,
  )
  let mut mx = 0.0
  for i in 0..<lhs.length() {
    let d = (lhs[i] - rhs[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}
