// 切叢與廣義座標流、動力系統雙範疇

// —— 流與切叢 ——

///|
fn rot() -> Array[Double] {
  // 旋轉生成元 [[0,−1],[1,0]]
  [0.0, -1.0, 1.0, 0.0]
}

///|
test "T5-flow-1 流半群 φ_s∘φ_t = φ_{s+t}" {
  close5(@ops.flow_semigroup_residual(rot(), 2, 0.3, 0.5), 0.0, 1.0e-9)
  close5(
    @ops.flow_semigroup_residual([0.2, 0.1, 0.0, -0.4], 2, 0.4, 0.6),
    0.0,
    1.0e-9,
  )
}

///|
test "T5-flow-2 切映射函子性 J(g∘f) = J(g)·J(f)" {
  let l = [1.0, 2.0, 0.0, -1.0]
  close5(@ops.tangent_functorial_residual(l, [0.7, -0.3]), 0.0, 1.0e-12)
  close5(
    @ops.tangent_functorial_residual([0.5, 1.0, 1.0, 0.5], [-1.2, 2.1]),
    0.0,
    1.0e-12,
  )
}

///|
test "T5-flow-2 切 lift：(q,v) ↦ (f(q), J·v)" {
  let l = [1.0, 2.0, 0.0, -1.0]
  let lifted = @ops.tangent_lift(l, @ops.linear_jacobi(l), [1.0, 1.0], [
    0.0, 1.0,
  ])
  // f(q) = (1+2, 0−1) = (3, −1)；J·v = (2, −1)
  close5(lifted[0], 3.0, 1.0e-12)
  close5(lifted[1], -1.0, 1.0e-12)
  close5(lifted[2], 2.0, 1.0e-12)
  close5(lifted[3], -1.0, 1.0e-12)
}

// —— 動力系統雙範疇 ——

///|
fn jordan_a() -> Array[Double] {
  [1.0, 1.0, 0.0, 1.0]
}

///|
fn s_comm() -> Array[Double] {
  // 與 Jordan 塊交換：[[a,b],[0,a]]
  [2.0, 1.0, 0.0, 2.0]
}

///|
fn t_comm() -> Array[Double] {
  [3.0, 1.0, 0.0, 3.0]
}

///|
test "T5-dyncat-1 2-胞垂直複合封閉 + 單位" {
  close5(
    @ops.intertwiner_vertical_residual(
      s_comm(),
      t_comm(),
      jordan_a(),
      jordan_a(),
      jordan_a(),
      2,
    ),
    0.0,
    1.0e-12,
  )
  close5(@ops.intertwiner_identity_residual(jordan_a(), 2), 0.0, 1.0e-12)
}

///|
test "T5-dyncat-2 水平封閉（張量）+ 交換律" {
  let a2 = [1.0, 0.0, 0.0, 2.0]
  let t2 = [3.0, 0.0, 0.0, 5.0] // 與對角交換（自身為對角）
  close5(
    @ops.intertwiner_horizontal_residual(
      s_comm(),
      t2,
      jordan_a(),
      jordan_a(),
      a2,
      a2,
      2,
      2,
    ),
    0.0,
    1.0e-12,
  )
  close5(
    @ops.interchange_law_residual(s_comm(), t_comm(), t2, t2, 2, 2),
    0.0,
    1.0e-12,
  )
}

///|
test "T5-flow-1 回歸：大範數 Mt 之矩陣指數（縮放平方）" {
  // 純量：exp(−30)，冪級數直接累加會災難性相消
  let e = @ops.expm([-30.0], 1, 1.0)
  assert_true(((e[0] - @math.exp(-30.0)) / @math.exp(-30.0)).abs() < 1.0e-9)
  // 馬爾可夫生成元：exp(Q·t) 之列和恆 1、趨穩態 (1/2, 1/2)
  let g = @ops.expm([-12.0, 12.0, 12.0, -12.0], 2, 1.0)
  close5(g[0], 0.5 + 0.5 * @math.exp(-24.0), 1.0e-9)
  close5(g[1], 0.5 - 0.5 * @math.exp(-24.0), 1.0e-9)
  // 大角度旋轉：exp(θJ) = [[cos θ, −sin θ], [sin θ, cos θ]]
  let r = @ops.expm(rot(), 2, 40.0)
  close5(r[0], @math.cos(40.0), 1.0e-9)
  close5(r[1], -@math.sin(40.0), 1.0e-9)
  close5(r[2], @math.sin(40.0), 1.0e-9)
}
