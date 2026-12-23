// 胞腔層與層拉普拉斯

///|
fn mk_compatible() -> @sheaf.CellSheaf {
  // α = β = 1（δ⁰ s(e) = s(u)+s(v)）；相容 γ 由核求解
  let alpha = [1.0, 1.0, 1.0]
  let beta = [1.0, 1.0, 1.0]
  let gamma = @sheaf.compatible_gamma(alpha, beta)
  @sheaf.CellSheaf(alpha~, beta~, gamma~)
}

///|
test "T4-cell-1 相容映射 δ¹δ⁰ = 0；破壞 γ → 見證" {
  let c = mk_compatible()
  close4(@sheaf.coboundary_residual(c), 0.0, 1.0e-9)
  // 破壞：gamma 改為非核向量
  let bad = @sheaf.CellSheaf(alpha=[1.0, 1.0, 1.0], beta=[1.0, 1.0, 1.0], gamma=[
    1.0, 0.0, 0.0,
  ])
  assert_true(@sheaf.coboundary_residual(bad) > 1.0e-6, msg="破壞見證")
}

///|
test "T4-lap-1 正半定恆等 + 調和刻畫" {
  let c = mk_compatible()
  let x = [0.5, -1.0, 2.0]
  close4(@sheaf.lap_psd_residual0(c, x), 0.0, 1.0e-12)
  let t = [1.0, 2.0, -0.5]
  close4(@sheaf.lap_psd_residual1(c, t), 0.0, 1.0e-12)
  close4(@sheaf.harmonic_residual1(c, t), 0.0, 1.0e-12)
  // 零向量：兩側同零（_iff 另一半）
  close4(@sheaf.harmonic_residual1(c, [0.0, 0.0, 0.0]), 0.0, 1.0e-12)
  // L 半正定：⟨x, L⁰x⟩ ≥ 0
  let l = @sheaf.sheaf_lap0(c)
  let lx = [
    l[0] * x[0] + l[1] * x[1] + l[2] * x[2],
    l[3] * x[0] + l[4] * x[1] + l[5] * x[2],
    l[6] * x[0] + l[7] * x[1] + l[8] * x[2],
  ]
  let q = x[0] * lx[0] + x[1] * lx[1] + x[2] * lx[2]
  assert_true(q >= -1.0e-12, msg="⟨x,Lx⟩ ≥ 0")
}

///|
test "T4-cell-1 回歸：核非平凡時 compatible_gamma 回傳非零核向量" {
  let vals = [0.0, 1.0, -1.0, 2.0]
  for code in 0..<4096 {
    let a = [vals[code % 4], vals[code / 4 % 4], vals[code / 16 % 4]]
    let b = [vals[code / 64 % 4], vals[code / 256 % 4], vals[code / 1024 % 4]]
    let g = @sheaf.compatible_gamma(a, b)
    close4(
      @sheaf.coboundary_residual(@sheaf.CellSheaf(alpha=a, beta=b, gamma=g)),
      0.0,
      1.0e-9,
    )
    let m = [a[0], 0.0, -a[2], b[0], a[1], 0.0, 0.0, b[1], -b[2]]
    let det = m[0] * (m[4] * m[8] - m[5] * m[7]) -
      m[1] * (m[3] * m[8] - m[5] * m[6]) +
      m[2] * (m[3] * m[7] - m[4] * m[6])
    if det.abs() < 1.0e-9 {
      assert_true(g.iter().any(fn(x) { x != 0.0 }), msg="code \{code}")
    }
  }
}

///|
test "T4-lap-2/3/4 三空間特化：im⊥ker 與 rank-nullity、三配對恆等、商零集" {
  assert_true(@sheaf.lap_orth_check(), msg="lap_orth 正交")
  assert_true(@sheaf.lap_dual_check(), msg="lap_dual 對偶")
  assert_true(@sheaf.lap_quot_check(), msg="lap_quot 商")
}
