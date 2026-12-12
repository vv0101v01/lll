// 切赫上同調與沃羅比約夫

///|
test "T4-cech-1 dim H⁰ = |X|（單點覆蓋與成對覆蓋）" {
  // 單點覆蓋 {0},{1},{2}
  let cov1 = [0b001, 0b010, 0b100]
  assert_true(@sheaf.cech_cover_ok(cov1, 3), msg="覆蓋")
  close4(@sheaf.cech_h0_dim(cov1, 3).to_double(), 3.0, 1.0e-12)
  // 成對覆蓋 {01},{12},{02}
  let cov2 = [0b011, 0b110, 0b101]
  assert_true(@sheaf.cech_cover_ok(cov2, 3), msg="覆蓋 2")
  close4(@sheaf.cech_h0_dim(cov2, 3).to_double(), 3.0, 1.0e-12)
}

///|
test "T4-cech-2 好覆蓋 H¹ = 0" {
  let cov1 = [0b001, 0b010, 0b100]
  close4(@sheaf.cech_h1_dim(cov1, 3).to_double(), 0.0, 1.0e-12)
  let cov2 = [0b011, 0b110, 0b101]
  close4(@sheaf.cech_h1_dim(cov2, 3).to_double(), 0.0, 1.0e-12)
}

///|
test "T4-vorobev-1a 連結樹情境：邊緣沿樹黏合且復原" {
  // 樹：AB—BC（兩語境，交 B）
  let contexts = [0b011, 0b110]
  assert_true(@sheaf.has_join_tree(contexts), msg="樹")
  // 相容邊緣：μ_AB、μ_BC（B 邊緣一致）
  let mu_ab = @markov.mk_kernel(1, 4, fn(_, col) {
    if (col | 0b011) == 0b011 {
      0.25
    } else {
      0.0
    }
  })
  // B 邊緣 uniform：μ_BC ∝ B marginal × conditional——直接取乘積形式使 B 一致
  // μ_AB 之 B 邊緣：Σ_A = 0.5/0.5；μ_BC 取 B×C 獨立（B uniform）
  let mu_bc = @markov.mk_kernel(1, 8, fn(_, col) {
    if (col | 0b110) == 0b110 {
      let b = (col >> 1) & 1
      let c = (col >> 2) & 1
      (if b == 0 { 0.5 } else { 0.5 }) * (if c == 0 { 0.5 } else { 0.5 })
    } else {
      0.0
    }
  })
  let margs = [mu_ab, mu_bc]
  let masks = [0b011, 0b110]
  let order = [0, 1]
  let joint = @sheaf.glue_along_tree(margs, masks, order)
  assert_true(
    @sheaf.marginals_restored(joint, margs, masks),
    msg="邊緣復原",
  )
}

///|
test "T4-vorobev-1b 三角環（非連結樹）：語境性證書" {
  let (jt, cert) = @sheaf.triangle_contextuality()
  assert_true(!jt, msg="無連結樹")
  assert_true(cert, msg="不相容證書 = true（無聯合）")
}
