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
  // 緊密 rank 打包邊緣：μ_AB（遮罩 {0,1}：rank = a + 2b）、μ_BC（{1,2}：rank = b + 2c）
  let mu_ab = @markov.Kernel(rows=1, cols=4, fn(_, _) { 0.25 })
  let mu_bc = @markov.Kernel(rows=1, cols=4, fn(_, _) { 0.25 })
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

///|
/// 回歸：交集 ≥ 2 點時，舊版把多個點加總成同一行，得 H⁰ = 5/5/9、H¹ = 1/2/5。
test "T4-cech-1/2 交集含多點的覆蓋" {
  for
    c in [
      ([0b0111, 0b1110], 4),
      ([0b111, 0b111], 3),
      ([0b01111, 0b11110, 0b11011], 5),
    ] {
    let (cover, n) = c
    assert_eq(@sheaf.cech_h0_dim(cover, n), n)
    assert_eq(@sheaf.cech_h1_dim(cover, n), 0)
  }
}

///|
test "δ¹ ∘ δ⁰ = 0" {
  let cover = [0b01111, 0b11110, 0b11011]
  let (r0, c0, d0) = @sheaf.cech_delta0(cover, 5)
  let (r1, c1, d1) = @sheaf.cech_delta1(cover, 5)
  assert_eq((r0, c0, r1, c1), (9, 12, 2, 9))
  for i in 0..<r1 {
    for j in 0..<c0 {
      let mut s = 0.0
      for t in 0..<c1 {
        s += d1[i * c1 + t] * d0[t * c0 + j]
      }
      assert_true(s.abs() < 1.0e-12)
    }
  }
}
