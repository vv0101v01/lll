// 切赫上同調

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
