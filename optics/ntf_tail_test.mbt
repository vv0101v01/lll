// 幾何尾巴 · ρ 二分法守恆 · 下溢截斷（T-ntf-tail-1..4）

///|
test "T-ntf-tail-1 存在唯一：E(ρ) 嚴格遞增、二分收斂、閉式證書一致" {
  let a = 1.5
  // 嚴格遞增（抽樣單調）
  let mut prev = -1.0
  for k in 0..<20 {
    let rho = 0.05 * (k + 1).to_double()
    let e = @optics.geo_energy(a, rho)
    assert_true(e > prev, msg="E(ρ) 須嚴格遞增")
    prev = e
  }
  // E(0) = 0
  check_close2(@optics.geo_energy(a, 0.0), 0.0, 1.0e-15)
  // 二分 vs 閉式（根系證書）
  for target in [0.01, 0.5, 2.0, 25.0] {
    let rho = @optics.geo_rho_bisect(a, target, 80)
    let closed = @optics.geo_rho_closed(a, target)
    check_close2(rho, closed, 1.0e-12)
    check_close2(
      @optics.geo_conservation_residual(a, rho, target),
      0.0,
      1.0e-12,
    )
    assert_true(rho > 0.0 && rho < 1.0, msg="ρ ∈ (0,1)")
  }
  // 邊界：target = 0 ⇒ ρ = 0
  assert_eq(@optics.geo_rho_bisect(a, 0.0, 80), 0.0)
}

///|
test "T-ntf-tail-2 守恆殘差 ≤ 2^-iters 並隨迭代減半" {
  let a = 2.0
  let target = 3.0
  let r1 = @optics.geo_conservation_residual(
    a,
    @optics.geo_rho_bisect(a, target, 20),
    target,
  )
  let r2 = @optics.geo_conservation_residual(
    a,
    @optics.geo_rho_bisect(a, target, 40),
    target,
  )
  assert_true(r1 < 1.0e-5, msg="20 次迭代已達 1e-5")
  assert_true(r2 < r1, msg="迭代加倍須更精確")
  assert_true(r2 < 1.0e-10, msg="40 次迭代達 1e-10")
}

///|
fn tail(target : Double, uf : Double) -> @optics.GeoTail {
  GeoTail(target, anchor=2.0, scale=1.0, uf~, iters=96)
}

///|
test "T-ntf-tail-3 下溢截斷：餘項恆受 uf²/(1−ρ²) 界控，尾長不受方向數限制" {
  for target in [1.0e-6, 0.3, 1.3125, 40.0, 1.0e4] {
    let mut last = 9223372036854775807L
    for uf in [1.0e-12, 1.0e-6, 1.0e-2, 1.0] {
      let t = tail(target, uf)
      assert_true(t.terms <= last, msg="uf 越大尾巴越短")
      last = t.terms
      let bound = uf * uf / (1.0 - t.rho * t.rho)
      assert_true(
        t.dropped() <= bound * (1.0 + 1.0e-9),
        msg="E=\{target} uf=\{uf}",
      )
      assert_true(t.terms == 0L || t.at(t.terms) >= uf * (1.0 - 1.0e-9))
    }
  }
  // 逐項加總 + 餘項 = 目標能量
  let t = tail(1.3125, 1.0e-3)
  let mut sum = t.dropped()
  for j in 1L..<=t.terms {
    sum = sum + t.at(j) * t.at(j)
  }
  check_close2(sum, 1.3125, 1.0e-10)
  // 能量大到需要 4 項以上：舊實作以方向數封頂，界在此失效
  assert_true(tail(40.0, 1.0e-6).terms > 100L)
}

///|
test "T-ntf-tail-4 能量守恆：核心 + 預算 = 原張量，任意形狀與截斷" {
  for shape in [(6, 6), (6, 3), (3, 6), (1, 5)] {
    let k = @markov.random_kernel(shape.0, shape.1, 1701)
    for delta in [0.0, 1.0e-2, 0.3, 0.9] {
      let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, delta)
      check_close2(layer.energy(), @markov.fro2(k), 1.0e-10)
      check_close2(
        @markov.fro2(@optics.ntf_read(layer)) + layer.slack,
        @markov.fro2(k),
        1.0e-10,
      )
    }
  }
}

///|
test "T-ntf-tail-5 NtfTail 端到端：公比、模態數與守恆殘差" {
  let k = @markov.random_kernel(6, 5, 1702)
  let fe = @optics.FreeEnergy(delta=1.0e-2)
  let (rho, terms, gap) = @optics.NtfTail(k, fe~, underflow=1.0e-6).run()
  let layer = @optics.NtfFill(k, fe~).run()
  let anchor = layer.sigma[layer.sigma.length() - 1]
  check_close2(rho, @optics.geo_rho_closed(anchor, layer.slack), 1.0e-9)
  check_close2(gap, 0.0, 1.0e-9)
  assert_true(rho > 0.0 && terms > 0L)
}
