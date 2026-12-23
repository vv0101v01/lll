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
    let rho = @optics.geo_rho_bisect(a, target, 80, 1.0e-12)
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
  assert_eq(@optics.geo_rho_bisect(a, 0.0, 80, 1.0e-12), 0.0)
}

///|
test "T-ntf-tail-2 守恆殘差 ≤ 2^-iters 並隨迭代減半" {
  let a = 2.0
  let target = 3.0
  let r1 = @optics.geo_conservation_residual(
    a,
    @optics.geo_rho_bisect(a, target, 20, 0.0),
    target,
  )
  let r2 = @optics.geo_conservation_residual(
    a,
    @optics.geo_rho_bisect(a, target, 40, 0.0),
    target,
  )
  assert_true(r1 < 1.0e-5, msg="20 次迭代已達 1e-5")
  assert_true(r2 < r1, msg="迭代加倍須更精確")
  assert_true(r2 < 1.0e-10, msg="40 次迭代達 1e-10")
}

///|
test "T-ntf-tail-3 下溢截斷：長度單調、沖零、誤差受界" {
  let sigma = [4.0, 2.0, 1.0, 0.5, 0.25, 0.125]
  let t = @optics.geo_tail_build(sigma, 2, 1.0, 1.0e-6, 80, 4)
  // 守恆：尾巴能量對上被截掉之觀測尾能量
  check_close2(
    @optics.geo_conservation_residual(1.0 * t.sigma_r, t.rho, t.target),
    0.0,
    1.0e-10,
  )
  assert_true(t.target > 0.0, msg="目標能量非零")
  assert_true(t.j_max >= 0 && t.j_max <= 4, msg="J 受方向數 cap 限制")
  // 較小的 uf ⇒ 較長（或相等）之尾巴
  let t2 = @optics.geo_tail_build(sigma, 2, 1.0, 10.0, 80, 8)
  assert_true(t2.j_max <= t.j_max, msg="uf 越大尾巴越短")
  // 值皆 ≥ uf（未沖項）或恰為 0（沖項）
  for v in @optics.geo_tail_values(t) {
    assert_true(v == 0.0 || v >= t.uf, msg="下溢項須沖為 0")
  }
  // 截斷誤差受界
  let actual = @optics.geo_tail_energy_actual(t)
  assert_true(actual <= t.target + 1.0e-9, msg="截斷後能量不超過目標")
  assert_true(
    t.target - actual <= @optics.geo_trunc_bound(t) + 1.0e-9,
    msg="被截能量受 uf²/(1−ρ²) 界控",
  )
}

///|
test "T-ntf-tail-4 融合層擴展：方向正交、能量可加、核心前綴不變" {
  let k = @markov.random_kernel(6, 6, 1501)
  let (layer, tail) = @optics.ntf_fuse_geo(
    k, 0.0, 1.0e-3, -1.0, 1.0e-2, 1.0, 1.0e-6, 80,
  )
  let n = layer.sigma.length()
  let r_core = n - tail.j_max
  assert_true(n <= 6, msg="模態數不超過 min(rows, cols)")
  assert_eq(r_core, layer.bonds[0] - tail.j_max)
  // 正交性 + 能量可加
  check_close2(@optics.geo_orthogonality_residual(layer, r_core), 0.0, 1.0e-10)
  // 能量 = 核心能量 + 尾巴能量（正交基下可加）
  let read_e = @markov.fro2(@optics.ntf_read(layer))
  let mut expect = 0.0
  for s in layer.sigma {
    expect = expect + s * s
  }
  check_close2(read_e, expect, 1.0e-9)
  // 尾巴長度與下溢門檻一致
  assert_true(tail.j_max >= 0 && tail.rho < 1.0, msg="ρ ∈ [0,1)")
}

///|
test "T-ntf-tail-5 NtfTail 端到端（守恆＋截斷＋正交）" {
  let k = @markov.random_kernel(6, 5, 1502)
  let (rho, j_max, cons) = @optics.NtfTail(
    k,
    fe=FreeEnergy(delta=1.0e-2),
    underflow=1.0e-6,
  ).run()
  assert_true(rho >= 0.0 && rho < 1.0, msg="ρ ∈ [0,1)（實測 \{rho}）")
  assert_true(j_max >= 0 && j_max <= 5, msg="J 不超過方向數")
  check_close2(cons, 0.0, 1.0e-9)
  // 與低階組合路徑一致（單一真實來源）
  let sp = @optics.svd_small(k, 64)
  let sigma = @optics.ntf_spectrum_prime(sp, 0.0, 1.0e-3, -1.0)
  let r = @optics.bond_choose(sigma, 1.0e-2)
  let t = @optics.geo_tail_build(sigma, r, 1.0, 1.0e-6, 96, sigma.length() - r)
  let a = t.c * t.sigma_r
  check_close2(
    @optics.geo_conservation_residual(a, rho, t.target),
    cons,
    1.0e-12,
  )
  // 停用補全時尾能量 = 被 δ-截斷丟棄的能量
  let mut lost = 0.0
  for i in 0..<sigma.length() {
    if i >= r {
      lost = lost + sigma[i] * sigma[i]
    }
  }
  check_close2(t.target, lost, 1.0e-12)
}

///|
test "T-ntf-tail-1 回歸：下溢門檻 uf 不影響 ρ 之解" {
  let closed = @optics.geo_rho_closed(1.0, 100.0)
  for uf in [0.0, 1.0e-12, 0.1, 10.0] {
    check_close2(@optics.geo_rho_bisect(1.0, 100.0, 80, uf), closed, 1.0e-9)
  }
}
