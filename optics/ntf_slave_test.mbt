// 快慢奴役學習（T-ntf-2ts-1..5）

///|
test "T-ntf-2ts-1 指數收斂：快變量以 α_f 收斂（與解析 Euler 核一致）" {
  // 慢變量凍結（α_s = 0）：e(n) = e0·(1 − α_f·dt)^n
  let a = [2.0, 1.0, 0.5, 0.25]
  let dt = 0.1
  let af = 5.0
  let st = @optics.slave_seed(
    @optics.SlaveSys(a, rank=2, fast=af, slow=0.0, dt~),
    [1.0, -1.0, 1.0, 1.0],
  )
  let e0 = @optics.slave_error(st)
  let one = @optics.slave_run(st, 1)
  let e1 = @optics.slave_error(one)
  check_close2(e1, e0 * (1.0 - af * dt).abs(), 1.0e-12)
  // 多步後單調下降且遠小於初始
  let many = @optics.slave_run(st, 20)
  assert_true(@optics.slave_error(many) < e1, msg="誤差須單調下降")
  assert_true(
    @optics.slave_error(many) < 1.0e-3 * e0,
    msg="20 步後收斂至 0.1% 以下",
  )
}

///|
test "T-ntf-2ts-2 絕熱消去：誤差 O(α_s/α_f)，α_f 加倍 ⇒ 誤差減半" {
  let a = [2.0, 1.0, 0.5, 0.25]
  let as_ = 0.5
  // dt 取小使 α_f·dt ≪ 1（離散誤差因子 (1−α_f dt) 對兩者皆 ≈ 1，
  // 方能分離出連續極限之 O(α_s/α_f) 標度）
  let dt = 1.0e-3
  let st50 = @optics.slave_run(
    @optics.SlaveSys(a, rank=2, fast=50.0, slow=as_, dt~),
    3000,
  )
  let st25 = @optics.slave_run(
    @optics.SlaveSys(a, rank=2, fast=25.0, slow=as_, dt~),
    3000,
  )
  let e50 = @optics.slave_error(st50)
  let e25 = @optics.slave_error(st25)
  // 誤差受絕熱界控
  assert_true(
    e50 <= @optics.slave_adiabatic_bound(st50) + 1.0e-12,
    msg="須滿足絕熱界",
  )
  assert_true(
    e25 <= @optics.slave_adiabatic_bound(st25) + 1.0e-12,
    msg="須滿足絕熱界（α_f 較小）",
  )
  // 誤差 ∝ 1/α_f：比值 ≈ 2（離散修正 (1−α_f dt) 使比值略高於 2）
  let ratio = e25 / e50
  assert_true(
    ratio > 1.8 && ratio < 2.2,
    msg="誤差應與 α_f 成反比（實測 \{ratio}）",
  )
  // 收斂性：慢變量確實向資料靠近
  let mut near = true
  for i in 0..<2 {
    if !((st50.slow[i] - a[i]).abs() <= 0.5 * a[i].abs()) {
      near = false
    }
  }
  assert_true(near, msg="慢變量須朝向資料")
}

///|
test "T-ntf-2ts-3 Lyapunov 下降：自由能單調不增（離散亦成立）" {
  let a = [3.0, 1.5, 0.75, 0.25, 0.1]
  let mut st = @optics.slave_seed(
    @optics.SlaveSys(a, rank=3, fast=20.0, slow=0.5, dt=0.02),
    [1.0, -2.0, 0.5, 1.0, -1.0],
  )
  let mut prev = @optics.slave_free_energy(st)
  for _ in 0..<200 {
    assert_true(
      @optics.slave_lyapunov_violation(st) <= 0.0,
      msg="違反量須為 0",
    )
    st = @optics.slave_step(st)
    let cur = @optics.slave_free_energy(st)
    assert_true(cur <= prev + 1.0e-15, msg="F 不得上升")
    prev = cur
  }
  assert_true(prev >= 0.0, msg="F 有下界 0")
}

///|
test "T-ntf-2ts-4 序參數歸屬：被役使模態能量佔比 ≤ δ" {
  let k = @markov.random_kernel(6, 6, 1521)
  for delta in [1.0e-3, 1.0e-2, 0.1] {
    let sp = @optics.svd_small(k, 64)
    let sigma = @optics.ntf_spectrum_prime(sp, 0.0, 1.0e-3, -1.0)
    let r = @optics.bond_choose(sigma, delta)
    let share = @optics.slaved_energy_share(sigma, r)
    assert_true(share <= delta + 1.0e-12, msg="被役使能量佔比須 ≤ δ")
    assert_true(r >= 1 && r <= 6, msg="序參數個數合法")
  }
  // 單模態譜：r = 1 時佔比為 0
  assert_eq(@optics.slaved_energy_share([3.0, 0.0, 0.0], 1), 0.0)
}

///|
test "T-ntf-2ts-5 吸引流形：準穩態偏離 ≤ O(dt)" {
  let a = [2.0, 1.0, 0.5, 0.25]
  let dt = 0.01
  for af in [50.0, 100.0] {
    let st = @optics.slave_run(
      @optics.SlaveSys(a, rank=2, fast=af, slow=0.5, dt~),
      400,
    )
    let res = @optics.slave_manifold_residual(st)
    assert_true(
      res <= 10.0 * dt,
      msg="流形偏離應為步長量級（實測 \{res}）",
    )
  }
  // 由融合層啟動：r = 序參數個數。r = n 為退化情形（無役使，佔比 0）；
  // r < n 時其餘模態被役使，佔比 > 0（T-ntf-2ts-4）
  let k = @markov.random_kernel(4, 4, 1522)
  let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 1.0e-3)
  let n = layer.sigma.length()
  let (sysn, sharen) = @optics.slave_from_layer(layer, n, 10.0, 0.5, 0.01)
  assert_eq(sharen, 0.0)
  assert_eq(sysn.r, n)
  if n >= 3 {
    let (sys, share) = @optics.slave_from_layer(layer, n - 1, 10.0, 0.5, 0.01)
    assert_eq(sys.r, n - 1)
    assert_true(
      share > 0.0 && share < 1.0,
      msg="被役使佔比應在 (0,1)（實測 \{share}）",
    )
  }
}
