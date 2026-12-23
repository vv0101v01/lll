// 快學慢存（T-ntf-2ts-1..5）

///|
/// 確定性偽隨機參數掃描：(α_f, α_s, γ, h)，跨多個數量級，含 γ = 0 與 α_f = α_s。
fn slave_sweep() -> Array[(Double, Double, Double, Double)] {
  let out = []
  for i, af in [0.3, 1.0, 7.0, 50.0] {
    for j, ratio in [1.0, 0.5, 1.0e-2] {
      for gamma in [0.0, 0.2, 3.0, 200.0] {
        out.push((af, af * ratio, gamma, [0.01, 0.4, 5.0][(i + j) % 3]))
      }
    }
  }
  out
}

///|
fn slave_of(p : (Double, Double, Double, Double)) -> @optics.SlaveSys {
  let (fast, slow, prior, dt) = p
  @optics.SlaveSys([3.0, -1.5, 0.75, 0.25], rank=3, fast~, slow~, prior~, dt~).renew(fast=[
      1.0, -2.0, 5.0, -1.0,
    ],
  )
}

///|
test "T-ntf-2ts-1 精確流：半步兩次 = 一步；凍結儲存時為純指數" {
  for p in slave_sweep() {
    let (_, _, _, dt) = p
    let st = slave_of(p)
    let whole = @optics.slave_step(st)
    let halves = @optics.slave_run(st.renew(dt=0.5 * dt), 2)
    for i in 0..<4 {
      check_close2(whole.fast[i], halves.fast[i], 1.0e-12)
      check_close2(whole.slow[i], halves.slow[i], 1.0e-12)
    }
    assert_eq(whole.slow[3], 0.0)
  }
  // α_s = 0、γ = 0：f − a = e₀·e^{−α_f t}，s 不動
  let st = @optics.SlaveSys([2.0, 1.0], rank=1, fast=5.0, slow=0.0, dt=0.7)
  let out = @optics.slave_step(st)
  check_close2(out.fast[0], 2.0 * (1.0 - @math.exp(-3.5)), 1.0e-14)
  check_close2(out.slow[0], 0.0, 1.0e-15)
}

///|
test "T-ntf-2ts-1 小步長極限與向量場一致（獨立於閉式的核對）" {
  let h = 1.0e-6
  let (af, as_, gamma) = (7.0, 0.5, 3.0)
  let st = slave_of((af, as_, gamma, h))
  let out = @optics.slave_step(st)
  for i in 0..<3 {
    let (f, s, a) = (st.fast[i], st.slow[i], st.a[i])
    let df = af * (a - f) - gamma * (f - s)
    let ds = as_ * (f - s)
    check_close2((out.fast[i] - f) / h, df, 1.0e-3)
    check_close2((out.slow[i] - s) / h, ds, 1.0e-3)
  }
}

///|
test "T-ntf-2ts-2 快學慢存：5/α_f 後 f 已學會，s 仍在吸收" {
  let a = [2.0, -1.0, 0.5]
  let st = @optics.slave_run(
    @optics.SlaveSys(a, rank=2, fast=50.0, slow=0.5, dt=1.0e-3),
    100,
  )
  for i in 0..<3 {
    assert_true((st.fast[i] - a[i]).abs() < 0.01 * a[i].abs())
  }
  for i in 0..<2 {
    assert_true((st.slow[i] - a[i]).abs() > 0.9 * a[i].abs())
  }
  // γ = 0 的級聯閉式：s = a·(1 − (α_f e^{−α_s t} − α_s e^{−α_f t})/(α_f − α_s))
  let t = 0.1
  let lag = (50.0 * @math.exp(-0.5 * t) - 0.5 * @math.exp(-50.0 * t)) / 49.5
  check_close2(st.slow[0], 2.0 * (1.0 - lag), 1.0e-12)
}

///|
test "T-ntf-2ts-2 冷啟動：f 恆領先 s，兩者單調逼近且不過衝" {
  for p in slave_sweep() {
    let (fast, slow, prior, dt) = p
    let mut st = @optics.SlaveSys([2.0], rank=1, fast~, slow~, prior~, dt~)
    for _ in 0..<20 {
      let next = @optics.slave_step(st)
      assert_true(next.fast[0] >= st.fast[0] && next.fast[0] <= 2.0 + 1.0e-14)
      assert_true(next.slow[0] >= st.slow[0] && next.slow[0] <= 2.0 + 1.0e-14)
      assert_true(next.fast[0] >= next.slow[0] - 1.0e-14)
      st = next
    }
  }
}

///|
test "T-ntf-2ts-2 儲存只經由 f 得知資料：f 被釘在別處時 s 隨 f 走" {
  let st = @optics.SlaveSys([1.0], rank=1, fast=0.5, slow=0.5, dt=1.0e-3).renew(fast=[
      -5.0,
    ],
  )
  assert_true(@optics.slave_step(st).slow[0] < 0.0)
}

///|
test "T-ntf-2ts-2 瞬時雜訊：儲存的偏移受 α_s·τ·|脈衝| 控制" {
  let calm = @optics.slave_run(
    @optics.SlaveSys([1.0], rank=1, fast=50.0, slow=0.5, dt=0.01),
    4000,
  )
  // 持續 τ = 0.02 的脈衝，之後資料復原
  let spike = @optics.slave_run(calm.renew(a=[11.0]), 2)
  let after = @optics.slave_run(spike.renew(a=[1.0]), 8)
  assert_true((spike.fast[0] - 1.0).abs() > 5.0, msg="f 看得見脈衝")
  assert_true((after.fast[0] - 1.0).abs() < 0.2, msg="f 很快忘掉脈衝")
  assert_true(
    (after.slow[0] - 1.0).abs() < 0.5 * 0.1 * 10.0,
    msg="s 幾乎不動",
  )
}

///|
test "T-ntf-2ts-3 Lyapunov：任意步長下 V(t+h) ≤ e^{−ch}V(t)，且收斂到 (a, Πa)" {
  for p in slave_sweep() {
    let mut st = slave_of(p)
    for _ in 0..<50 {
      check_close2(@optics.slave_lyapunov_violation(st), 0.0, 1.0e-13)
      st = @optics.slave_step(st)
    }
    let far = @optics.slave_step(st.renew(dt=60.0 / @optics.slave_rates(st).0))
    check_close2(@optics.slave_learn_error(far), 0.0, 1.0e-12)
    check_close2(@optics.slave_store_error(far), 0.0, 1.0e-12)
    check_close2(@optics.slave_free_energy(far), 0.0, 1.0e-20)
    assert_eq(far.slow[3], 0.0)
  }
}

///|
test "T-ntf-2ts-3 對照：顯式歐拉在 h > 2/λ₂ 時發散，精確流不會" {
  let st = slave_of((50.0, 0.5, 3.0, 0.1))
  let (_, l2) = @optics.slave_rates(st)
  assert_true(st.dt > 2.0 / l2)
  let mut f = st.fast[0]
  let mut s = st.slow[0]
  for _ in 0..<50 {
    let (df, ds) = (50.0 * (3.0 - f) - 3.0 * (f - s), 0.5 * (f - s))
    f = f + st.dt * df
    s = s + st.dt * ds
  }
  assert_true((f - 3.0).abs() > 1.0e6)
  assert_true(@optics.slave_learn_error(@optics.slave_run(st, 50)) < 0.5)
}

///|
test "T-ntf-2ts-4 序參數歸屬：未進儲存的能量佔比 ≤ δ" {
  let k = @markov.random_kernel(6, 6, 1521)
  let sigma = @optics.svd_small(k, 64).s
  for delta in [1.0e-3, 1.0e-2, 0.1] {
    let r = @optics.bond_choose(sigma, delta)
    assert_true(r >= 1 && r <= 6, msg="序參數個數合法")
    assert_true(@optics.bond_tail_ratio(sigma, r) <= delta + 1.0e-12)
  }
  assert_eq(@optics.bond_tail_ratio([3.0, 0.0, 0.0], 1), 0.0)
  // 由融合層啟動：r = n 時全部進儲存；r < n 時佔比在 (0, 1)
  let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 1.0e-3)
  let n = layer.sigma.length()
  assert_true(n >= 3)
  let (whole, none) = @optics.slave_from_layer(layer, n, 10.0, 0.5, 0.01)
  assert_eq((whole.r, none), (n, 0.0))
  let (part, share) = @optics.slave_from_layer(layer, n - 1, 10.0, 0.5, 0.01)
  assert_eq(part.r, n - 1)
  assert_true(share > 0.0 && share < 1.0)
}

///|
test "T-ntf-2ts-5 慢流形是精確不變集，偏離以 e^{−λ₂h} 衰減" {
  for p in slave_sweep() {
    let st = slave_of(p)
    let (_, l2) = @optics.slave_rates(st)
    let before = @optics.slave_manifold_residual(st)
    let after = @optics.slave_manifold_residual(@optics.slave_step(st))
    check_close2(after, before * @math.exp(-l2 * st.dt), 1.0e-12)
  }
}
