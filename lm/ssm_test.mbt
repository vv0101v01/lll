// ⑧ 驚奇度門控 SSM × 槽庫 × 殘差堆疊（T-lm-ssm-1..6）

///|
/// 測試動力學：H=4 的雙層/多層 toy（與 state_test 同形）。
fn toy_tt4() -> Array[Double] {
  let h = 4
  let tn = [
    0.5, 0.3, 0.2, 0.0, 0.1, 0.6, 0.3, 0.0, 0.0, 0.2, 0.5, 0.3, 0.2, 0.0, 0.1, 0.7,
  ]
  let tt = Array::make(h * h, 0.0)
  for i in 0..<h {
    for j in 0..<h {
      tt[j * h + i] = tn[i * h + j]
    }
  }
  tt
}

///|
fn toy_tk4() -> @markov.Kernel {
  let h = 4
  let tn = [
    0.5, 0.3, 0.2, 0.0, 0.1, 0.6, 0.3, 0.0, 0.0, 0.2, 0.5, 0.3, 0.2, 0.0, 0.1, 0.7,
  ]
  @markov.Kernel::flat(rows=h, cols=h, tn)
}

///|
test "T-lm-ssm-1 動態 ρ：門控單調（驚奇度升 ⇒ ρ 降）；ρ 落在區間" {
  let gc = @lm.GateCfg()
  let (g0, r0) = @lm.surprise_gate(gc, 1.0)
  let (g1, r1) = @lm.surprise_gate(gc, 3.0)
  let (g2, r2) = @lm.surprise_gate(gc, 6.0)
  assert_true(g0 < g1 && g1 < g2, msg="gate monotone in surprise")
  assert_true(r0 > r1 && r1 > r2, msg="rho decreases as gate opens")
  for r in [r0, r1, r2] {
    assert_true(r >= gc.rho_min - 1.0e-12, msg="rho >= rho_min")
    assert_true(r <= gc.rho_max + 1.0e-12, msg="rho <= rho_max")
  }
  // 低驚奇 ρ→ρ_max、高驚奇 ρ→ρ_min（漸近）
  let (_gl, rl) = @lm.surprise_gate(gc, -50.0)
  let (_gh, rh) = @lm.surprise_gate(gc, 50.0)
  assert_true((rl - gc.rho_max).abs() < 1.0e-9, msg="low surprise → rho_max")
  assert_true((rh - gc.rho_min).abs() < 1.0e-9, msg="high surprise → rho_min")
}

///|
test "T-lm-ssm-2 靜態極限：state_step_rho(ρ) ≡ state_step（< 1e-15）" {
  let tt = toy_tt4()
  let d1 = @lm.state_dyn_new(4, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
  let d2 = @lm.state_dyn_new(4, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
  let inputs = [
    [0.4, 0.3, 0.2, 0.1],
    [0.1, 0.1, 0.4, 0.4],
    [0.7, 0.1, 0.1, 0.1],
    [0.25, 0.25, 0.25, 0.25],
  ]
  for u in inputs {
    let a = @lm.state_step(d1, u)
    let b = @lm.state_step_rho(d2, u, 0.5)
    for h in 0..<4 {
      assert_true((a[h] - b[h]).abs() < 1.0e-15, msg="static limit equivalence")
    }
  }
  // 動態 ρ 真的改變輸出（ρ 小 → 遺忘快 → 與 ρ 大不同）
  let d3 = @lm.state_dyn_new(4, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
  let m0 = @lm.state_step(d3, [1.0, 0.0, 0.0, 0.0])
  let m1 = @lm.state_step_rho(d3, [1.0, 0.0, 0.0, 0.0], 0.05)
  let mut diff = 0.0
  for h in 0..<4 {
    diff = diff + (m1[h] - m0[h]).abs()
  }
  assert_true(diff > 1.0e-6, msg="dynamic rho changes state")
  // 輸出仍為機率分佈
  let mut z = 0.0
  for h in 0..<4 {
    assert_true(m1[h] >= 0.0, msg="mu nonneg")
    z = z + m1[h]
  }
  assert_true((z - 1.0).abs() < 1.0e-12, msg="mu sums to 1")
}

///|
test "T-lm-ssm-3 堆疊退化：L=1、無槽庫時 ssm5_step ≡ v4 單層（ρ 固定 0.5 極限）" {
  let tt = toy_tt4()
  let gc = @lm.GateCfg(rho_min=0.5, rho_max=0.5)
  let s = @lm.ssm5_new(4, 1, gc, 0.1, 0.4, 0.2, 0.3, tt, 2, None)
  // GC 常數 ρ=0.5 ⇒ 每步等於 v4 state_step（含槽無）
  let d = @lm.state_dyn_new(4, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
  let inputs = [
    [0.4, 0.3, 0.2, 0.1],
    [0.1, 0.1, 0.4, 0.4],
    [0.7, 0.1, 0.1, 0.1],
  ]
  for u in inputs {
    let a = @lm.ssm5_step(s, u, 1.0)
    let b = @lm.state_step(d, u)
    for h in 0..<4 {
      assert_true((a[h] - b[h]).abs() < 1.0e-14, msg="L=1 no-bank = v4")
    }
  }
  // L=2 與 L=1 並跑：初始狀態下第一層殘差 h0−u = 0（同形恆等），
  // 第二步起殘差非零 → 多層輸出偏離單層；兩者皆為分佈。
  let s1 = @lm.ssm5_new(4, 1, gc, 0.1, 0.4, 0.2, 0.3, tt, 2, None)
  let s2 = @lm.ssm5_new(4, 2, gc, 0.1, 0.4, 0.2, 0.3, tt, 2, None)
  let u0 = [0.4, 0.3, 0.2, 0.1]
  let u1 = [0.1, 0.1, 0.4, 0.4]
  let _ = @lm.ssm5_step(s1, u0, 1.0)
  let _ = @lm.ssm5_step(s2, u0, 1.0)
  let m1 = @lm.ssm5_step(s1, u1, 1.0)
  let m2 = @lm.ssm5_step(s2, u1, 1.0)
  let mut z = 0.0
  for h in 0..<4 {
    assert_true(m2[h] >= 0.0, msg="mu nonneg")
    z = z + m2[h]
  }
  assert_true((z - 1.0).abs() < 1.0e-12, msg="mu sums to 1")
  let mut diff_l = 0.0
  for h in 0..<4 {
    diff_l = diff_l + (m2[h] - m1[h]).abs()
  }
  assert_true(diff_l > 1.0e-9, msg="multi-layer differs from single-layer")
}

///|
test "T-lm-ssm-4 槽庫：質量守恆、defect 與 @ops.coarsening_residual 一致、快慢路徑等值" {
  let tk = toy_tk4()
  // 2 槽分割：{0,1} / {2,3}
  let sb = @lm.slot_bank_new([0, 0, 1, 1], tk, lam=0.8, w_slot=0.3)
  assert_true(
    (sb.defect - @ops.coarsening_residual(tk, sb.part)).abs() < 1.0e-15,
    msg="defect = coarsening_residual",
  )
  assert_true(sb.defect >= 0.0, msg="defect nonneg")
  // 均勻鏈：壓縮零損失
  let uk = @markov.Kernel::flat(rows=2, cols=2, [0.5, 0.5, 0.5, 0.5])
  let sb2 = @lm.slot_bank_new([0, 0], uk, lam=0.8, w_slot=0.3)
  assert_true(sb2.defect < 1.0e-15, msg="uniform chain lumpable")
  // 質量推前守恆
  let mu = [0.4, 0.3, 0.2, 0.1]
  let z = @lm.slot_push(sb, mu)
  let mut zs = 0.0
  for c in 0..<2 {
    zs = zs + z[c]
  }
  assert_true((zs - 1.0).abs() < 1.0e-12, msg="push mass conserved")
  assert_true((z[0] - 0.7).abs() < 1.0e-12, msg="push exact")
  // 快路徑 vs eDSL 路徑（push_partition + pushforward）等值
  @lm.slot_bank_reset(sb)
  let fast = @lm.slot_bank_step(sb, mu)
  @lm.slot_bank_reset(sb)
  let slow = @lm.slot_bank_step_edsl(sb, mu)
  for h in 0..<4 {
    assert_true((fast[h] - slow[h]).abs() < 1.0e-12, msg="fast = edsl path")
  }
  // 槽質量駐留：λ=0.8 遺忘，收斂到固定點
  for _ in 0..<30 {
    let _ = @lm.slot_bank_step(sb, mu)
  }
  let mut ms = 0.0
  for c in 0..<2 {
    ms = ms + sb.mass[c]
  }
  assert_true((ms - 1.0).abs() < 1.0e-12, msg="bank mass sums to 1")
}

///|
test "T-lm-ssm-5 k-means 分槽：指派合法、決定性" {
  // 4 個中心排成兩簇（±x 軸）
  let cent = [1.0, 0.0, 0.98, 0.2, -1.0, 0.0, -0.98, -0.2]
  let a1 = @lm.slot_partition_kmeans(cent, 4, 2, 2)
  let a2 = @lm.slot_partition_kmeans(cent, 4, 2, 2)
  for h in 0..<4 {
    assert_eq(a1[h], a2[h])
    assert_true(a1[h] >= 0 && a1[h] < 2, msg="class in range")
  }
  // 相近者同簇：0 與 1 同、2 與 3 同、0 與 2 不同
  assert_eq(a1[0], a1[1])
  assert_eq(a1[2], a1[3])
  assert_true(a1[0] != a1[2], msg="opposite clusters separated")
}

///|
test "T-lm-ssm-6 zero-copy 緩衝重用與審計：acc/zbuf 跨步同實體；BSR 殘差≈0" {
  let tt = toy_tt4()
  let gc = @lm.GateCfg()
  let s = @lm.ssm5_new(4, 2, gc, 0.1, 0.4, 0.2, 0.3, tt, 2, None)
  let acc0 = s.acc
  let zb0 = s.zbuf
  let _ = @lm.ssm5_step(s, [0.4, 0.3, 0.2, 0.1], 2.0)
  let _ = @lm.ssm5_step(s, [0.2, 0.2, 0.3, 0.3], 4.0)
  assert_true(physical_equal(s.acc, acc0), msg="acc buffer reused")
  assert_true(physical_equal(s.zbuf, zb0), msg="zbuf buffer reused")
  assert_eq(s.steps, 2)
  assert_true(
    s.rho_last >= gc.rho_min && s.rho_last <= gc.rho_max,
    msg="rho in range",
  )
  // 審計：BSR/結合律/視圖殘差皆 ≈ 0
  let (bsr, od, zv) = @lm.ssm5_audit(s)
  assert_true(bsr < 1.0e-12, msg="bsr residual")
  assert_true(od < 1.0e-12, msg="odsys associativity")
  assert_true(zv < 1.0e-12, msg="zview residual")
  // clone 決定性：clone 後同步走相同輸入 → 逐位相同
  let c = @lm.ssm5_clone(s)
  let a = @lm.ssm5_step(s, [0.25, 0.25, 0.25, 0.25], 3.0)
  let b = @lm.ssm5_step(c, [0.25, 0.25, 0.25, 0.25], 3.0)
  for h in 0..<4 {
    assert_eq(a[h], b[h])
  }
}

///|
test "T-lm-ssm 回歸：槽數大於狀態數時夾到 hsz（不留空槽）" {
  // 3 狀態、要求 5 槽
  let tt = [0.8, 0.1, 0.1, 0.1, 0.8, 0.1, 0.1, 0.1, 0.8]
  match @lm.slot_bank_from_tt(3, 5, tt, 0.8, 0.25) {
    Some(sb) => {
      assert_eq(sb.k, 3)
      assert_eq(sb.mass.length(), 3)
      for c in 0..<sb.k {
        assert_true(sb.inv_sz[c] > 0.0, msg="槽 \{c} 不得為空")
      }
    }
    None => assert_true(false, msg="bank expected")
  }
}

///|
test "T-lm-ssm 回歸：狀態的過渡分佈相同時聚類留下空槽，槽庫只保留實際用到的槽" {
  // 4 狀態的列完全相同：k-means 只會用到 1 槽（要求 3 槽）
  let tt = Array::make(16, 0.25)
  let sb = @lm.slot_bank_from_tt(4, 3, tt, 0.8, 0.25).unwrap()
  assert_eq(sb.part.n_classes, sb.k)
  assert_true(sb.k < 3, msg="此例必有空槽，k=\{sb.k}")
  let mut mass = 0.0
  for x in sb.mass {
    mass += x
  }
  assert_true((mass - 1.0).abs() < 1.0e-12, msg="駐留質量總和為 1")
  let lift = @lm.slot_bank_step(sb, [0.4, 0.3, 0.2, 0.1])
  let slow = lift.fold(init=0.0, (a, b) => a + b)
  assert_true((slow - 1.0).abs() < 1.0e-12, msg="抬升後質量守恆")
}
