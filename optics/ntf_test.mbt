// 神經張量融合層（NTF）定理測試：T-ntf-1..9
// 定理陳述見 ntf.mbt 檔頭與 docs/theory.md §30e。

///|
/// 測試用：秩 1 矩陣 K = c·u·vᵀ。
fn rank1(a : Double, b : Double, c : Double, s : Double) -> @markov.Kernel {
  @markov.Kernel(rows=3, cols=3, fn(i, j) {
    let ui = if i == 0 { a } else if i == 1 { b } else { c }
    let vj = if j == 0 { a } else if j == 1 { b } else { c }
    s * ui * vj
  })
}

///|
test "T-ntf-1 自由能譜駐點：閉式解殘差 0、λ=0 無收縮、嚴格單調、湮滅分支" {
  let eps = 1.0e-3
  for a in [0.25, 1.0, 3.5, 7.5] {
    // 駐點方程殘差（含 λ = 0 邊界）
    for lam in [0.0, 1.0e-3, 0.05, 0.25] {
      check_close2(@optics.fe_stationary_residual(a, lam, eps), 0.0, 1.0e-12)
    }
    // λ = 0 ⇒ σ* = a（無收縮）
    check_close2(@optics.fe_stationary(a, 0.0, eps), a, 1.0e-12)
    // 嚴格單調 dσ*/dλ < 0
    let s1 = @optics.fe_stationary(a, 0.01, eps)
    let s2 = @optics.fe_stationary(a, 0.02, eps)
    assert_true(s2 < s1, msg="自由能溫度上升必使譜值下降")
    assert_true(s1 <= a, msg="σ* ≤ a（收縮）")
    // 駐點確實是極小：F(σ*) ≤ F(σ* ± δ)
    let obs = [a]
    let star = [s1]
    let f0 = @optics.fe_value(star, obs, 0.01, eps)
    let up = [s1 + 0.01]
    let dn = [s1 - 0.01]
    assert_true(
      f0 <= @optics.fe_value(up, obs, 0.01, eps),
      msg="駐點為極小（上側）",
    )
    assert_true(
      f0 <= @optics.fe_value(dn, obs, 0.01, eps),
      msg="駐點為極小（下側）",
    )
  }
  // 湮滅：a ≤ λ/w ⇒ σ* = 0；此時 F′(0) ≥ 0，邊界確為極小
  assert_eq(@optics.fe_stationary(0.7, 1.0, eps), 0.0)
  check_close2(@optics.fe_stationary_residual(0.7, 1.0, eps), 0.0, 1.0e-12)
}

///|
test "T-ntf-1 臨界：σ* 對 a 為 2-Lipschitz、對 √λ 為 2√2-Lipschitz" {
  let eps = 1.0e-3
  // λ_c = (a+ε)²/4 為舊公式之跳變點；掃過整段含 λ_c 與湮滅門檻
  for lam in [1.0e-8, 5.0e-7, 0.01, 0.25, 2.0] {
    let h = 1.0e-4
    for i in 0..<20000 {
      let a = i.to_double() * h
      let d = @optics.fe_stationary(a + h, lam, eps) -
        @optics.fe_stationary(a, lam, eps)
      assert_true(
        d >= -1.0e-12 && d <= 2.0 * h + 1.0e-12,
        msg="λ=\{lam} a=\{a}",
      )
    }
  }
  for a in [0.01, 0.2, 1.0] {
    let h = 1.0e-4
    for i in 0..<20000 {
      let mu = i.to_double() * h
      let d = @optics.fe_stationary(a, mu * mu, eps) -
        @optics.fe_stationary(a, (mu + h) * (mu + h), eps)
      assert_true(
        d >= -1.0e-12 && d <= 2.8285 * h + 1.0e-12,
        msg="a=\{a} μ=\{mu}",
      )
    }
  }
}

///|
test "T-ntf-1 全域：σ* 在格點搜尋中恆為最小" {
  let eps = 1.0e-3
  for lam in [1.0e-7, 1.0e-3, 0.04, 0.5, 3.0] {
    for a in [0.0, 0.0632, 0.1, 0.4, 0.7072, 1.2, 4.0] {
      let best = @optics.fe_value(
        [@optics.fe_stationary(a, lam, eps)],
        [a],
        lam,
        eps,
      )
      for i in 0..<2000 {
        let f = @optics.fe_value([i.to_double() * 0.0025], [a], lam, eps)
        assert_true(best <= f + 1.0e-12, msg="λ=\{lam} a=\{a} i=\{i}")
      }
    }
  }
}

///|
/// 正交矩陣（隨機矩陣之 QR 因子）。
fn ortho(n : Int32, seed : Int32) -> @markov.Kernel {
  @markov.orth_factor(@markov.random_kernel(n, n, seed)).1
}

///|
/// 群作用 K ↦ AKBᵀ。
fn act(
  a : @markov.Kernel,
  k : @markov.Kernel,
  b : @markov.Kernel,
) -> @markov.Kernel {
  @markov.matmul(@markov.matmul(a, k), @markov.transpose(b))
}

///|
test "T-ntf-2 補全：期望張量不動、未觀測能量以容量先驗記入預算" {
  // 秩 1：K = s·u·uᵀ，譜 = [s·‖u‖², 0, 0]，‖u‖² = 5.25
  let k = rank1(1.0, 2.0, 0.5, 1.5)
  let sp = @optics.svd_small(k)
  assert_eq(sp.s.length(), 3)
  assert_eq(sp.rank(), 1) // 零模態沒有方向
  check_close2(sp.s[0], 7.875, 1.0e-10)
  check_close2(sp.s[1], 0.0, 1.0e-10)
  let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, 1.0e-9, 0.0)
  assert_eq(layer.sigma.length(), 1)
  check_close2(@markov.max_diff(@optics.ntf_read(layer), k), 0.0, 1.0e-10)
  // 兩個未觀測模態各得先驗 σ̄² = 7.875²，期望能量為三倍
  check_close2(layer.slack, 2.0 * 7.875 * 7.875, 1.0e-8)
  check_close2(layer.energy() / @markov.fro2(k), 3.0, 1.0e-10)
  // 停用補全 ⇒ 沒有預算
  check_close2(@optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 0.0).slack, 0.0, 1.0e-20)
}

///|
test "T-ntf-2 等變：融合與 K ↦ AKBᵀ 可交換（含截斷、重根、收縮）" {
  let low = @markov.Kernel(rows=4, cols=5, (i, j) => {
    (i + 1).to_double() * (j - 1).to_double() + i.to_double()
  })
  // 譜 (3, 2, 2, 1)：δ 截斷落在重根中間
  let tied = @markov.Kernel(rows=4, cols=5, (i, j) => {
    if i == j {
      [3.0, 2.0, 2.0, 1.0][i]
    } else {
      0.0
    }
  })
  for seed in 0..<8 {
    let (a, b) = (ortho(4, 31 + seed), ortho(5, 71 + seed))
    let check = (k : @markov.Kernel, lam, tau, delta) => {
      let here = @optics.ntf_fuse(k, lam, 1.0e-3, tau, delta)
      let there = @optics.ntf_fuse(act(a, k, b), lam, 1.0e-3, tau, delta)
      check_close2(
        @markov.max_diff(
          @optics.ntf_read(there),
          act(a, @optics.ntf_read(here), b),
        ),
        0.0,
        1.0e-9,
      )
      check_close2(there.slack, here.slack, 1.0e-9)
      assert_eq(there.bonds, here.bonds)
    }
    check(low, 0.0, 1.0e-9, 0.0)
    check(low, 0.3, 1.0e-9, 0.0)
    check(low, 0.0, 1.0e-9, 0.5)
    check(tied, 0.0, -1.0, 0.3)
    check(@markov.random_kernel(4, 5, 900 + seed), 0.05, -1.0, 0.05)
  }
}

///|
test "T-ntf-2 補空間二次型：變異數與各向同性代表皆等變、總能量守恆" {
  let sym = act(
    ortho(5, 11),
    @markov.Kernel(rows=5, cols=5, (i, j) => {
      if i == j {
        [4.0, 2.0, 0.0, 0.0, 0.0][i]
      } else {
        0.0
      }
    }),
    ortho(5, 11),
  )
  let t = @optics.ntf_fuse(sym, 0.0, 1.0e-3, 1.0e-9, 0.0).core()
  let a = ortho(5, 12)
  let u = @optics.ntf_fuse(act(a, sym, a), 0.0, 1.0e-3, 1.0e-9, 0.0).core()
  let turn = (x : Array[Double]) => {
    Array::makei(5, i => {
      let mut s = 0.0
      for j in 0..<5 {
        s = s + @markov.at(a, i, j) * x[j]
      }
      s
    })
  }
  let (x, y) = ([0.5, -1.0, 2.0, 0.25, 1.0], [1.0, 0.5, -0.5, 2.0, -1.5])
  let (v1, f1) = @edsl_low.tcore_residual(t, x, y)
  let (v2, f2) = @edsl_low.tcore_residual(u, turn(x), turn(y))
  check_close2(v1, v2, 1.0e-9)
  check_close2(f1.unwrap(), f2.unwrap(), 1.0e-9)
  assert_true(v1 > 0.1 && f1.unwrap().abs() > 0.1)
  // 對整組標準基求和：Σ Var = E；同空間時 ‖α(I − UUᵀ)‖² = E
  let mut sum = 0.0
  let mut sq = 0.0
  let axis = p => Array::makei(5, i => if i == p { 1.0 } else { 0.0 })
  for p in 0..<5 {
    for q in 0..<5 {
      let (v, f) = @edsl_low.tcore_residual(t, axis(p), axis(q))
      let f = f.unwrap()
      sum = sum + v
      sq = sq + f * f
    }
  }
  check_close2(sum, t.slack, 1.0e-9)
  check_close2(sq, t.slack, 1.0e-9)
  // 異空間（非方陣）只有變異數
  let wide = @optics.ntf_fuse(
    @markov.Kernel(rows=2, cols=3, (_, _) => 1.0),
    0.0,
    1.0e-3,
    1.0e-9,
    0.0,
  )
  assert_true(
    @edsl_low.tcore_residual(wide.core(), [1.0, 0.0], [0.0, 1.0, 0.0]).1 is None,
  )
}

///|
test "T-ntf-2 病態：分級矩陣的小奇異值與基底正交性" {
  let s = [1.0, 1.0e-4, 1.0e-8, 1.0e-10]
  let b = ortho(4, 42)
  let k = @markov.Kernel(rows=4, cols=4, (i, j) => s[i] * @markov.at(b, i, j))
  for sp in [@optics.svd_small(k), @optics.svd_small(@markov.transpose(k))] {
    for i in 0..<4 {
      check_close2(sp.s[i] / s[i], 1.0, 1.0e-6)
    }
    let gram = @markov.matmul(sp.vt, @markov.transpose(sp.vt))
    check_close2(@markov.max_diff(gram, @markov.idn(4)), 0.0, 1.0e-12)
    let gram = @markov.matmul(@markov.transpose(sp.u), sp.u)
    check_close2(@markov.max_diff(gram, @markov.idn(4)), 0.0, 1.0e-12)
  }
}

///|
test "T-ntf-3 正交投影儲存：冪等、對稱、殘差正交、無損" {
  let k = @markov.random_kernel(4, 5, 701)
  let (_, q) = @optics.ntf_project_store(k, 3)
  check_close2(@optics.projector_residual(q), 0.0, 1.0e-12)
  check_close2(@optics.orthogonality_residual(k, q), 0.0, 1.0e-12)
  // 秩 2 矩陣，r = 2 ⇒ 投影為恆等（無損儲存）
  let r2 = @markov.Kernel(rows=3, cols=4, fn(i, j) {
    (i + 1).to_double() * (j + 1).to_double() +
    (j.to_double() - 1.0) * i.to_double()
  })
  let (_, q2) = @optics.ntf_project_store(r2, 2)
  check_close2(@optics.storage_residual(r2, q2), 0.0, 1.0e-10)
  // 投影子譜形：P² = P 之殘差在低秩與滿秩皆 0
  let (_, q3) = @optics.ntf_project_store(@markov.random_kernel(3, 3, 702), 3)
  check_close2(@optics.projector_residual(q3), 0.0, 1.0e-12)
}

///|
test "T-ntf-4 容量恢復：自由能容量缺口 > 0，投影儲存缺口歸零" {
  let k = @markov.random_kernel(4, 4, 703)
  let eps = 1.0e-3
  let lam = 0.05
  let sp = @optics.svd_small(k)
  // 自由能單獨學習（不補全）：譜收縮 ⇒ 容量不足
  let shrunk = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    let mut acc = 0.0
    for t in 0..<4 {
      acc = acc +
        @optics.fe_stationary(sp.s[t], lam, eps) *
        @markov.at(sp.u, i, t) *
        @markov.at(sp.vt, t, j)
    }
    acc
  })
  let deficit_fe = @optics.capacity_deficit(k, shrunk)
  assert_true(
    deficit_fe > 1.0e-4,
    msg="自由能階段容量缺口嚴格為正",
  )
  // 投影儲存（r = 秩）⇒ 容量比 1、缺口 0
  let (store, _) = @optics.ntf_project_store(k, 4)
  check_close2(@optics.capacity_ratio(k, store), 1.0, 1.0e-10)
  check_close2(@optics.capacity_deficit(k, store), 0.0, 1.0e-12)
}

///|
test "T-ntf-5 張量網絡維度：δ-截斷、秩下界、參數嚴格節省" {
  let sigma = [4.0, 3.0, 0.5, 0.01]
  assert_eq(@optics.bond_choose(sigma, 0.0), 4) // δ = 0 ⇒ 數值秩
  assert_eq(@optics.bond_choose(sigma, 1.0e-3), 3) // 尾能量 4e-6 < 1e-3
  assert_eq(@optics.bond_choose(sigma, 0.05), 2) // 尾能量 ≈ 0.0099 < 0.05
  assert_true(
    @optics.bond_tail_ratio(sigma, 3) <= 1.0e-3,
    msg="δ-截斷之尾能量比須 ≤ δ",
  )
  // 展開秩引理：秩 2 矩陣在 r = 2 時尾能量 = 0
  let r2 = @markov.Kernel(rows=3, cols=4, fn(i, j) {
    (i + 1).to_double() * (j + 1).to_double() +
    (i.to_double() - 1.0) * j.to_double()
  })
  let sp = @optics.svd_small(r2)
  assert_eq(@optics.bond_choose(sp.s, 0.0), 2)
  // TT 參數計數 vs 稠密
  assert_eq(@optics.tt_param_count([4, 4, 4], [2, 2]), 32)
  assert_eq(@optics.dense_param_count([4, 4, 4]), 64)
  // 秩 2 之 6×8 張量：δ-截斷取 r = 2 ⇒ 參數 6·2 + 2·8 = 28 < 48
  let lowrank = @markov.Kernel(rows=6, cols=8, fn(i, j) {
    (i.to_double() + 1.0) * (j.to_double() + 2.0) +
    (2.0 - i.to_double()) * (j.to_double() - 1.0)
  })
  // 停用補全（tau < 0），維度純由 δ-截斷決定
  let layer = @optics.ntf_fuse(lowrank, 0.0, 1.0e-3, -1.0, 1.0e-3)
  assert_eq(layer.bonds[0], 2)
  assert_true(
    @optics.ntf_layer_params(layer) < @optics.dense_param_count(layer.dims),
    msg="融合層參數量須嚴格小於稠密張量",
  )
}

///|
test "T-ntf-6 對偶空間：伴隨配對恆等式與最優步長單調下降" {
  let k = @markov.random_kernel(4, 5, 705)
  let (_, q) = @optics.ntf_project_store(k, 2)
  // 配對恆等式 ⟨PE, E⟩ = ‖PE‖²
  check_close2(@optics.dual_pairing_residual_n(k, q), 0.0, 1.0e-12)
  // 由零張量出發：一步最優步長使殘差嚴格下降
  let (_, before, after) = @optics.ntf_dual_step(
    k,
    @markov.Kernel(rows=4, cols=5, fn(_, _) { 0.0 }),
    q,
  )
  assert_true(after < before, msg="對偶更新必使殘差嚴格下降")
  // E ∈ range(P)（q 張滿 K 之列空間，r = 秩）⇒ 一步歸零
  let (_, qf) = @optics.ntf_project_store(k, 4)
  let (_, b2, a2) = @optics.ntf_dual_step(
    k,
    @markov.Kernel(rows=4, cols=5, fn(_, _) { 0.0 }),
    qf,
  )
  check_close2(b2, @markov.fro2(k).sqrt(), 1.0e-10)
  check_close2(a2, 0.0, 1.0e-10)
  // 最優步長 = ⟨PE,E⟩/‖PE‖² 且恰為 1（E 已在值域內）
  let e = k
  check_close2(@optics.dual_optimal_eta(e, qf), 1.0, 1.0e-10)
}

///|
test "T-ntf-7 商空間壓縮：Eckart–Young 精確式與秩截斷" {
  let k = @markov.random_kernel(4, 5, 706)
  for r in 0..<4 {
    check_close2(@optics.eckart_young_residual(k, r), 0.0, 1.0e-10)
  }
  // 精確秩 2：r = 2 時丟棄能量 = 0
  let r2 = @markov.Kernel(rows=4, cols=5, fn(i, j) {
    (i.to_double() + 0.5) * (j.to_double() - 1.0) +
    i.to_double() * 2.0 * j.to_double()
  })
  let (_, discarded) = @optics.ntf_quot_compress(r2, 2)
  check_close2(discarded, 0.0, 1.0e-10)
  check_close2(@optics.eckart_young_residual(r2, 2), 0.0, 1.0e-10)
  check_close2(@optics.eckart_young_residual(r2, 3), 0.0, 1.0e-10)
}

///|
test "T-ntf-8 三演算法同構：正交/對偶/商 三路徑重建一致" {
  let r2 = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    (i.to_double() + 1.0) * (j.to_double() + 2.0) +
    (1.0 - i.to_double()) * (2.0 - j.to_double())
  })
  check_close2(@optics.ntf_algo_agreement_residual(r2, 2), 0.0, 1.0e-10)
  let k = @markov.random_kernel(3, 4, 707)
  check_close2(@optics.ntf_algo_agreement_residual(k, 3), 0.0, 1.0e-10)
}

///|
test "T-ntf-9 底層等值：V128 FMA 內積與分塊融合投影" {
  let x = [0.5, -1.25, 3.0, 0.75, -0.5, 2.0, 1.0]
  let y = [1.0, 0.25, -2.0, 1.5, 0.5, -0.75, 3.0]
  check_close2(@edsl_low.v128_dot_residual(x, y), 0.0, 1.0e-12)
  // 軸加：V128 版與純量版一致
  let a = Array::makei(7, fn(i) { i.to_double() })
  let b = Array::makei(7, fn(i) { 2.0 * i.to_double() - 1.0 })
  let b2 = Array::makei(7, fn(i) { 2.0 * i.to_double() - 1.0 })
  @edsl_low.axpy_v128(0.5, a, b)
  for i in 0..<7 {
    b2[i] = b2[i] + 0.5 * a[i]
  }
  let mut mx = 0.0
  for i in 0..<7 {
    let d = (b[i] - b2[i]).abs()
    if d > mx {
      mx = d
    }
  }
  check_close2(mx, 0.0, 1.0e-14)
  // 分塊融合投影 = naive 投影
  let k = @markov.random_kernel(5, 6, 708)
  let (_, q) = @optics.ntf_project_store(k, 3)
  check_close2(@edsl_low.block_project_residual(k, q, 2), 0.0, 1.0e-12)
  check_close2(@edsl_low.block_project_residual(k, q, 1), 0.0, 1.0e-12)
}

///|
test "T-ntf-10 融合層端到端：學習→投影→讀出之損失有界且參數節省" {
  // 8×8、精確秩 3 之張量：r = 3 ⇒ 參數 8·3 + 3·8 + 3 = 51 < 64
  let k = @markov.Kernel(rows=8, cols=8, fn(i, j) {
    (i.to_double() + 1.0) * (j.to_double() - 1.0) +
    (2.0 - i.to_double()) * (j.to_double() + 0.5) +
    i.to_double() * i.to_double() * (j.to_double() * j.to_double())
  })
  // tau < 0：停用補全（純學習模式），使尾能量界可精確核對
  let layer = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 1.0e-12)
  assert_eq(layer.bonds[0], 3)
  let read = @optics.ntf_read(layer)
  // δ-截斷誤差 ≤ δ·‖K‖²（尾能量界）
  let d = @markov.Kernel(rows=8, cols=8, fn(i, j) {
    @markov.at(k, i, j) - @markov.at(read, i, j)
  })
  let tail = @markov.fro2(d)
  assert_true(
    tail <= 1.0e-12 * @markov.fro2(k) + 1.0e-9,
    msg="截斷誤差須受 δ·‖K‖² 界控",
  )
  assert_true(
    @optics.ntf_layer_params(layer) <= @optics.dense_param_count(layer.dims),
    msg="參數量不超過稠密張量",
  )
  // 讀出之譜與層內譜一致（儲存自洽）
  let sp = @optics.svd_small(read)
  for i in 0..<layer.sigma.length() {
    check_close2(sp.s[i], layer.sigma[i], 1.0e-8)
  }
}

///|
test "T-ntf-5 回歸：δ = 0 之零尾不得因消去誤差而算入 bond" {
  for i in 1..<40 {
    for j in 1..<40 {
      let a = 1.0 + i.to_double() / 7.0
      let b = a * j.to_double() / 41.0
      assert_eq(@optics.bond_choose([a, b, 0.0, 0.0], 0.0), 2)
      assert_eq(@optics.bond_choose([a, b, b / 3.0, 0.0, 0.0], 0.0), 3)
    }
  }
}

///|
test "T-ntf-2 回歸：svd_small 與整體縮放無關（小尺度、大尺度零模態）" {
  let base = fn(scale : Double) {
    @markov.Kernel(rows=3, cols=4, fn(i, j) {
      scale * ((i * 5 + j * 3) % 7 + 1).to_double()
    })
  }
  let s1 = @optics.svd_small(base(1.0)).s
  let rank1 = fn(scale : Double) {
    @markov.Kernel(rows=3, cols=3, fn(i, j) {
      scale * (i + 1).to_double() * (j + 1).to_double()
    })
  }
  for scale in [1.0e-9, 1.0e8] {
    for k in [base(scale), rank1(scale)] {
      let sp = @optics.svd_small(k)
      // vt 之列正交歸一
      let vtv = @markov.matmul(sp.vt, @markov.transpose(sp.vt))
      let id = @markov.Kernel(rows=vtv.rows, cols=vtv.rows, fn(i, j) {
        if i == j {
          1.0
        } else {
          0.0
        }
      })
      assert_true(@markov.max_diff(vtv, id) < 1.0e-9, msg="vt \{scale}")
    }
    let s = @optics.svd_small(base(scale)).s
    for i in 0..<s.length() {
      check_close2(s[i] / scale, s1[i], 1.0e-9)
    }
  }
}

///|
test "T-ntf-8 回歸：r 超過秩時三演算法仍一致" {
  let k = rank1(1.0, 2.0, 0.5, 1.5)
  check_close2(@optics.ntf_algo_agreement_residual(k, 2), 0.0, 1.0e-9)
}

///|
test "T-ntf-2 零矩陣的補全各向同性：σ = 0 的占位模態不佔補空間" {
  // 舊版在此以標準基 e₁ 為已占方向：⟨e₁, Δy⟩ 的變異數成為 0，且單列矩陣無補空間可用
  for shape in [(3, 3), (1, 3), (4, 1)] {
    let (rows, cols) = shape
    let zero = @markov.Kernel(rows~, cols~, (_, _) => 0.0)
    let layer = @optics.ntf_fuse(zero, 0.1, 0.01, 0.1, 0.0)
    assert_true(layer.slack > 0.0)
    let c = layer.core()
    let axis = (n, p) => Array::makei(n, i => if i == p { 1.0 } else { 0.0 })
    let share = layer.slack / (rows * cols).to_double()
    for i in 0..<rows {
      for j in 0..<cols {
        let (v, _) = @edsl_low.tcore_residual(c, axis(rows, i), axis(cols, j))
        check_close2(v, share, 1.0e-12)
      }
    }
  }
  // 全部模態都低於觀測門檻時亦同：方向未被觀測，不得保留
  let faint = @markov.Kernel::flat(rows=2, cols=2, [1.0e-6, 0.0, 0.0, 0.0])
  let c = @optics.ntf_fuse(faint, 0.0, 0.01, 1.0e-3, 0.0).core()
  let (a, _) = @edsl_low.tcore_residual(c, [1.0, 0.0], [1.0, 0.0])
  let (b, _) = @edsl_low.tcore_residual(c, [0.0, 1.0], [0.0, 1.0])
  check_close2(a, b, 1.0e-12)
}
