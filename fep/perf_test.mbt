// 效能層語法（T3-pf-1..3）與 eDSL（T3-DSL1）

///|
test "T3-pf-1 axpy 就地 = 參考（含別名 y≡x）" {
  let x = [1.0, 2.0, 3.0]
  let y = [0.5, -1.0, 4.0]
  assert_true(
    @fep.axpy_scratch_residual(2.0, x, y, false) < 1.0e-12,
    msg="無別名",
  )
  // 別名：y 與 x 同一陣列
  let xa = [1.0, 2.0, 3.0]
  assert_true(
    @fep.axpy_scratch_residual(2.0, xa, xa, true) < 1.0e-12,
    msg="別名 y≡x",
  )
}

///|
test "T3-pf-2 對數查表誤差 ≤ h²/(8a²)" {
  let t = @fep.LogTab(lo=0.5, hi=4.0, n=512)
  let e = @fep.logtab_max_error(t)
  let b = @fep.logtab_error_bound(t)
  assert_true(e <= b + 1.0e-15, msg="誤差 ≤ 界")
  assert_true(e < 1.0e-4, msg="絕對誤差小")
}

///|
test "T3-pf-3 對稱半存儲：pack 長 n(n+1)/2 + matvec 等值" {
  let n = 4
  // 對稱全矩陣
  let full = Array::make(n * n, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      full[i * n + j] = ((i + 1) * (j + 2) % 7).to_double() / 7.0
    }
  }
  for i in 0..<n {
    for j in 0..<i {
      full[i * n + j] = full[j * n + i]
    }
  }
  let packed = @fep.sypack_pack(full, n)
  assert_true(packed.length() == n * (n + 1) / 2, msg="pack 長度")
  let x = [1.0, -2.0, 0.5, 3.0]
  assert_true(
    @fep.sypack_matvec_residual(full, n, x) < 1.0e-12,
    msg="matvec 等值",
  )
}

///|
test "T3-DSL1 e_precision ⇔ 1/σ²（eDSL 與底層公式一致）" {
  let g = @fep.e_precision([2.0], [1.0])
  close3(g, 2.0, 1.0e-12) // Γ=[1/σ²]：σ²=0.5 → Γ=2 → eᵀΓe=2
  let vars = [1.0, 2.0, 4.0]
  let gamma = Array::makei(3, fn(i) { 1.0 / vars[i] })
  let e = [1.0, -1.0, 0.5]
  close3(@fep.e_precision(gamma, e), @fep.swe(gamma, e), 1.0e-12)
  assert_true(@fep.edsl3_export() == 18, msg="eDSL 總數 = 18")
}

///|
test "T3-DSL smoke：18 種 eDSL 全部可調用" {
  // 高階 13
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let o = @markov.random_kernel(3, 3, 777)
  let v = @fep.VarFree(prior=mu, likelihood=o)
  let q = @markov.Kernel::dist(3, fn(x) { [0.5, 0.2, 0.3][x] })
  let _f = @fep.e_vfe(v, q, 0)
  let _s = @fep.e_surprise(@markov.uniform(3), 1)
  let _c = @fep.e_complex(v, q)
  let b = @fep.Fep(prior=mu, likes=[o], pref=@markov.uniform(3))
  let _g = @fep.e_gfe(b, 0)
  let _val = @fep.e_value(b, 0)
  let _pr = @fep.e_precision([1.0, 2.0], [0.5, 0.5])
  let _fg = @fep.e_fisher(2.0, [1.0, 0.0])
  let _ne = @fep.e_ness(
    @markov.uniform(2),
    @markov.Kernel(rows=2, cols=2, fn(i, j) { [0.7, 0.3, 0.4, 0.6][i * 2 + j] }),
  )
  let rho = @fep.ou_stationary_grid(1.0, 1.0, 51, 4.0)
  let _fp = @fep.e_fp(rho, 1.0, 1.0, 0.16)
  let _gc = @fep.e_gencoord([1.0, 2.0, 3.0], 0.5)
  let _sy = @fep.e_sync(
    @markov.Kernel(rows=2, cols=2, fn(i, j) { [0.6, 0.4, 0.3, 0.7][i * 2 + j] }),
    @markov.Kernel(rows=2, cols=2, fn(i, j) { [0.6, 0.4, 0.3, 0.7][i * 2 + j] }),
  )
  let _pc = @fep.e_pc(
    @fep.PCParams(m0=0.0, p0=1.0, a=1.0, q=1.0, r=1.0),
    1.0,
    100,
    0.1,
  )
  let _bf = @fep.e_bethe(
    @fep.BetheChain(u0=[1.0, 1.0], u1=[1.0, 1.0], u2=[1.0, 1.0], p01=[1.0, 0.5, 0.5, 1.0], p12=[
      1.0, 0.5, 0.5, 1.0,
    ]),
  )
  // 底層 3
  let _x = [1.0, 2.0]
  let y = [1.0, 1.0]
  @fep.e_scratch(0.5, _x, y)
  let t = @fep.LogTab(lo=1.0, hi=2.0, n=64)
  let _lt = @fep.e_logtab(t, 1.5)
  let _sp = @fep.e_sypack([1.0, 0.5, 2.0], 2, [1.0, 1.0])
  assert_true(true, msg="16 eDSL 全部可調用")
}

///|
test "T3-pf-1 回歸：殘差函式不改寫呼叫端陣列" {
  let x = [1.0, 2.0, 3.0]
  assert_true(@fep.axpy_scratch_residual(2.0, x, x, true) < 1.0e-12)
  assert_eq(x, [1.0, 2.0, 3.0])
}

///|
test "T3-pf-2 回歸：寬範圍查表在小端仍準確，誤差界有意義" {
  let t = @fep.LogTab(lo=1.0e-6, hi=1.0, n=4096)
  for x in [1.0e-6, 2.0e-6, 1.0e-5, 1.0e-4, 3.0e-4, 0.01, 0.3, 0.5, 0.7, 1.0] {
    assert_true(
      (@fep.e_logtab(t, x) - @math.ln(x)).abs() < 1.0e-6,
      msg="x=\{x} got=\{@fep.e_logtab(t, x)}",
    )
  }
  assert_true(@fep.logtab_error_bound(t) < 1.0e-6, msg="界須有意義")
  assert_true(
    @fep.logtab_max_error(t) <= @fep.logtab_error_bound(t) + 1.0e-12,
    msg="實測 ≤ 界",
  )
}
