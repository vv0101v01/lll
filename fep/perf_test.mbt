// 效能層語法（T3-pf-1..3）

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
test "T3-DSL1 Precision ⇔ 1/σ²（描述與底層公式一致）" {
  let g = @fep.Precision([2.0], err=[1.0]).run()
  close3(g, 2.0, 1.0e-12) // Γ=[1/σ²]：σ²=0.5 → Γ=2 → eᵀΓe=2
  let vars = [1.0, 2.0, 4.0]
  let gamma = Array::makei(3, fn(i) { 1.0 / vars[i] })
  let e = [1.0, -1.0, 0.5]
  close3(@fep.Precision(gamma, err=e).run(), @fep.swe(gamma, e), 1.0e-12)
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
      (@fep.logtab_eval(t, x) - @math.ln(x)).abs() < 1.0e-6,
      msg="x=\{x} got=\{@fep.logtab_eval(t, x)}",
    )
  }
  assert_true(@fep.logtab_error_bound(t) < 1.0e-6, msg="界須有意義")
  assert_true(
    @fep.logtab_max_error(t) <= @fep.logtab_error_bound(t) + 1.0e-12,
    msg="實測 ≤ 界",
  )
}
