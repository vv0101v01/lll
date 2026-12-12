// 非平衡穩態（T3-ness-1）

///|
test "T3-ness-1 穩態精確；可逆 EPR=0；非可逆 EPR>0（見證）" {
  // 可逆（對稱）鏈
  let pr = @markov.mk_kernel(3, 3, fn(i, j) {
    [0.6, 0.3, 0.1, 0.3, 0.5, 0.2, 0.1, 0.2, 0.7][i * 3 + j]
  })
  let pir = @fep.stationary(pr)
  assert_true(@fep.stationary_residual(pir, pr) < 1.0e-9, msg="穩態殘差")
  assert_true(
    @fep.entropy_production_rate(pir, pr) < 1.0e-9,
    msg="可逆 EPR = 0",
  )
  assert_true(@fep.reversibility_residual(pir, pr) < 1.0e-9, msg="細緻平衡")
  // 非可逆（循環傾向）鏈：EPR > 0
  let pn = @markov.mk_kernel(3, 3, fn(i, j) {
    [0.7, 0.2, 0.1, 0.1, 0.7, 0.2, 0.2, 0.1, 0.7][i * 3 + j]
  })
  let pin = @fep.stationary(pn)
  assert_true(@fep.stationary_residual(pin, pn) < 1.0e-9, msg="穩態殘差 2")
  assert_true(
    @fep.entropy_production_rate(pin, pn) > 1.0e-6,
    msg="非可逆 EPR > 0",
  )
  assert_true(
    @fep.reversibility_residual(pin, pn) > 1.0e-6,
    msg="破壞細緻平衡",
  )
}

// Fokker–Planck 與亥姆霍茲（T3-fp-1..2）

///|
test "T3-fp-1 OU 平穩密度：FP 殘差 = O(h²) ≈ 0" {
  let k = 1.0
  let d = 1.0
  let n = 401
  let len = 4.0
  let h = 2.0 * len / (n - 1).to_double()
  let rho = @fep.ou_stationary_grid(k, d, n, len)
  // 歸一化檢查 ∫ρ h ≈ 1
  let mut z = 0.0
  for i in 0..<n {
    z = z + rho[i] * h
  }
  close3(z, 1.0, 1.0e-9)
  // FP 殘差（h=0.02 → O(h²) ~ 1e-4 級）
  let r = @fep.fp_stationary_residual(rho, k, d, h)
  assert_true(r < 1.0e-3, msg="FP 平穩殘差 ≈ 0")
}

///|
fn curl_field(n : Int32) -> (Array[Array[Double]], Array[Array[Double]]) {
  let vx = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) { (i.to_double() - 3.0) * 0.1 + j.to_double() * 0.05 })
  })
  let vy = Array::makei(n, fn(i) {
    Array::makei(n, fn(j) {
      (j.to_double() - 3.0) * -0.07 + i.to_double() * 0.03
    })
  })
  (vx, vy)
}

///|
test "T3-fp-2 亥姆霍茲分解：div(w) ≈ 0、∇φ 無旋" {
  let (vx, vy) = curl_field(6)
  let divr = @fep.helmholtz_div_residual(vx, vy, 3000)
  assert_true(divr < 1.0e-6, msg="div(w) ≈ 0（Jacobi 固定點）")
  let curlr = @fep.helmholtz_curl_residual(vx, vy, 3000)
  assert_true(curlr < 1.0e-12, msg="∇φ 無旋")
}

// 廣義運動座標（T3-gm-1）

///|
test "T3-gm-1 冪零 D^n=0、兩算法一致、導數重構 f(t)" {
  let n = 4
  assert_true(@fep.motion_nilpotent_residual(n) < 1.0e-15, msg="D^n = 0")
  // D^{n−1} ≠ 0：直接查
  let d = @fep.motion_shift(n)
  let dn1 = @fep.mpow(d, n, n - 1)
  let mut mx = 0.0
  for v in dn1 {
    let a = v.abs()
    if a > mx {
      mx = a
    }
  }
  assert_true(mx > 0.5, msg="D^{n−1} ≠ 0")
  // 兩算法一致
  let v = [1.0, 2.0, 3.0, 4.0]
  for t in [0.0, 0.5, 1.5, -0.7] {
    assert_true(
      @fep.motion_expmv_agreement(v, t, n) < 1.0e-12,
      msg="exp(tD) 兩路徑",
    )
  }
  // 重構：f(t) = 1 + 2t + 3t² + t³
  let coeffs = [1.0, 2.0, 3.0, 1.0]
  for t in [0.0, 0.3, 1.0, -1.2, 2.5] {
    assert_true(
      @fep.motion_reconstruct_residual(coeffs, t) < 1.0e-10,
      msg="重構 f(t)",
    )
  }
}
