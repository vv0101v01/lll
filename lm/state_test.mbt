// ⑦ 多詞上下文狀態（T-lm-state-1..4）

///|
/// 測試動力學：H=4、ρ=0.5、慢層 0.1、w=0.4、mix=0.2、γ=0.3，tt 為稀疏 Tᵀ。
fn toy_dyn() -> @lm.StateDyn {
  let h = 4
  // T（行隨機 4×4）：T[i][j]；tt[j*h+i] = Tn[i][j]
  let tn = [
    0.5, 0.3, 0.2, 0.0, 0.1, 0.6, 0.3, 0.0, 0.0, 0.2, 0.5, 0.3, 0.2, 0.0, 0.1, 0.7,
  ]
  let tt = Array::make(h * h, 0.0)
  for i in 0..<h {
    for j in 0..<h {
      tt[j * h + i] = tn[i * h + j]
    }
  }
  @lm.state_dyn_new(h, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
}

///|
test "T-lm-state-1 串聯等價：series 輸出 y = 兩層直接遞推（殘差 < 1e-12）" {
  let d = toy_dyn()
  let inputs = [
    [0.4, 0.3, 0.2, 0.1],
    [0.1, 0.1, 0.4, 0.4],
    [0.7, 0.1, 0.1, 0.1],
    [0.25, 0.25, 0.25, 0.25],
    [0.05, 0.5, 0.4, 0.05],
  ]
  let r = @lm.state_series_residual(d, inputs)
  assert_true(r < 1.0e-12, msg="series residual ≈ 0")
  // 串聯系統形狀：2H 狀態、H 進 H 出
  assert_eq(d.series.ns, 8)
  assert_eq(d.series.ni, 4)
  assert_eq(d.series.no, 4)
}

///|
test "T-lm-state-2 BSR 等價：bsr_matvec(A_b,x) = A·x；稀疏審計通過" {
  let d = toy_dyn()
  let n = 2 * d.hsz
  let x = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
  let got = @sheaf.bsr_matvec(d.ab, x)
  // 稠密參考：A·x
  for i in 0..<n {
    let mut acc = 0.0
    for j in 0..<n {
      acc = acc + d.series.a[i * n + j] * x[j]
    }
    assert_true((got[i] - acc).abs() < 1.0e-12, msg="bsr = dense")
  }
  // bsr_residual 殘差審計（@sheaf.bsr_residual(full,n,bs,x) 回傳 max-abs 殘差）
  let res = @sheaf.bsr_residual(d.series.a, n, d.ab.bs, x)
  assert_true(res < 1.0e-12, msg="bsr_residual residual")
  let (nblk, vals, saves) = @lm.state_bsr_audit(d)
  assert_true(nblk > 0, msg="blocks > 0")
  assert_true(vals > 0, msg="vals > 0")
  let _ = saves
}

///|
test "T-lm-state-3 遺忘與歸一：μ 是機率分佈；γ=0、w=0 時閉式一致" {
  // γ=0、慢層關閉（w_slow=0）→ x₁_t = ρ x₁_{t−1} + (1−ρ)u_t
  let d = @lm.state_dyn_plain(3, 0.4, 0.25)
  let inputs = [
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.5, 0.5, 0.0],
  ]
  let x = Array::make(3, 0.0)
  for t in 0..<inputs.length() {
    let u = inputs[t]
    let mu = @lm.state_step(d, u)
    // 期望 x 閉式
    for h in 0..<3 {
      x[h] = 0.4 * x[h] + 0.6 * u[h]
    }
    // μ = 歸一(0.75u + 0.25x)
    let m = Array::make(3, 0.0)
    let mut z = 0.0
    for h in 0..<3 {
      m[h] = 0.75 * u[h] + 0.25 * x[h]
      z = z + m[h]
    }
    for h in 0..<3 {
      m[h] = m[h] / z
      assert_true((mu[h] - m[h]).abs() < 1.0e-12, msg="closed form")
    }
    // 歸一檢查
    let mut s = 0.0
    for h in 0..<3 {
      s = s + mu[h]
    }
    assert_true((s - 1.0).abs() < 1.0e-12, msg="mu sums to 1")
  }
}

///|
test "T-lm-state-4 決定性與 reset：同輸入逐位相同；reset 回到初態" {
  let d1 = toy_dyn()
  let d2 = toy_dyn()
  let u = [0.25, 0.25, 0.25, 0.25]
  let mu1 = @lm.state_step(d1, u)
  let mu2 = @lm.state_step(d2, u)
  for h in 0..<4 {
    assert_eq(mu1[h], mu2[h])
  }
  // 再走一步
  let mu1b = @lm.state_step(d1, u)
  let mu2b = @lm.state_step(d2, u)
  for h in 0..<4 {
    assert_eq(mu1b[h], mu2b[h])
  }
  // reset 後重現初態
  @lm.state_reset(d1)
  let mu1c = @lm.state_step(d1, u)
  for h in 0..<4 {
    assert_true((mu1c[h] - mu1[h]).abs() < 1.0e-15, msg="reset reproducibility")
  }
  // 不同輸入給不同 μ（記憶存在）
  let u2 = [0.9, 0.05, 0.05, 0.0]
  let mu3 = @lm.state_step(d2, u2)
  let mut diff = 0.0
  for h in 0..<4 {
    diff = diff + (mu3[h] - mu2b[h]).abs()
  }
  assert_true(diff > 1.0e-6, msg="state depends on input")
}
