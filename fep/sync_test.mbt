// 同步映射（T3-sync-1）

///|
test "T3-sync-1 共軛對 ↔ 同步映射殘差 0；非共軛 → None（窮盡搜索）" {
  // P：任意鏈；Q = h∘P∘h⁻¹（h = 逆時針循環移位 [1,2,0]）
  let p = @markov.Kernel(rows=3, cols=3, fn(i, j) {
    [0.6, 0.3, 0.1, 0.2, 0.5, 0.3, 0.1, 0.4, 0.5][i * 3 + j]
  })
  let q = @fep.conjugate(p, [1, 2, 0])
  let found = @fep.find_sync(p, q)
  assert_true(found is Some(_), msg="共軛 → 找到同步映射")
  match found {
    Some(hh) =>
      assert_true(@fep.sync_residual(hh, p, q) < 1.0e-9, msg="殘差 0")
    None => abort("unreachable")
  }
  // 非共軛：Q 為另一譜結構（對角優勢度異）→ None
  let q2 = @markov.Kernel(rows=3, cols=3, fn(i, j) {
    [0.9, 0.05, 0.05, 0.05, 0.9, 0.05, 0.05, 0.05, 0.9][i * 3 + j]
  })
  assert_true(@fep.find_sync(p, q2) is None, msg="非共軛 → None")
}

///|
// 預測編碼（T3-pc-1）

///|
test "T3-pc-1 迭代收斂閉式後驗；自由能單調不增" {
  let p = @fep.PCParams(m0=1.0, p0=2.0, a=0.8, q=1.5, r=0.5)
  let y = 2.5
  // 步長保守（0.15），2000 步
  let r = @fep.pc_convergence_residual(p, y, 2000, 0.15)
  assert_true(r < 1.0e-9, msg="PC 固定點 = 閉式後驗")
  let rise = @fep.pc_free_energy_rise(p, y, 500, 0.15)
  assert_true(rise <= 1.0e-12, msg="F 單調不增")
}

// 貝特 / 菊池自由能（T3-bf-1..2）

///|
fn chain3() -> @fep.BetheChain {
  let u0 = [1.2, 0.8]
  let u1 = [0.9, 1.1]
  let u2 = [1.0, 1.0]
  let p01 = [1.0, 0.4, 0.4, 1.0] // 2×2 row-major
  let p12 = [1.0, 0.6, 0.6, 1.0]
  @fep.BetheChain(u0~, u1~, u2~, p01~, p12~)
}

///|
test "T3-bf-1 BP 固定點：F_Bethe = −ln Z（精確性）" {
  let c = chain3()
  let r = @fep.bethe_exactness_residual(c)
  assert_true(r < 1.0e-9, msg="F_Bethe = −ln Z")
}

///|
test "T3-bf-2 變分性：擾動消息信念 F_Bethe ≥ −ln Z" {
  let c = chain3()
  assert_true(@fep.bethe_variation_witness(c, 0.2), msg="擾動 0.2")
  assert_true(@fep.bethe_variation_witness(c, 0.7), msg="擾動 0.7")
  assert_true(@fep.bethe_variation_witness(c, 1.5), msg="擾動 1.5")
}

///|
test "回歸：同步殘差遇 NaN 須傳播" {
  let p = @markov.Kernel::flat(rows=2, cols=2, [0.0 / 0.0, 1.0, 0.0, 1.0])
  let q = @markov.Kernel::flat(rows=2, cols=2, [0.5, 0.5, 0.0, 1.0])
  assert_true(@fep.sync_residual([0, 1], p, q).is_nan())
}

///|
test "panic T3-sync 回歸：sync_residual 拒絕形狀不符之核" {
  let p = @markov.Kernel::flat(rows=2, cols=2, [1.0, 0.0, 0.0, 1.0])
  let q = @markov.Kernel::flat(rows=2, cols=3, [1.0, 0.0, 0.0, 0.0, 1.0, 0.0])
  ignore(@fep.sync_residual([0, 1], p, q))
}

///|
test "T3-bf-3/4/5 三空間特化：一致流形二階抬升、Fenchel 強間隙、相容纖維" {
  assert_true(@fep.bf_orth_check(), msg="bf_orth 正交")
  assert_true(@fep.bf_dual_check(), msg="bf_dual 對偶")
  assert_true(@fep.bf_quot_check(), msg="bf_quot 商")
}
