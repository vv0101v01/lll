// 狀態索引範疇與貝氏透鏡定理（T-idx-1, T-lens-1..3）

///|
test "T-idx-1 索引範疇函子性：逐點單位與結合" {
  let src = [2, 3, 2]
  let mid = [3, 2, 4]
  let f = @markov.FiberMap::{
    ks: [
      @markov.random_kernel(2, 3, 131),
      @markov.random_kernel(3, 2, 132),
      @markov.random_kernel(2, 4, 133),
    ],
  }
  let g = @markov.FiberMap::{
    ks: [
      @markov.random_kernel(3, 2, 134),
      @markov.random_kernel(2, 2, 135),
      @markov.random_kernel(4, 3, 136),
    ],
  }
  let h = @markov.FiberMap::{
    ks: [
      @markov.random_kernel(2, 2, 137),
      @markov.random_kernel(2, 5, 138),
      @markov.random_kernel(3, 2, 139),
    ],
  }
  let lhs = @markov.fiber_seq(@markov.fiber_seq(f, g), h)
  let rhs = @markov.fiber_seq(f, @markov.fiber_seq(g, h))
  check_close(@markov.fiber_max_diff(lhs, rhs), 0.0, 1.0e-9)
  let idm = @markov.fiber_id(src)
  check_close(@markov.fiber_max_diff(@markov.fiber_seq(idm, f), f), 0.0, 1.0e-9)
  check_close(
    @markov.fiber_max_diff(@markov.fiber_seq(f, @markov.fiber_id(mid)), f),
    0.0,
    1.0e-9,
  )
}

///|
test "T-lens-1 典範投影透鏡三律皆成立" {
  let l = @markov.projection_lens(3, 2) // S = A×R = 6
  check_close(@markov.law_lens_getput(l), 0.0, 1.0e-9)
  check_close(@markov.law_lens_putget(l), 0.0, 1.0e-9)
  check_close(@markov.law_lens_putput(l), 0.0, 1.0e-9)
}

///|
test "T-lens-2 後驗式貝氏透鏡違反 GetPut（遺忘隱狀態）" {
  let get = @markov.random_kernel(6, 2, 141)
  let mu = @markov.uniform(6)
  let bl = @markov.bayes_lens(get, mu)
  assert_true(
    @markov.law_lens_getput(bl) > 1.0e-3,
    msg="後驗更新非良行為透鏡：GetPut 違反",
  )
}

///|
test "T-lens-3 更新定理：後驗透鏡 PutGet ⟺ 觀測無噪" {
  let mu = @markov.uniform(6)
  // 無噪：get 為確定滿射（每像恰一原像不必——只需確定）
  let clean = @markov.mk_det(2, [0, 0, 0, 1, 1, 1])
  let bl_clean = @markov.bayes_lens(clean, mu)
  check_close(@markov.law_lens_putget(bl_clean), 0.0, 1.0e-9)
  // 有噪：PutGet = 預測分佈 − δ_a > 0
  let noisy = @markov.random_kernel(6, 2, 142)
  let bl_noisy = @markov.bayes_lens(noisy, mu)
  assert_true(
    @markov.law_lens_putget(bl_noisy) > 1.0e-3,
    msg="有噪觀測破壞 PutGet",
  )
}
