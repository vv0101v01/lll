// 確定性態射定理（T-det-1..4）

///|
test "T-det-1 確定性對 ∘、⊗、⟨·,·⟩ 封閉" {
  let a = @markov.Kernel::det([0, 2, 1], cod=3) // 3→3
  let b = @markov.Kernel::det([1, 0, 1], cod=2) // 3→2
  let c = @markov.Kernel::det([0, 1, 0], cod=2) // 3→2
  assert_true(@markov.is_deterministic(@markov.compose(b, a)), msg="∘ 封閉")
  assert_true(@markov.is_deterministic(@markov.tensor(a, c)), msg="⊗ 封閉")
  assert_true(
    @markov.is_deterministic(@markov.pair(b, c)),
    msg="⟨·,·⟩ 封閉",
  )
}

///|
test "T-det-2 copy 與 discard 皆確定" {
  assert_true(@markov.is_deterministic(@markov.copy(4)), msg="Δ 確定")
  assert_true(@markov.is_deterministic(@markov.discard(4)), msg="! 確定")
}

///|
test "T-det-3 特徵定理：保 copy ⟺ 確定（樣本族雙向驗證）" {
  let samples : Array[@markov.Kernel] = [
    @markov.Kernel::det([0, 1, 1], cod=2),
    @markov.Kernel::det([2, 2, 0, 1], cod=3),
    @markov.random_kernel(3, 3, 61),
    @markov.random_kernel(2, 4, 62),
    @markov.idn(3),
    @markov.copy(2),
    @markov.discard(3),
    @markov.tensor(
      @markov.Kernel::det([1, 0], cod=2),
      @markov.Kernel::det([0, 1], cod=2),
    ),
    @markov.compose(
      @markov.Kernel::det([1, 0], cod=2),
      @markov.random_kernel(3, 2, 63),
    ),
  ]
  for f in samples {
    let preserves = @markov.preserves_copy(f)
    let deterministic = @markov.is_deterministic(f)
    assert_true(
      preserves == deterministic,
      msg="T-det-3 失敗：preserves=\{preserves} det=\{deterministic}",
    )
  }
}

///|
test "T-det-3 回歸：含 NaN 之行不得判為確定" {
  let f = @markov.Kernel::flat(rows=1, cols=2, [1.0, 0.0 / 0.0])
  assert_false(@markov.is_deterministic(f))
}
