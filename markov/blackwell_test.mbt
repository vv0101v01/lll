// 布萊克威爾序定理（T-bl-1..4）

///|
test "T-bl-1 自反與傳遞性（garbling 複合核驗）" {
  // 自反：g = id 經確定搜尋命中
  let e = @markov.random_kernel(4, 3, 51)
  match @markov.blackwell_le(e, e) {
    Some(g) => check_close(@markov.garbling_residual(e, e, g), 0.0, 1.0e-9)
    None => assert_true(false, msg="自反性")
  }
  // 傳遞性：e1 = g₁₂∘e2（構造），e3 為置換同構 → g₂₃ 經 push
  let e2 = @markov.random_kernel(4, 3, 53)
  let e1 = @markov.compose(@markov.Kernel::det([0, 1, 0], cod=2), e2) // 3→2 確定 garbling
  let e3 = @markov.Kernel::det([2, 0, 3, 1], cod=4) // 置換（隨機同構）
  match (@markov.blackwell_le(e1, e2), @markov.blackwell_le(e2, e3)) {
    (Some(g12), Some(g23)) => {
      check_close(@markov.garbling_residual(e1, e2, g12), 0.0, 1.0e-9)
      check_close(@markov.garbling_residual(e2, e3, g23), 0.0, 1.0e-9)
      // g₁₂∘g₂₃ 即 e1 ≼ e3 之見證
      check_close(
        @markov.garbling_residual(e1, e3, @markov.compose(g12, g23)),
        0.0,
        1.0e-9,
      )
    }
    _ => assert_true(false, msg="傳遞性前提應皆 Some")
  }
}

///|
test "T-bl-2 確定實驗：e1 ⪯ e2 ⟺ fiber(e2) 細化 fiber(e1)" {
  let fine = @markov.Kernel::det([0, 1, 2, 3], cod=4) // 單點纖維
  let coarse = @markov.Kernel::det([0, 0, 1, 1], cod=4)
  assert_true(
    @markov.blackwell_le(coarse, fine) is Some(_),
    msg="細→粗 = 丟資訊",
  )
  assert_true(
    !(@markov.blackwell_le(fine, coarse) is Some(_)),
    msg="粗→細不可能",
  )
  let cf = @markov.fiber_class(coarse)
  let ff = @markov.fiber_class(fine)
  assert_true(@markov.refines(ff, cf), msg="fiber(fine) 細化 fiber(coarse)")
  assert_true(!@markov.refines(cf, ff), msg="反向不細化")
  assert_true(
    @markov.certify_no_garbling(fine, coarse) is Some(_),
    msg="決策問題證偽",
  )
  assert_true(
    @markov.certify_no_garbling(coarse, fine) is None,
    msg="可 garbling 不誤證",
  )
}

///|
test "T-bl-3 有噪 ≼ 無噪（同構推送）；信息不減（證書證偽）" {
  // 無噪 = 置換同構；有噪 = 對稱翻轉噪聲 BSC(0.1) ∘ 無噪
  let clean = @markov.Kernel::det([1, 0], cod=2)
  let noisy = @markov.Kernel(rows=2, cols=2, fn(w, y) {
    if (w + y) % 2 == 0 {
      0.9
    } else {
      0.1
    }
  })
  assert_true(@markov.is_stochastic(noisy), msg="噪聲核列隨機")
  match @markov.blackwell_le(noisy, clean) {
    Some(g) =>
      check_close(@markov.garbling_residual(noisy, clean, g), 0.0, 1.0e-9)
    None => assert_true(false, msg="有噪 ≼ 無噪 應經 push 命中")
  }
  // 信息不減：常數（全噪）實驗無法 garbling 出有區別的實驗
  let det_exp = @markov.Kernel::det([0, 1, 0, 1], cod=4)
  let const_exp = @markov.Kernel(rows=4, cols=2, fn(_, _) { 0.5 })
  assert_true(
    @markov.certify_no_garbling(det_exp, const_exp) is Some(_),
    msg="信息不減證書",
  )
  assert_true(
    !(@markov.blackwell_le(det_exp, const_exp) is Some(_)),
    msg="確無 garbling",
  )
  // 反向：const ⪯ det_exp（常數實驗為最粗）
  assert_true(
    @markov.blackwell_le(const_exp, det_exp) is Some(_),
    msg="const ≼ 任意",
  )
}

///|
test "T-bl-4 非可比對：雙向皆由證書證偽" {
  let e1 = @markov.Kernel::det([0, 1, 1], cod=3) // 纖維 {0},{1,2}
  let e2 = @markov.Kernel::det([0, 0, 1], cod=3) // 纖維 {0,1},{2}
  assert_true(!(@markov.blackwell_le(e1, e2) is Some(_)), msg="e1 ⋭ e2")
  assert_true(!(@markov.blackwell_le(e2, e1) is Some(_)), msg="e2 ⋭ e1")
  assert_true(
    @markov.certify_no_garbling(e1, e2) is Some(_),
    msg="證書：e1 ⋭ e2",
  )
  assert_true(
    @markov.certify_no_garbling(e2, e1) is Some(_),
    msg="證書：e2 ⋭ e1",
  )
}

///|
test "T-bl-5 二擇一：任意實驗對恰有一種憑證，且憑證自洽" {
  let mut garbled = 0
  let mut separated = 0
  for seed in 0..<40 {
    let e2 = @markov.random_kernel(4, 3 + seed % 2, 3 * seed)
    let g = @markov.random_kernel(e2.cols, 3, 3 * seed + 1)
    let noisy = @markov.compose(g, e2)
    let other = @markov.random_kernel(4, 3, 3 * seed + 2)
    // 構造出來的粗化必被找到
    assert_true(@markov.blackwell_le(noisy, e2) is Some(_), msg="seed=\{seed}")
    for e1 in [noisy, other] {
      let found = @markov.blackwell_le(e1, e2) is Some(_)
      let refuted = @markov.certify_no_garbling(e1, e2) is Some(_)
      assert_true(found != refuted, msg="seed=\{seed}")
      if found {
        garbled += 1
      } else {
        separated += 1
      }
    }
  }
  assert_true(garbled >= 40 && separated >= 20)
}

///|
test "T-bl-5 對稱二元通道：BSC(p) ⪯ BSC(q) ⟺ |1−2p| ≤ |1−2q|" {
  let bsc = (p : Double) => {
    @markov.Kernel::flat(rows=2, cols=2, [1.0 - p, p, p, 1.0 - p])
  }
  let grid = [0.0, 0.1, 0.25, 0.4, 0.5, 0.7, 0.95]
  for p in grid {
    for q in grid {
      assert_eq(
        @markov.blackwell_le(bsc(p), bsc(q)) is Some(_),
        (1.0 - 2.0 * p).abs() <= (1.0 - 2.0 * q).abs() + 1.0e-12,
      )
    }
  }
}

///|
test "T-bl 回歸：確定映射空間 4^7 超過舊窮舉上限時仍有確定答案" {
  let e1 = @markov.Kernel::det([0, 1, 2, 3, 0, 1, 2], cod=4)
  let e2 = @markov.random_kernel(7, 7, 2041)
  assert_true(@markov.blackwell_le(e1, e2) is None)
  assert_true(@markov.certify_no_garbling(e1, e2) is Some(_))
  let c = @markov.Kernel(rows=7, cols=4, (_, j) => {
    if j == 0 {
      1.0
    } else {
      0.0
    }
  })
  assert_true(@markov.blackwell_le(c, e2) is Some(_))
}
