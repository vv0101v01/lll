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
  assert_true(@markov.certify_no_garbling(fine, coarse), msg="R-pin 證偽")
  assert_true(
    !@markov.certify_no_garbling(coarse, fine),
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
    @markov.certify_no_garbling(det_exp, const_exp),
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
  assert_true(@markov.certify_no_garbling(e1, e2), msg="證書：e1 ⋭ e2")
  assert_true(@markov.certify_no_garbling(e2, e1), msg="證書：e2 ⋭ e1")
}

///|
test "T-bl 回歸：確定映射空間超過上限時 blackwell_le 回 None（未定），不中止" {
  // |Y1| = 4、|Y2| = 7：4^7 = 16384 > 10000
  let e1 = @markov.Kernel::det([0, 1, 2, 3, 0, 1, 2], cod=4)
  let e2 = @markov.random_kernel(7, 7, 2041) // 嚴格正：非隨機同構
  assert_true(@markov.blackwell_le(e1, e2) is None)
  // 超限時構造類仍可用：常數實驗
  let c = @markov.Kernel(rows=7, cols=4, fn(_, j) {
    if j == 0 {
      1.0
    } else {
      0.0
    }
  })
  assert_true(@markov.blackwell_le(c, e2) is Some(_))
}

///|
test "T-bl-5/6/7 三空間特化：拉回投影序嵌入、決策價值配對、纖維商同構" {
  assert_true(@markov.bl_orth_check(), msg="bl_orth 正交")
  assert_true(@markov.bl_dual_check(), msg="bl_dual 對偶")
  assert_true(@markov.bl_quot_check(), msg="bl_quot 商")
}
