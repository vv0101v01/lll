// 圖重寫定理（T-rw-1..3）

///|
/// 型別導向隨機表達式產生器（可重現：由下標算術決定分支）。
fn gen(i : Int32, o : Int32, depth : Int32, salt : Int32) -> @edsl_low.Expr {
  let c = (salt * 131 + i * 17 + o * 31 + depth * 7) % 6
  if depth <= 0 {
    return @edsl_low.EAtom(@markov.random_kernel(i, o, salt + i * 5 + o * 3))
  }
  if c == 0 && i == o {
    @edsl_low.EId(i)
  } else if c == 1 && o == i * i {
    @edsl_low.EDup(i)
  } else if c == 2 && o == 1 {
    @edsl_low.EDisc(i)
  } else if c == 3 {
    let k = 1 + (salt + i * 3) % (i + o)
    @edsl_low.EComp(
      gen(i, k, depth - 1, salt + 1),
      gen(k, o, depth - 1, salt + 2),
    )
  } else if c == 4 && i >= 2 && o >= 2 {
    let i1 = if i % 2 == 0 { 2 } else { 1 }
    let i2 = i / i1
    let o1 = if o % 2 == 0 { 2 } else { 1 }
    let o2 = o / o1
    @edsl_low.EPar(
      gen(i1, o1, depth - 1, salt + 3),
      gen(i2, o2, depth - 1, salt + 4),
    )
  } else if c == 5 && i >= 2 {
    let o1 = if o % 2 == 0 { 2 } else { 1 }
    let o2 = o / o1
    @edsl_low.EFork(
      gen(i, o1, depth - 1, salt + 5),
      gen(i, o2, depth - 1, salt + 6),
    )
  } else {
    @edsl_low.EAtom(@markov.random_kernel(i, o, salt + i * 5 + o * 3))
  }
}

///|
test "T-rw-1/2 保義性與節點單調（隨機表達式性質測試）" {
  for salt in 0..<40 {
    let e = gen(2, 3, 3, salt)
    let o = @edsl_low.optimize(e)
    check_kernel(@edsl_low.eval(o), @edsl_low.eval(e), 1.0e-9)
    assert_true(
      @edsl_low.expr_size(o) <= @edsl_low.expr_size(e),
      msg="節點數不增（salt=\{salt}：\{@edsl_low.expr_size(e)} → \{@edsl_low.expr_size(o)}）",
    )
  }
}

///|
test "T-rw-2 單位冗餘與原子折疊嚴格下降" {
  let a = @edsl_low.EAtom(@markov.random_kernel(3, 2, 201))
  let b = @edsl_low.EAtom(@markov.random_kernel(2, 4, 202))
  // id 消除 + 右結合 + 原子折疊
  let e = @edsl_low.EComp(
    @edsl_low.EComp(@edsl_low.EId(3), a),
    @edsl_low.EComp(b, @edsl_low.EId(4)),
  )
  let o = @edsl_low.optimize(e)
  assert_true(@edsl_low.expr_size(o) == 1, msg="折疊為單一原子")
  check_kernel(@edsl_low.eval(o), @edsl_low.eval(e), 1.0e-9)
  assert_true(
    @edsl_low.expr_size(o) < @edsl_low.expr_size(e),
    msg="嚴格下降",
  )
}

///|
test "T-rw-4 複製推送與餘單位重寫" {
  // Δ;(f⊗g) → ⟨f,g⟩
  let f = @edsl_low.EAtom(@markov.random_kernel(2, 2, 211))
  let g = @edsl_low.EAtom(@markov.random_kernel(2, 3, 212))
  let e1 = @edsl_low.EComp(@edsl_low.EDup(2), @edsl_low.EPar(f, g))
  let o1 = @edsl_low.optimize(e1)
  match o1 {
    @edsl_low.EFork(_, _) => ()
    _ => assert_true(false, msg="應重寫為 EFork")
  }
  check_kernel(@edsl_low.eval(o1), @edsl_low.eval(e1), 1.0e-9)
  // (!⊗!)∘Δ → !
  let e2 = @edsl_low.EComp(
    @edsl_low.EDup(3),
    @edsl_low.EPar(@edsl_low.EDisc(3), @edsl_low.EDisc(3)),
  )
  let o2 = @edsl_low.optimize(e2)
  match o2 {
    @edsl_low.EDisc(_) => ()
    _ => assert_true(false, msg="應重寫為 EDisc")
  }
  check_kernel(@edsl_low.eval(o2), @edsl_low.eval(e2), 1.0e-9)
  // (id⊗!)∘Δ → id
  let e3 = @edsl_low.EComp(
    @edsl_low.EDup(2),
    @edsl_low.EPar(@edsl_low.EId(2), @edsl_low.EDisc(2)),
  )
  let o3 = @edsl_low.optimize(e3)
  match o3 {
    @edsl_low.EId(_) => ()
    _ => assert_true(false, msg="應重寫為 EId")
  }
  check_kernel(@edsl_low.eval(o3), @edsl_low.eval(e3), 1.0e-9)
}

///|
test "T-rw-5 餘單位吸收：(f⊗g)∘! = !_{dom(f⊗g)}" {
  // f : 2→2, g : 2→3 ⇒ f⊗g : 4→6；!(6) : 6→1；合成結果須為 !_4（4×1 全 1）
  let f = @edsl_low.EAtom(@markov.random_kernel(2, 2, 301))
  let g = @edsl_low.EAtom(@markov.random_kernel(2, 3, 302))
  let e = @edsl_low.EComp(@edsl_low.EPar(f, g), @edsl_low.EDisc(6))
  let (di, do_) = @edsl_low.shape(e)
  assert_true(di == 4 && do_ == 1, msg="原式形狀應為 4→1")
  let o = @edsl_low.optimize(e)
  match o {
    @edsl_low.EDisc(n) =>
      assert_true(
        n == 4,
        msg="吸收後須為 !_4（不可漏算 g 的維度）",
      )
    _ => assert_true(false, msg="應重寫為 EDisc")
  }
  check_kernel(@edsl_low.eval(o), @edsl_low.eval(e), 1.0e-12)
  // 反例：不含 g 維度的舊式實作會產生 !_2（形狀 2→1），max_diff 無法比對
  assert_true(@edsl_low.shape(o).0 == 4, msg="形狀必須為 4→1")
}

///|
/// 右結合正規形：任何 EComp 的左子節點都不是 EComp。
fn is_right_assoc(e : @edsl_low.Expr) -> Bool {
  match e {
    @edsl_low.EComp(@edsl_low.EComp(_, _), _) => false
    @edsl_low.EComp(f, g) | @edsl_low.EPar(f, g) | @edsl_low.EFork(f, g) =>
      is_right_assoc(f) && is_right_assoc(g)
    _ => true
  }
}

///|
test "T-rw-3 回歸：長左結合鏈須化到不動點（不受固定輪數限制）" {
  // 每層是 2→2 的非原子節點 ⟨atom, !⟩，彼此不可融合，只能靠 R2 右結合
  fn leaf(i : Int32) -> @edsl_low.Expr {
    @edsl_low.EFork(
      @edsl_low.EAtom(@markov.random_kernel(2, 2, 400 + i)),
      @edsl_low.EDisc(2),
    )
  }

  let mut e = leaf(0)
  for i in 1..<21 {
    e = @edsl_low.EComp(e, leaf(i))
  }
  let o = @edsl_low.optimize(e)
  assert_true(is_right_assoc(o), msg="須完全右結合")
  assert_eq(@edsl_low.expr_size(o), @edsl_low.expr_size(e))
  check_kernel(@edsl_low.eval(o), @edsl_low.eval(e), 1.0e-9)
}

///|
test "T-rw-2 回歸：右結合鏈中相鄰的原子亦須折疊" {
  let a = @edsl_low.EAtom(@markov.random_kernel(3, 2, 431))
  let b = @edsl_low.EAtom(@markov.random_kernel(2, 2, 432))
  // a;(b;Δ) → (a;b);Δ
  let e = @edsl_low.EComp(a, @edsl_low.EComp(b, @edsl_low.EDup(2)))
  let o = @edsl_low.optimize(e)
  assert_eq(@edsl_low.expr_size(o), 3)
  check_kernel(@edsl_low.eval(o), @edsl_low.eval(e), 1.0e-9)
}

///|
test "T-rw-4/5 回歸：右結合鏈中相鄰的 Δ;(f⊗g)、(p⊗q);! 亦須改寫" {
  let f = @edsl_low.EAtom(@markov.random_kernel(2, 2, 441))
  let g = @edsl_low.EAtom(@markov.random_kernel(2, 3, 442))
  let h = @edsl_low.EFork(
    @edsl_low.EAtom(@markov.random_kernel(6, 2, 443)),
    @edsl_low.EDisc(6),
  )
  // Δ;((f⊗g);h) → ⟨f,g⟩;h
  let e1 = @edsl_low.EComp(
    @edsl_low.EDup(2),
    @edsl_low.EComp(@edsl_low.EPar(f, g), h),
  )
  let o1 = @edsl_low.optimize(e1)
  match o1 {
    @edsl_low.EComp(@edsl_low.EFork(_, _), _) => ()
    _ => assert_true(false, msg="鏈頭 Δ;(f⊗g) 應重寫為 ⟨f,g⟩")
  }
  check_kernel(@edsl_low.eval(o1), @edsl_low.eval(e1), 1.0e-9)
  // (f⊗g);(!;a) → !;a
  let a = @edsl_low.EAtom(@markov.random_kernel(1, 3, 444))
  let e2 = @edsl_low.EComp(
    @edsl_low.EPar(f, g),
    @edsl_low.EComp(@edsl_low.EDisc(6), a),
  )
  let o2 = @edsl_low.optimize(e2)
  match o2 {
    @edsl_low.EComp(@edsl_low.EDisc(n), _) => assert_eq(n, 4)
    _ => assert_true(false, msg="鏈頭 (f⊗g);! 應吸收為 !")
  }
  check_kernel(@edsl_low.eval(o2), @edsl_low.eval(e2), 1.0e-9)
}

///|
test "T-rw-2 回歸：右結合鏈中相鄰的張量亦須融合（R3）" {
  let a = @edsl_low.EAtom(@markov.random_kernel(2, 3, 451))
  let b = @edsl_low.EAtom(@markov.random_kernel(2, 2, 452))
  let c = @edsl_low.EAtom(@markov.random_kernel(3, 2, 453))
  let d = @edsl_low.EAtom(@markov.random_kernel(2, 2, 454))
  let tail = @edsl_low.EDup(4)
  // (a⊗b);((c⊗d);Δ) → ((a;c)⊗(b;d));Δ
  let e = @edsl_low.EComp(
    @edsl_low.EPar(a, b),
    @edsl_low.EComp(@edsl_low.EPar(c, d), tail),
  )
  let o = @edsl_low.optimize(e)
  match o {
    @edsl_low.EComp(
      @edsl_low.EPar(@edsl_low.EAtom(_), @edsl_low.EAtom(_)),
      @edsl_low.EDup(_),
    ) => ()
    _ => assert_true(false, msg="鏈頭兩張量應融合且因子折疊")
  }
  check_kernel(@edsl_low.eval(o), @edsl_low.eval(e), 1.0e-9)
}
