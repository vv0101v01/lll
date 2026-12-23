// 動態透鏡 / 開放系統（T2-dy-1..4）

///|
fn dyn_sys(noisy : Bool) -> @optics.DynLens {
  // 狀態 4 = 2×2、觀測 = 第二分量 (s%2)、next 恆等
  let o = if noisy {
    @markov.random_kernel(4, 2, 381)
  } else {
    @markov.Kernel::det([0, 1, 0, 1], cod=2)
  }
  // 合法 put：put((q, r), a′) = (q, a′) —— 保留商坐標、覆寫觀測位
  // 行 r = s*2 + a′：目標 c = (s/2)*2 + a′
  let put = @markov.Kernel(rows=4 * 2, cols=4, fn(r, c) {
    if c == r / 2 / 2 * 2 + r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let step = @markov.Kernel::det([0, 1, 2, 3], cod=4)
  @optics.DynLens(get=o, put~, step~)
}

///|
test "T2-dy-1 動態透鏡三律（確定觀測下合法）" {
  let l = dyn_sys(false)
  check_close2(@optics.dyn_law_getput(l), 0.0, 1.0e-9)
  check_close2(@optics.dyn_law_putget(l), 0.0, 1.0e-9)
  check_close2(@optics.dyn_law_putput(l), 0.0, 1.0e-9)
  // 噪聲觀測破壞 PutGet（obs∘put ≠ π）：put定狀態 0/1，obs 行不全匹配
  let ln = dyn_sys(true)
  assert_true(
    @optics.dyn_law_putget(ln) > 1.0e-3,
    msg="噪聲下 PutGet 一般不成立",
  )
}

///|
test "T2-dy-2/4 雙模擬：不動點與深度軌跡不變量" {
  // 兩系統同構（相同 o/put/step）⇒ 全域雙模擬、軌跡零失配
  let l = dyn_sys(false)
  let g = dyn_sys(false)
  let p = @optics.dyn_bisim(l, g)
  let n = l.x
  let mut diag_ok = true
  for s in 0..<n {
    if p[s * n + s] != 1 {
      diag_ok = false
    }
  }
  assert_true(diag_ok, msg="同構系統：對角雙模擬（自反）")
  check_close2(@optics.dyn_trace_residual(l, g, 3), 0.0, 1.0e-12)
  // 異構系統：軌跡不變量見證雙模擬的必要性
  let g2 = @optics.DynLens(
    get=@markov.Kernel::det([1, 0, 1, 0], cod=2),
    put=l.put,
    step=l.step,
  )
  let p2 = @optics.dyn_bisim(l, g2)
  let mut any = false
  for v in p2 {
    if v == 1 {
      any = true
    }
  }
  // 對角狀態對仍可雙模擬（put 相同），但軌跡比對若配對成立應零失配
  if any {
    check_close2(@optics.dyn_trace_residual(l, g2, 2), 0.0, 1.0e-12)
  }
}

///|
test "T2-dy-3 重新打開：標籤化狀態三律保持" {
  let l = dyn_sys(false)
  check_close2(@optics.dyn_reopen_law_max(l), 0.0, 1.0e-9)
  // 對照：原系統律亦為 0
  check_close2(@optics.dyn_law_max(l), 0.0, 1.0e-9)
}

///|
test "T2-dy-2 回歸：X′ 小於 X 時不得越界" {
  let l = dyn_sys(false)
  let small = @optics.DynLens(
    get=l.o,
    put=l.put,
    step=@markov.Kernel::det([0, 1, 0, 1], cod=2),
  )
  let p = @optics.dyn_bisim(small, small)
  assert_eq(p.length(), 16) // X×X
  for s in 0..<4 {
    assert_eq(p[s * 4 + s], 1)
  }
  check_close2(@optics.dyn_trace_residual(small, small, 3), 0.0, 1.0e-12)
}

///|
test "T2-dy-2 回歸：隨機 put 之支撐各後繼皆須雙模擬（不得只看最大者）" {
  // 狀態 0、1 以 0.6/0.4 到 2、3；2、3 自迴圈；兩系統僅在狀態 3 之觀測不同
  for w in [0.6, 0.5] {
    let put = @markov.Kernel(rows=8, cols=4, fn(r, c) {
      let s = r / 2
      if s >= 2 {
        if c == s {
          1.0
        } else {
          0.0
        }
      } else if c == 2 {
        w
      } else if c == 3 {
        1.0 - w
      } else {
        0.0
      }
    })
    let step = @markov.Kernel::det([0, 1, 2, 3], cod=4)
    let ol = @markov.Kernel::det([0, 0, 0, 0], cod=2)
    let og = @markov.Kernel::det([0, 0, 0, 1], cod=2)
    let l = @optics.DynLens(get=ol, put~, step~)
    let g = @optics.DynLens(get=og, put~, step~)
    let p = @optics.dyn_bisim(l, g)
    assert_eq(p[2 * 4 + 2], 1)
    assert_eq(p[3 * 4 + 3], 0)
    assert_eq(p[0], 0) // (0,0) 之後繼含 3
    let pp = @optics.dyn_bisim(l, l)
    assert_eq(pp[0], 1)
    check_close2(@optics.dyn_trace_residual(l, l, 3), 0.0, 1.0e-12)
  }
}

///|
test "T2-dy-3 回歸：隨機 put 之重新打開保留分佈（PutPut 殘差同原系統）" {
  // obs = 狀態本身；put(s, s) = s，put(s, 1−s) = (w, 1−w)
  for w in [0.6, 0.5] {
    let put = @markov.Kernel(rows=4, cols=2, fn(r, c) {
      let s = r / 2
      let a = r % 2
      if s == a {
        if c == s {
          1.0
        } else {
          0.0
        }
      } else if c == 0 {
        w
      } else {
        1.0 - w
      }
    })
    let l = @optics.DynLens(
      get=@markov.Kernel::det([0, 1], cod=2),
      put~,
      step=@markov.Kernel::det([0, 1], cod=2),
    )
    let pp = @optics.dyn_law_putput(l)
    assert_true(pp > 0.1 && pp < 0.5)
    check_close2(@optics.dyn_reopen_law_max(l), pp, 1.0e-12)
  }
}
