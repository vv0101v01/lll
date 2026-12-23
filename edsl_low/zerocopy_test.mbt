// zero-copy 定理（T-zc-1..3）

///|
test "T-zc-1 視圖別名：經視圖寫入立即可見於原核" {
  let k = @markov.random_kernel(3, 4, 171)
  let v = @edsl_low.zrow(k, 1)
  @edsl_low.zset(v, 0, 0.123)
  check_close(@markov.at(k, 1, 0), 0.123, 1.0e-15)
  // 子視圖共享
  let sub = @edsl_low.zsub(v, 1, 2, 1)
  @edsl_low.zset(sub, 0, 0.456)
  check_close(@markov.at(k, 1, 1), 0.456, 1.0e-15)
}

///|
test "T-zc-2 compose_into：回傳同一緩衝且等值於 compose" {
  let f = @markov.random_kernel(3, 2, 172)
  let g = @markov.random_kernel(2, 4, 173)
  let out = Array::make(12, 0.0)
  let r = @edsl_low.compose_into(out, g, f)
  assert_true(physical_equal(r, out), msg="回傳同一緩衝（零分配）")
  check_kernel(
    @markov.Kernel::flat(rows=3, cols=4, r),
    @markov.compose(g, f),
    1.0e-12,
  )
  // 就地轉置（f : 3×2 → 6 元）
  let t = Array::make(6, 0.0)
  let rt = @edsl_low.transpose_into(t, f)
  assert_true(physical_equal(rt, t), msg="轉置回傳同一緩衝")
  check_kernel(
    @markov.Kernel::flat(rows=2, cols=3, rt),
    @markov.transpose(f),
    1.0e-12,
  )
}

///|
test "T-zc-3 Kernel::flat 與列視圖共享底層 Array" {
  let buf = Array::make(6, 0.5)
  let k = @markov.Kernel::flat(rows=2, cols=3, buf)
  assert_true(physical_equal(k.buf, buf), msg="Kernel::flat 不複製緩衝")
  let v = @edsl_low.zrow(k, 0)
  assert_true(physical_equal(v.buf, buf), msg="列視圖共享緩衝")
  @edsl_low.zset(v, 2, 0.999)
  check_close(buf[2], 0.999, 1.0e-15)
}

///|
test "T-zc-4 零成本結構遷移：zcast 重讀、zslide 窗口、zwire 接線" {
  // zcast：2×6 重讀為 3×4
  let k = @markov.random_kernel(2, 6, 175)
  let r = @edsl_low.zcast(k, 3, 4)
  assert_true(physical_equal(r.buf, k.buf), msg="同緩衝")
  assert_eq(r.rows, 3)
  assert_eq(r.cols, 4)
  // 佈局連續：at(r, i, j) = buf[i*4+j] = at(k, ...) 順序一致
  for i in 0..<3 {
    for j in 0..<4 {
      check_close(@markov.at(r, i, j), k.buf[i * 4 + j], 0.0)
    }
  }
  // zslide：子矩陣視圖（非連續列切片）
  let s = @edsl_low.zslide(k, 0, 1, 2, 3)
  assert_true(physical_equal(s.buf, k.buf), msg="子視圖共享")
  check_close(@markov.at(s, 1, 2), @markov.at(k, 1, 3), 0.0)
  // zwire：單一 out 緩衝接線 g∘f
  let f = @markov.random_kernel(3, 2, 176)
  let g = @markov.random_kernel(2, 4, 177)
  let out = Array::make(12, 0.0)
  let w = @edsl_low.zwire(out, g, f)
  assert_true(physical_equal(w.buf, out), msg="接線回傳共享緩衝視圖")
  check_kernel(w, @markov.compose(g, f), 1.0e-12)
  // 遷移後再遷移（zcast∘zslide）零額外分配
  let w2 = @edsl_low.zcast(w, 6, 2)
  assert_true(physical_equal(w2.buf, out), msg="二次遷移仍共享")
}

///|
test "T-zc-6 視圖上運算（zc_sum/zc_max_abs）零配置且與緊湊核相等" {
  let k = @markov.random_kernel(3, 4, 431)
  // 步長視圖 = 子視圖（off、rs 保留外層行寬）
  let s = @edsl_low.zslide(k, 1, 1, 2, 3)
  let mut acc = 0.0
  let mut mx = 0.0
  for i in 0..<2 {
    for j in 0..<3 {
      let v = @markov.at(k, 1 + i, 1 + j)
      acc = acc + v
      if v.abs() > mx {
        mx = v.abs()
      }
    }
  }
  check_close(@edsl_low.zc_sum(s), acc, 1.0e-12)
  check_close(@edsl_low.zc_max_abs(s), mx, 1.0e-12)
  // 視圖與緊湊拷貝同值
  let packed = Array::make(6, 0.0)
  let p = @edsl_low.zc_pack_into(packed, 0, s)
  assert_true(physical_equal(p.buf, packed), msg="pack 進呼叫端緩衝")
  check_close(@edsl_low.zc_sum(p), acc, 1.0e-12)
  assert_eq(p.rows, 2)
  assert_eq(p.cols, 3)
}

///|
test "T-zc-7 步長（off/rs/cs）核上原地矩陣乘 = compose" {
  // 4×4 大核，取 2×2 子視圖（帶 rs=4, cs=1）
  let big = @markov.random_kernel(4, 4, 441)
  let a = @edsl_low.zslide(big, 1, 1, 2, 2) // 2×2, rs=4
  let b = @markov.random_kernel(2, 2, 442)
  let out = Array::make(4, 0.0)
  let r = @edsl_low.zc_matmul_into(out, b, a)
  assert_true(physical_equal(r.buf, out), msg="out 共享")
  check_kernel(r, @markov.compose(b, a), 1.0e-12)
  // 步長視圖當右運算元
  let out2 = Array::make(4, 0.0)
  let r2 = @edsl_low.zc_matmul_into(out2, a, @edsl_low.zslide(big, 0, 2, 2, 2))
  check_kernel(
    r2,
    @markov.compose(a, @edsl_low.zslide(big, 0, 2, 2, 2)),
    1.0e-12,
  )
  // 原地線性組合
  let x = @markov.random_kernel(2, 2, 443)
  let y = @markov.random_kernel(2, 2, 444)
  let out3 = Array::make(4, 0.0)
  let r3 = @edsl_low.zc_linc_into(out3, 2.0, x, -3.0, y)
  assert_true(physical_equal(r3.buf, out3), msg="linc 共享")
  for i in 0..<2 {
    for j in 0..<2 {
      check_close(
        @markov.at(r3, i, j),
        2.0 * @markov.at(x, i, j) - 3.0 * @markov.at(y, i, j),
        1.0e-15,
      )
    }
  }
  // 單格殘差緩衝
  let cell = Array::make(1, 0.0)
  let d = @edsl_low.zc_max_diff_into(cell, r, @markov.compose(b, a))
  check_close(d, 0.0, 1.0e-12)
  assert_eq(cell[0], d)
}

///|
test "panic T-zc 回歸：compose_into 的 out 與輸入重疊" {
  let f = @markov.random_kernel(2, 2, 451)
  let g = @markov.random_kernel(2, 2, 452)
  // out 即 f 的緩衝：寫 out[0] 後才讀 f[0,0]，結果必錯
  let _ = @edsl_low.compose_into(f.buf, g, f)
}

///|
test "panic T-zc 回歸：zc_matmul_into 的 out 與輸入重疊" {
  let f = @markov.random_kernel(2, 2, 453)
  let g = @markov.random_kernel(2, 2, 454)
  let _ = @edsl_low.zc_matmul_into(g.buf, g, f)
}

///|
test "panic T-zc 回歸：transpose_into 原地轉置方陣" {
  let f = @markov.random_kernel(2, 2, 455)
  let _ = @edsl_low.transpose_into(f.buf, f)
}

///|
test "panic T-zc 回歸：zc_linc_into 讀取落後於寫入" {
  let buf = [1.0, 2.0, 3.0, 4.0]
  // x = buf 的轉置視圖：x[1,0] 讀 buf[1]，但該格已在上一步被覆寫
  let x = @edsl_low.strided_to_kernel(
    @edsl_low.strided_transpose(
      @edsl_low.strided_of_kernel(@markov.Kernel::flat(rows=2, cols=2, buf)),
    ),
  )
  let _ = @edsl_low.zc_linc_into(buf, 1.0, x, 0.0, x)
}

///|
test "panic T-zc 回歸：zc_pack_into 向後搬移蓋掉尚未讀取的元素" {
  let buf = [1.0, 2.0, 3.0, 4.0, 0.0]
  let _ = @edsl_low.zc_pack_into(
    buf,
    1,
    @markov.Kernel::view(rows=2, cols=2, off=0, buf),
  )
}

///|
test "T-zc 回歸：安全的別名仍可原地運算" {
  // 同佈局原地更新（θ ← θ − η·d）
  let pool = [1.0, 2.0, 3.0, 9.0, 9.0]
  let theta = @markov.Kernel::view(rows=1, cols=3, off=0, pool)
  let step = @markov.Kernel::flat(rows=1, cols=3, [0.5, 0.5, 0.5])
  let _ = @edsl_low.zc_linc_into(pool, 1.0, theta, -1.0, step)
  assert_eq(pool, [0.5, 1.5, 2.5, 9.0, 9.0])
  // 向前緊縮：來源在寫入位置之後
  let buf = [0.0, 1.0, 2.0, 3.0, 4.0]
  let _ = @edsl_low.zc_pack_into(
    buf,
    0,
    @markov.Kernel::view(rows=2, cols=2, off=1, buf),
  )
  assert_eq(buf, [1.0, 2.0, 3.0, 4.0, 4.0])
  // 轉置視圖原地「轉置」= 位置不變
  let sq = [1.0, 2.0, 3.0, 4.0]
  let tv = @edsl_low.strided_to_kernel(
    @edsl_low.strided_transpose(
      @edsl_low.strided_of_kernel(@markov.Kernel::flat(rows=2, cols=2, sq)),
    ),
  )
  let _ = @edsl_low.transpose_into(sq, tv)
  assert_eq(sq, [1.0, 2.0, 3.0, 4.0])
  // 同一緩衝中不重疊的區段（輸入在寫入區之後）
  let arena = [0.0, 0.0, 0.0, 0.0, 0.9, 0.1, 0.2, 0.8]
  let h = @markov.Kernel::view(rows=2, cols=2, off=4, arena)
  let r = @edsl_low.zc_matmul_into(arena, h, h)
  check_kernel(r, @markov.compose(h, h), 1.0e-15)
}

///|
test "回歸：零拷貝殘差遇 NaN 須傳播（不得回報 0）" {
  let a = @markov.Kernel::flat(rows=1, cols=2, [0.0 / 0.0, 0.5])
  let b = @markov.Kernel::flat(rows=1, cols=2, [0.5, 0.5])
  assert_true(@edsl_low.zc_max_abs(a).is_nan(), msg="zc_max_abs")
  let cell = [0.0]
  assert_true(
    @edsl_low.zc_max_diff_into(cell, a, b).is_nan(),
    msg="zc_max_diff_into",
  )
}
