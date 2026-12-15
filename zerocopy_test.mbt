// zero-copy 定理（T-zc-1..3）

///|
test "T-zc-1 視圖別名：經視圖寫入立即可見於原核" {
  let k = @markov.random_kernel(3, 4, 171)
  let v = @markov.view(k, 1)
  @markov.zset(v, 0, 0.123)
  check_close(@markov.at(k, 1, 0), 0.123, 1.0e-15)
  // 子視圖共享
  let sub = @markov.zsub(v, 1, 2, 1)
  @markov.zset(sub, 0, 0.456)
  check_close(@markov.at(k, 1, 1), 0.456, 1.0e-15)
}

///|
test "T-zc-2 compose_into：回傳同一緩衝且等值於 compose" {
  let f = @markov.random_kernel(3, 2, 172)
  let g = @markov.random_kernel(2, 4, 173)
  let out = Array::make(12, 0.0)
  let r = @markov.compose_into(out, g, f)
  assert_true(physical_equal(r, out), msg="回傳同一緩衝（零分配）")
  check_kernel(@markov.mk_flat(3, 4, r), @markov.compose(g, f), 1.0e-12)
  // 就地轉置（f : 3×2 → 6 元）
  let t = Array::make(6, 0.0)
  let rt = @markov.transpose_into(t, f)
  assert_true(physical_equal(rt, t), msg="轉置回傳同一緩衝")
  check_kernel(@markov.mk_flat(2, 3, rt), @markov.transpose(f), 1.0e-12)
}

///|
test "T-zc-3 mk_flat 與列視圖共享底層 Array" {
  let buf = Array::make(6, 0.5)
  let k = @markov.mk_flat(2, 3, buf)
  assert_true(physical_equal(k.buf, buf), msg="mk_flat 不複製緩衝")
  let v = @markov.zrow(k, 0)
  assert_true(physical_equal(v.buf, buf), msg="列視圖共享緩衝")
  @markov.zset(v, 2, 0.999)
  check_close(buf[2], 0.999, 1.0e-15)
}

///|
test "T-zc-4 零成本結構遷移：zcast 重讀、zslide 窗口、zwire 接線" {
  // zcast：2×6 重讀為 3×4
  let k = @markov.random_kernel(2, 6, 175)
  let r = @markov.zcast(k, 3, 4)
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
  let s = @markov.zslide(k, 0, 1, 2, 3)
  assert_true(physical_equal(s.buf, k.buf), msg="子視圖共享")
  check_close(@markov.at(s, 1, 2), @markov.at(k, 1, 3), 0.0)
  // zwire：單一 out 緩衝接線 g∘f
  let f = @markov.random_kernel(3, 2, 176)
  let g = @markov.random_kernel(2, 4, 177)
  let out = Array::make(12, 0.0)
  let w = @markov.zwire(out, g, f)
  assert_true(physical_equal(w.buf, out), msg="接線回傳共享緩衝視圖")
  check_kernel(w, @markov.compose(g, f), 1.0e-12)
  // 遷移後再遷移（zcast∘zslide）零額外分配
  let w2 = @markov.zcast(w, 6, 2)
  assert_true(physical_equal(w2.buf, out), msg="二次遷移仍共享")
}

///|
test "T-zc-6 視圖上運算（zc_sum/zc_max_abs）零配置且與緊湊核相等" {
  let k = @markov.random_kernel(3, 4, 431)
  // 步長視圖 = 子視圖（off、rs 保留外層行寬）
  let s = @markov.zslide(k, 1, 1, 2, 3)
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
  check_close(@markov.zc_sum(s), acc, 1.0e-12)
  check_close(@markov.zc_max_abs(s), mx, 1.0e-12)
  // 視圖與緊湊拷貝同值
  let packed = Array::make(6, 0.0)
  let p = @markov.zc_pack_into(packed, 0, s)
  assert_true(physical_equal(p.buf, packed), msg="pack 進呼叫端緩衝")
  check_close(@markov.zc_sum(p), acc, 1.0e-12)
  assert_eq(p.rows, 2)
  assert_eq(p.cols, 3)
}

///|
test "T-zc-7 步長（off/rs/cs）核上原地矩陣乘 = compose" {
  // 4×4 大核，取 2×2 子視圖（帶 rs=4, cs=1）
  let big = @markov.random_kernel(4, 4, 441)
  let a = @markov.zslide(big, 1, 1, 2, 2) // 2×2, rs=4
  let b = @markov.random_kernel(2, 2, 442)
  let out = Array::make(4, 0.0)
  let r = @markov.zc_matmul_into(out, b, a)
  assert_true(physical_equal(r.buf, out), msg="out 共享")
  check_kernel(r, @markov.compose(b, a), 1.0e-12)
  // 步長視圖當右運算元
  let out2 = Array::make(4, 0.0)
  let r2 = @markov.zc_matmul_into(out2, a, @markov.zslide(big, 0, 2, 2, 2))
  check_kernel(r2, @markov.compose(a, @markov.zslide(big, 0, 2, 2, 2)), 1.0e-12)
  // 原地線性組合
  let x = @markov.random_kernel(2, 2, 443)
  let y = @markov.random_kernel(2, 2, 444)
  let out3 = Array::make(4, 0.0)
  let r3 = @markov.zc_linc_into(out3, 2.0, x, -3.0, y)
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
  let d = @markov.zc_max_diff_into(cell, r, @markov.compose(b, a))
  check_close(d, 0.0, 1.0e-12)
  assert_eq(cell[0], d)
}
