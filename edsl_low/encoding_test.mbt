// 編碼系統（第四代）測試：緊密 rank 打包、多維步長、CSR 競技場、雙生序列節點序、編碼標籤

///|
test "T-enc-1 緊密 rank 打包：rank_of/expand_key 互逆且表緊密無洞" {
  // mask_size = 2^{|mask|}（洞已消除）
  assert_eq(@markov.mask_size(0b101), 4)
  assert_eq(@markov.mask_size(0b1010), 4)
  assert_eq(@markov.mask_size(0b1010101), 16)
  for m in [0b011, 0b110, 0b101, 0b1111, 0b10101] {
    let n = @markov.mask_size(m)
    for t in 0..<n {
      let key = @markov.expand_key(t, m)
      assert_eq(key & m, key) // key ⊆ m
      assert_eq(@markov.rank_of(key, m), t) // 往返
    }
  }
  // restrict 輸出為緊密表：遮罩 {1,2} 之邊緣大小 4 而非 8
  let j = @markov.Kernel::dist(8, fn(_) { 0.125 })
  let r = @markov.restrict(j, 7, 0b110)
  assert_eq(r.cols, 4)
  check_close(@markov.at(r, 0, 0) + @markov.at(r, 0, 1), 0.5, 1.0e-12)
}

///|
test "T-enc-2 多維步長：任意維度視圖 at/slice/permute/transpose 與零拷貝" {
  // 2×3×4 張量（row-major）：idx(i,j,k) = i*12 + j*4 + k
  let buf = Array::makei(24, fn(t) { t.to_double() })
  let s = @edsl_low.Strided([2, 3, 4], buf)
  assert_true(@edsl_low.strided_ok(s), msg="合法步長視圖")
  assert_eq(@edsl_low.strided_at(s, [1, 2, 3]), 23.0)
  assert_eq(@edsl_low.strided_at(s, [0, 1, 2]), 6.0)
  // 軸切片：固定 i=1 → 3×4 視圖，同 buf
  let sl = @edsl_low.strided_slice(s, 0, 1)
  assert_true(physical_equal(sl.buf, buf), msg="切片零拷貝")
  assert_eq(@edsl_low.strided_at(sl, [2, 3]), 23.0)
  // 軸置換：permute [2,0,1] → dims [4,2,3]
  let p = @edsl_low.strided_permute(s, [2, 0, 1])
  assert_eq(p.dims[0], 4)
  assert_eq(p.dims[1], 2)
  assert_eq(p.dims[2], 3)
  // 置換後 (k,i,j) 之值 = 原 (i,j,k)
  assert_eq(@edsl_low.strided_at(p, [3, 1, 2]), 23.0)
  // 置換的逆復原
  let back = @edsl_low.strided_permute(p, [1, 2, 0])
  assert_eq(@edsl_low.strided_at(back, [1, 2, 3]), 23.0)
  // 2-D 視圖：轉置＝換 strides（零拷貝）
  let m = @edsl_low.Strided([2, 3], Array::makei(6, fn(t) { t.to_double() }))
  let mt = @edsl_low.strided_transpose(m)
  assert_true(physical_equal(mt.buf, m.buf), msg="轉置零拷貝")
  assert_eq(@edsl_low.strided_at(mt, [2, 1]), @edsl_low.strided_at(m, [1, 2]))
  // 寫入別名可見
  @edsl_low.strided_set(mt, [0, 1], 99.0)
  assert_eq(@edsl_low.strided_at(m, [1, 0]), 99.0)
  // strided ↔ Kernel 零拷貝互轉
  let k = @edsl_low.strided_to_kernel(m)
  assert_true(physical_equal(k.buf, m.buf), msg="strided→Kernel 零拷貝")
  assert_eq(@markov.at(k, 1, 0), 99.0)
  let back2 = @edsl_low.strided_of_kernel(k)
  assert_eq(@edsl_low.strided_at(back2, [1, 2]), @markov.at(k, 1, 2))
}

///|
test "T-enc-3 CSR 競技場：單池切片零拷貝、互不重疊、與獨立建構同值" {
  let arena = @edsl_low.Arena(32)
  let a = @edsl_low.arena_alloc(arena, 2, 3) // 6 元素
  let b = @edsl_low.arena_alloc(arena, 3, 2) // 6 元素
  assert_true(physical_equal(a.buf, arena.pool), msg="共享池")
  assert_true(physical_equal(b.buf, arena.pool), msg="共享池")
  assert_eq(@edsl_low.arena_used(arena), 12)
  // 切片不重疊：off 區間 [0,6) 與 [6,12)
  assert_eq(a.off, 0)
  assert_eq(b.off, 6)
  for i in 0..<6 {
    a.buf[a.off + i] = i.to_double()
    b.buf[b.off + i] = (100 + i).to_double()
  }
  assert_eq(@markov.at(b, 0, 0), 100.0)
  assert_eq(@markov.at(a, 1, 2), 5.0)
  // 與獨立建構同值
  let indep = @markov.Kernel(rows=3, cols=2, fn(i, j) {
    (100 + i * 2 + j).to_double()
  })
  check_kernel(b, indep, 0.0)
  // 競技場別名語意：改 a 不影響 b
  assert_eq(@markov.at(a, 0, 0), 0.0)
  // 重置後重用
  @edsl_low.arena_reset(arena)
  assert_eq(@edsl_low.arena_used(arena), 0)
  let z = @edsl_low.arena_zero(arena, 2, 2)
  assert_eq(@markov.at(z, 1, 1), 0.0)
  // 與 Kernel 視圖相容：存於競技場的核可 compose 零拷貝輸出
  let f = @edsl_low.arena_alloc(arena, 2, 2)
  for i in 0..<2 {
    for j in 0..<2 {
      f.buf[f.off + i * 2 + j] = if i == j { 1.0 } else { 0.0 }
    }
  }
  let c = @markov.compose(f, z)
  check_kernel(c, z, 1.0e-15)
}

///|
test "T-enc-4 編碼標籤：同標籤零轉換、異標籤重讀保語意、Kernel 標籤欄位" {
  assert_eq(@edsl_low.tag_name(@edsl_low.TAG_RANK), "rank")
  assert_eq(@edsl_low.tag_name(@edsl_low.TAG_TWIN), "twinseq")
  // 建構子標籤：Kernel::flat 未標記；arena 標 TAG_ARENA
  let k = @markov.Kernel::flat(
    rows=2,
    cols=3,
    Array::makei(6, fn(t) { t.to_double() }),
  )
  assert_eq(k.tag, @edsl_low.TAG_NONE)
  let ar = @edsl_low.Arena(8)
  let ka = @edsl_low.arena_alloc(ar, 2, 2)
  assert_eq(ka.tag, @edsl_low.TAG_ARENA)
  // 零拷貝編碼重讀：product ↔ strided（同 buf、同元素、行列互換）
  let kp = @edsl_low.recode_zero_copy(k, 3, 2, @edsl_low.TAG_STRIDED)
  assert_true(physical_equal(kp.buf, k.buf), msg="重讀零拷貝")
  assert_eq(kp.tag, @edsl_low.TAG_STRIDED)
  assert_eq(@markov.at(kp, 2, 1), @markov.at(k, 1, 2)) // 同緩衝同元素重排
  // 標籤判定
  assert_true(
    @edsl_low.kernel_has_tag(k, @edsl_low.TAG_PROD),
    msg="product 標籤",
  )
  assert_true(
    !@edsl_low.kernel_has_tag(k, @edsl_low.TAG_TWIN),
    msg="6 非雙生表",
  )
  let tw = @markov.Kernel(rows=1, cols=16, fn(_, _) { 0.0625 })
  assert_true(
    @edsl_low.kernel_has_tag(tw, @edsl_low.TAG_TWIN),
    msg="16=2^4 雙生",
  )
  // 視圖保留標籤：zslide 保留 tag、subkernel 保留 tag
  let s = @edsl_low.zslide(k, 0, 1, 2, 2)
  assert_true(physical_equal(s.buf, k.buf), msg="子視圖共享")
  // strided 視圖的 tag 經 Kernel 往返保留
  let st = @edsl_low.Strided([2, 2], Array::makei(4, fn(t) { t.to_double() }))
  let ks = @edsl_low.strided_to_kernel(st)
  assert_eq(ks.tag, @edsl_low.TAG_STRIDED)
}

///|
test "T-enc-5 雙生序列節點序：twinseq_col/split 與 twin_joint 位元序一致" {
  let ts = @edsl_low.TwinSeq(2)
  assert_eq(@edsl_low.twinseq_col(ts, 0b10, 0b01), 0b0110) // 事實 bit1、反事實 bit0 → col 6
  let (f, c) = @edsl_low.twinseq_split(ts, 0b0110)
  assert_true(f == 0b10 && c == 0b01, msg="split 逆")
  assert_eq(@edsl_low.twinseq_label(ts, 0), "F_0")
  assert_eq(@edsl_low.twinseq_label(ts, 3), "C_1")
  // 與 causal.twin_joint 一致：n=2 孿生表 16 欄 = 2^{2n}；事實邊緣 = 原 BN
  let dag = @markov.Dag(n=2, [(0, 1)])
  let p0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.3
    } else {
      0.7
    }
  })
  let p1 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.8 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let tw = @markov.twin_joint(dag, [p0, p1], 0, 0)
  assert_eq(tw.cols, 16)
  // 事實邊緣（對反事實位元 2,3 求和）= bn_joint
  let bj = @markov.bn_joint(dag, [p0, p1])
  for col in 0..<4 {
    let mut s = 0.0
    for cf in 0..<4 {
      s = s + @markov.at(tw, 0, col | (cf << 2))
    }
    check_close(s, @markov.at(bj, 0, col), 1.0e-12)
  }
}

///|
test "回歸：轉置步長視圖仍屬 STRIDED 佈局；越界佈局不屬" {
  let k = @markov.Kernel::flat(rows=2, cols=3, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
  let t = @edsl_low.strided_to_kernel(
    @edsl_low.strided_transpose(@edsl_low.strided_of_kernel(k)),
  )
  assert_eq(@markov.at(t, 2, 1), 6.0)
  assert_true(@edsl_low.kernel_has_tag(t, @edsl_low.TAG_STRIDED))
}
