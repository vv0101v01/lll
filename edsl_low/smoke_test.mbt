// 五類底層引擎（圖重寫、零拷貝視圖、稀疏與增量、數值加速、快取與存算）的跨套件煙霧測試。

///|
test "L1 計算圖重寫引擎" {
  let f = @markov.random_kernel(2, 2, 901)
  let e = @edsl_low.EComp(@edsl_low.EId(2), @edsl_low.EAtom(f))
  let o = @edsl_low.optimize(e)
  assert_true(
    @edsl_low.expr_size(o) <= @edsl_low.expr_size(e),
    msg="節點數不增",
  )
  check_close(
    @markov.max_diff(@edsl_low.eval(o), @edsl_low.eval(e)),
    0.0,
    1.0e-12,
  )
  assert_true(@edsl_low.expr_size(e) == 3, msg="原式節點數為 3")
}

///|
test "L2 zero-copy 視圖（root 與 sheaf）" {
  let k = @markov.random_kernel(3, 4, 902)
  let v = @edsl_low.zrow(k, 1)
  check_close(@edsl_low.zget(v, 0), @markov.at(k, 1, 0), 1.0e-12)
  let sub = @edsl_low.zsub(v, 1, 2, 1)
  check_close(@edsl_low.zget(sub, 0), @markov.at(k, 1, 1), 1.0e-12)
  let v2 = @edsl_low.zrow(k, 0)
  check_close(@edsl_low.zget(v2, 0), @markov.at(k, 0, 0), 1.0e-12)
  @edsl_low.zset(v, 0, 0.5)
  check_close(@markov.at(k, 1, 0), 0.5, 1.0e-12)
  let base = [1.0, 2.0, 3.0, 4.0]
  let sv = @edsl_low.ZView(base, off=1, len=3)
  check_close(@edsl_low.zget(sv, 0), 2.0, 1.0e-12)
  let sv2 = @edsl_low.zsub(sv, 1, 2, 1)
  check_close(@edsl_low.zget(sv2, 0), 3.0, 1.0e-12)
}

///|
test "L3 稀疏與增量擴散" {
  let full = Array::make(16, 0.0)
  full[0] = 1.0
  full[5] = 2.0
  full[10] = 3.0
  full[15] = 4.0
  let a = @edsl_low.Bsr(full, n=4, block=2)
  let y = @edsl_low.bsr_matvec(a, [1.0, 1.0, 1.0, 1.0])
  check_close(y[0], 1.0, 1.0e-12)
  check_close(y[1], 2.0, 1.0e-12)
  let dag = [[], [0], [1]]
  let w = [[0.0], [2.0], [3.0]]
  let bias = [1.0, 0.5, -1.0]
  let fullv = @edsl_low.dirty_compute(dag, w, bias)
  check_close(fullv[1], 2.5, 1.0e-12)
  check_close(fullv[2], 6.5, 1.0e-12)
  let inc = @edsl_low.dirty_recompute(dag, w, bias, fullv, 0)
  check_close(inc[1], 2.5, 1.0e-12)
  let dom = @edsl_low.influence_domain(dag, 0)
  assert_true(
    dom.length() == 3 && dom[0] && dom[1] && dom[2],
    msg="影響域須為後繼閉包",
  )
}

///|
test "L4 數值加速（axpy / 查表 / 半存儲 / 矩陣乘）" {
  let acc = [1.0, 1.0]
  @edsl_low.axpy_into(2.0, [1.0, 2.0], acc)
  assert_eq(acc, [3.0, 5.0])
  let t = @edsl_low.LogTab(lo=0.5, hi=2.0, n=8)
  check_close(@edsl_low.logtab_eval(t, 0.5), @math.ln(0.5), 1.0e-12)
  let full = [1.0, 0.5, 0.5, 2.0]
  let packed = @edsl_low.sypack_pack(full, 2)
  let y = @edsl_low.sypack_matvec(packed, 2, [1.0, 1.0])
  check_close(y[0], 1.5, 1.0e-12)
  let a = Array::makei(4, fn(t) { (t % 3).to_double() })
  let b = Array::makei(4, fn(t) { ((t + 1) % 3).to_double() })
  let naive = @edsl_low.mat_mul_flat(a, 2, 2, b, 2, 2)
  assert_eq(naive, [0.0, 1.0, 2.0, 4.0])
  check_close(@edsl_low.matmul_tiled(a, b, 2, 1)[3], naive[3], 1.0e-12)
}

///|
test "L5 快取/雙緩衝/SRAM/PIM/融合" {
  let (h, m) = @edsl_low.cl_stats([0.0, 8.0, 16.0, 8.0], 4, 2)
  check_close(h + m, 1.0, 1.0e-12)
  let src = [1.0, 2.0, 3.0, 4.0]
  let out = @edsl_low.dma_stage(src, 1, 3, Array::make(2, 0.0), 2)
  check_close(out[0], 2.0, 1.0e-12)
  check_close(out[2], 4.0, 1.0e-12)
  let b = @edsl_low.DblBuf(3)
  @edsl_low.write_active(b, 0, 5.0)
  check_close(b.front[0], 5.0, 1.0e-12)
  @edsl_low.swap_buf(b)
  assert_true(
    b.front[0].abs() <= 0.0 && (b.back[0] - 5.0).abs() <= 0.0,
    msg="雙緩衝零拷貝切換",
  )
  let seq = [0, 1, 0, 2, 0]
  assert_true(
    @edsl_low.sram_saved_accesses(seq, 3, 1) > 0,
    msg="SRAM 熱點駐留省存取",
  )
  let pinned = @edsl_low.pin_hot(seq, 3, 1)
  assert_true(pinned[0] && !pinned[1] && !pinned[2], msg="熱點為位址 0")
  let parts = @edsl_low.pim_partial_sums([1.0, 2.0, 3.0, 4.0], 2)
  check_close(parts[0] + parts[1], 10.0, 1.0e-12)
  let traffic = @edsl_low.fuse_write_traffic(
    fn(x : Double) { x + 1.0 },
    fn(x : Double) { x * 2.0 },
    [1.0, 2.0],
  )
  assert_true(
    traffic[0] == 4 && traffic[1] == 2,
    msg="融合寫流量 2n → n",
  )
}
