// 五類底層引擎（圖重寫、零拷貝視圖、稀疏與增量、數值加速、快取與存算）的跨套件煙霧測試。

///|
fn close_l(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() <= eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

///|
test "L1 計算圖重寫引擎" {
  let f = @markov.random_kernel(2, 2, 901)
  let e = @markov.EComp(@markov.EId(2), @markov.EAtom(f))
  let o = @markov.optimize(e)
  assert_true(
    @markov.expr_size(o) <= @markov.expr_size(e),
    msg="節點數不增",
  )
  close_l(@markov.max_diff(@markov.eval(o), @markov.eval(e)), 0.0, 1.0e-12)
  assert_true(@markov.expr_size(e) == 3, msg="原式節點數為 3")
}

///|
test "L2 zero-copy 視圖（root 與 sheaf）" {
  let k = @markov.random_kernel(3, 4, 902)
  let v = @markov.zrow(k, 1)
  close_l(@markov.zget(v, 0), @markov.at(k, 1, 0), 1.0e-12)
  let sub = @markov.zsub(v, 1, 2, 1)
  close_l(@markov.zget(sub, 0), @markov.at(k, 1, 1), 1.0e-12)
  let v2 = @markov.zrow(k, 0)
  close_l(@markov.zget(v2, 0), @markov.at(k, 0, 0), 1.0e-12)
  @markov.zset(v, 0, 0.5)
  close_l(@markov.at(k, 1, 0), 0.5, 1.0e-12)
  let base = [1.0, 2.0, 3.0, 4.0]
  let sv = @sheaf.ZView(base, off=1, len=3)
  close_l(@sheaf.zview_get(sv, 0), 2.0, 1.0e-12)
  let sv2 = @sheaf.zview_sub(sv, 1, 2)
  close_l(@sheaf.zview_get(sv2, 0), 3.0, 1.0e-12)
}

///|
test "L3 稀疏與增量擴散" {
  let full = Array::make(16, 0.0)
  full[0] = 1.0
  full[5] = 2.0
  full[10] = 3.0
  full[15] = 4.0
  let a = @sheaf.Bsr(full, n=4, block=2)
  let y = @sheaf.bsr_matvec(a, [1.0, 1.0, 1.0, 1.0])
  close_l(y[0], 1.0, 1.0e-12)
  close_l(y[1], 2.0, 1.0e-12)
  let dag = [[], [0], [1]]
  let w = [[0.0], [2.0], [3.0]]
  let bias = [1.0, 0.5, -1.0]
  let fullv = @sheaf.dirty_compute(dag, w, bias)
  close_l(fullv[1], 2.5, 1.0e-12)
  close_l(fullv[2], 6.5, 1.0e-12)
  let inc = @sheaf.dirty_recompute(dag, w, bias, fullv, 0)
  close_l(inc[1], 2.5, 1.0e-12)
  let dom = @sheaf.influence_domain(dag, 0)
  assert_true(
    dom.length() == 3 && dom[0] && dom[1] && dom[2],
    msg="影響域須為後繼閉包",
  )
}

///|
test "L4 數值加速（axpy / 查表 / 半存儲 / 矩陣乘）" {
  let acc = [1.0, 1.0]
  @fep.axpy_into(2.0, [1.0, 2.0], acc)
  assert_eq(acc, [3.0, 5.0])
  let t = @fep.LogTab(lo=0.5, hi=2.0, n=8)
  close_l(@fep.logtab_eval(t, 0.5), @math.ln(0.5), 1.0e-12)
  let full = [1.0, 0.5, 0.5, 2.0]
  let packed = @fep.sypack_pack(full, 2)
  let y = @fep.sypack_matvec(packed, 2, [1.0, 1.0])
  close_l(y[0], 1.5, 1.0e-12)
  let a = Array::makei(4, fn(t) { (t % 3).to_double() })
  let b = Array::makei(4, fn(t) { ((t + 1) % 3).to_double() })
  let naive = @ops.matmul_naive(a, b, 2)
  assert_eq(naive, [0.0, 1.0, 2.0, 4.0])
  close_l(@ops.matmul_tiled(a, b, 2, 1)[3], naive[3], 1.0e-12)
}

///|
test "L5 快取/雙緩衝/SRAM/PIM/融合" {
  let (h, m) = @optics.cl_stats([0.0, 8.0, 16.0, 8.0], 4, 2)
  close_l(h + m, 1.0, 1.0e-12)
  let src = [1.0, 2.0, 3.0, 4.0]
  let out = @optics.dma_stage(src, 1, 3, Array::make(2, 0.0), 2)
  close_l(out[0], 2.0, 1.0e-12)
  close_l(out[2], 4.0, 1.0e-12)
  let b = @optics.DblBuf(3)
  @optics.write_active(b, 0, 5.0)
  close_l(b.front[0], 5.0, 1.0e-12)
  @optics.swap_buf(b)
  assert_true(
    b.front[0] == 0.0 && b.back[0] == 5.0,
    msg="雙緩衝零拷貝切換",
  )
  let seq = [0, 1, 0, 2, 0]
  assert_true(
    @ops.sram_saved_accesses(seq, 3, 1) > 0,
    msg="SRAM 熱點駐留省存取",
  )
  let pinned = @ops.pin_hot(seq, 3, 1)
  assert_true(pinned[0] && !pinned[1] && !pinned[2], msg="熱點為位址 0")
  let parts = @ops.pim_partial_sums([1.0, 2.0, 3.0, 4.0], 2)
  close_l(parts[0] + parts[1], 10.0, 1.0e-12)
  let traffic = @ops.fuse_write_traffic(
    fn(x : Double) { x + 1.0 },
    fn(x : Double) { x * 2.0 },
    [1.0, 2.0],
  )
  assert_true(
    traffic[0] == 4 && traffic[1] == 2,
    msg="融合寫流量 2n → n",
  )
}
