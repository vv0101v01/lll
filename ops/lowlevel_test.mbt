// lowlevel.mbt 的引擎（eng_*）與底層語法（ll_*）轉發契約：只轉發、不改語意。

///|
fn close_l(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() <= eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

///|
test "L1 計算圖重寫引擎" {
  let f = @markov.random_kernel(2, 2, 901)
  let e = @markov.EComp(@markov.EId(2), @markov.EAtom(f))
  let o = @ops.eng_rewrite(e)
  assert_true(
    @ops.eng_expr_size(o) <= @ops.eng_expr_size(e),
    msg="節點數不增",
  )
  close_l(@markov.max_diff(@ops.eng_eval(o), @markov.eval(e)), 0.0, 1.0e-12)
  assert_true(@ops.eng_expr_size(e) == 3, msg="原式節點數為 3")
}

///|
test "L2 zero-copy 視圖（root 與 sheaf）" {
  let k = @markov.random_kernel(3, 4, 902)
  let v = @ops.eng_zrow(k, 1)
  close_l(@ops.eng_zget(v, 0), @markov.at(k, 1, 0), 1.0e-12)
  let sub = @ops.eng_zsub(v, 1, 2, 1)
  close_l(@ops.eng_zget(sub, 0), @markov.at(k, 1, 1), 1.0e-12)
  let v2 = @ops.eng_view(k, 0)
  close_l(@ops.eng_zget(v2, 0), @markov.at(k, 0, 0), 1.0e-12)
  @ops.eng_zset(v, 0, 0.5)
  close_l(@markov.at(k, 1, 0), 0.5, 1.0e-12)
  let base = [1.0, 2.0, 3.0, 4.0]
  let sv = @ops.eng_szview(base, 1, 3)
  close_l(@sheaf.zview_get(sv, 0), 2.0, 1.0e-12)
  let sv2 = @ops.eng_szview_sub(sv, 1, 2)
  close_l(@sheaf.zview_get(sv2, 0), 3.0, 1.0e-12)
}

///|
test "L3 稀疏與增量擴散" {
  let full = Array::make(16, 0.0)
  full[0] = 1.0
  full[5] = 2.0
  full[10] = 3.0
  full[15] = 4.0
  let a = @ops.eng_sparse_from_dense(full, 4, 2)
  let y = @ops.eng_sparse_matvec(a, [1.0, 1.0, 1.0, 1.0])
  close_l(y[0], 1.0, 1.0e-12)
  close_l(y[1], 2.0, 1.0e-12)
  let dag = [[], [0], [1]]
  let w = [[0.0], [2.0], [3.0]]
  let bias = [1.0, 0.5, -1.0]
  let fullv = @ops.eng_incr_full(dag, w, bias)
  close_l(fullv[1], 2.5, 1.0e-12)
  close_l(fullv[2], 6.5, 1.0e-12)
  let inc = @ops.eng_incr_delta(dag, w, bias, fullv, 0)
  close_l(inc[1], 2.5, 1.0e-12)
  let dom = @ops.eng_influence(dag, 0)
  assert_true(
    dom.length() == 3 && dom[0] && dom[1] && dom[2],
    msg="影響域須為後繼閉包",
  )
}

///|
test "L4 數值加速（axpy / 查表 / 半存儲 / 矩陣乘）" {
  @ops.eng_axpy(2.0, [1.0, 2.0], [1.0, 1.0])
  let t = @ops.eng_logtab(0.5, 2.0, 8)
  close_l(@ops.eng_logtab_eval(t, 0.5), @math.ln(0.5), 1.0e-12)
  let full = [1.0, 0.5, 0.5, 2.0]
  let packed = @fep.sypack_pack(full, 2)
  let y = @ops.eng_sypack_matvec(packed, 2, [1.0, 1.0])
  close_l(y[0], 1.5, 1.0e-12)
  let a = Array::makei(4, fn(t) { (t % 3).to_double() })
  let b = Array::makei(4, fn(t) { ((t + 1) % 3).to_double() })
  let naive = @ops.matmul_naive(a, b, 2)
  close_l(@ops.eng_matmul(a, b, 2)[0], naive[0], 1.0e-12)
  close_l(@ops.eng_matmul_tiled(a, b, 2, 1)[3], naive[3], 1.0e-12)
}

///|
test "L5 快取/雙緩衝/SRAM/PIM/融合" {
  let (h, m) = @ops.eng_cl_stats([0.0, 8.0, 16.0, 8.0], 4, 2)
  close_l(h + m, 1.0, 1.0e-12)
  let src = [1.0, 2.0, 3.0, 4.0]
  let out = @ops.eng_dma_stage(src, 1, 3, Array::make(2, 0.0), 2)
  close_l(out[0], 2.0, 1.0e-12)
  close_l(out[2], 4.0, 1.0e-12)
  let b = @ops.eng_mk_dbl_buf(3)
  @ops.eng_write_active(b, 0, 5.0)
  close_l(b.front[0], 5.0, 1.0e-12)
  @ops.eng_swap_buf(b)
  assert_true(
    b.front[0] == 0.0 && b.back[0] == 5.0,
    msg="雙緩衝零拷貝切換",
  )
  let seq = [0, 1, 0, 2, 0]
  assert_true(
    @ops.eng_sram_saved(seq, 3, 1) > 0,
    msg="SRAM 熱點駐留省存取",
  )
  let pinned = @ops.eng_pin_hot(seq, 3, 1)
  assert_true(pinned[0] && !pinned[1] && !pinned[2], msg="熱點為位址 0")
  let parts = @ops.eng_pim_sums([1.0, 2.0, 3.0, 4.0], 2)
  close_l(parts[0] + parts[1], 10.0, 1.0e-12)
  let traffic = @ops.eng_fuse_traffic(
    fn(x : Double) { x + 1.0 },
    fn(x : Double) { x * 2.0 },
    [1.0, 2.0],
  )
  assert_true(
    traffic[0] == 4 && traffic[1] == 2,
    msg="融合寫流量 2n → n",
  )
}

///|
test "L6 ll_* 底層語法封裝（15 項）" {
  let k = @markov.random_kernel(2, 3, 920)
  close_l(@markov.zget(@ops.ll_view(k, 1), 0), @markov.at(k, 1, 0), 1.0e-12)
  let (h, m) = @ops.ll_cl([0.0, 8.0, 16.0], 4, 2)
  close_l(h + m, 1.0, 1.0e-12)
  let d = @ops.ll_dma([1.0, 2.0, 3.0], 0, 2, Array::make(1, 0.0), 1)
  close_l(d[1], 2.0, 1.0e-12)
  let db = @ops.ll_db(2)
  @ops.eng_write_active(db, 0, 1.0)
  @optics.swap_buf(db)
  assert_true(db.front[0] == 0.0 && db.back[0] == 1.0, msg="ll_db 雙緩衝")
  @ops.ll_scratch(1.0, [1.0, 2.0], [0.0, 0.0])
  let t2 = @ops.ll_logtab(@ops.eng_logtab(0.5, 2.0, 8), 0.5)
  close_l(t2, @math.ln(0.5), 1.0e-12)
  let packed = @fep.sypack_pack([1.0, 0.5, 0.5, 2.0], 2)
  close_l(@ops.ll_sypack(packed, 2, [1.0, 1.0])[0], 1.5, 1.0e-12)
  let full = Array::make(16, 0.0)
  full[0] = 1.0
  full[5] = 2.0
  full[10] = 3.0
  full[15] = 4.0
  close_l(@ops.ll_bsr(full, 4, 2, [1.0, 1.0, 1.0, 1.0]), 0.0, 1.0e-12)
  let dag = [[], [0], [1]]
  let w = [[0.0], [2.0], [3.0]]
  let bias = [1.0, 0.5, -1.0]
  let val = [1.0, 2.5, 6.5]
  close_l(@ops.ll_dirty(dag, w, bias, val, 0, 4.0), 0.0, 1.0e-12)
  let sv = @sheaf.zview([1.0, 2.0, 3.0], 0, 3)
  close_l(@ops.ll_zview(sv, 1, 2), 0.0, 1.0e-12)
  assert_true(@ops.ll_sram([0, 1, 0], 2, 1) > 0, msg="ll_sram")
  close_l(
    @ops.ll_fuse(fn(x : Double) { x + 1.0 }, fn(x : Double) { x * 2.0 }, [1.0]),
    0.0,
    1.0e-12,
  )
  let a = Array::makei(4, fn(t) { (t % 2).to_double() })
  let b = Array::makei(4, fn(t) { ((t + 1) % 2).to_double() })
  close_l(@ops.ll_tile(a, b, 2, 2), 0.0, 1.0e-12)
  close_l(@ops.ll_pim([1.0, 2.0, 3.0, 4.0], 2), 0.0, 1.0e-12)
  assert_true(@ops.ll_export() == 15, msg="底層語法總數須為 15")
}
