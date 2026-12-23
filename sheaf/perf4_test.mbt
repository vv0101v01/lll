// 底層三語法（BSR / 髒標記 / zero-copy）與 eDSL 冒煙

///|
fn sparse4() -> Array[Double] {
  // 4×4、bs=2：僅塊 (0,0) 與 (1,1) 非零（塊對角）
  let full = Array::make(16, 0.0)
  // 塊 (0,0)
  full[0] = 1.0
  full[1] = 2.0
  full[4] = 3.0
  full[5] = 4.0
  // 塊 (1,1)
  full[10] = 5.0
  full[11] = 6.0
  full[14] = 7.0
  full[15] = 8.0
  full
}

///|
test "T4-pf-1 BSR matvec = 稠密；存儲省空間" {
  let full = sparse4()
  let x = [1.0, -2.0, 0.5, 3.0]
  close4(@sheaf.bsr_residual(full, 4, 2, x), 0.0, 1.0e-12)
  assert_true(@sheaf.bsr_saves_storage(full, 4, 2), msg="存儲 < 稠密")
}

///|
fn dag3() -> (Array[Array[Int32]], Array[Array[Double]], Array[Double]) {
  // 0→1→2 鏈（節點編號即拓撲序）
  let dag = [[], [0], [1]]
  let w = [[0.0], [2.0], [3.0]]
  let bias = [1.0, 0.5, -1.0]
  (dag, w, bias)
}

///|
test "T4-pf-2 髒擴散：增量 = 全量；髒集合 = 影響域閉包" {
  let (dag, w, bias) = dag3()
  let value = [1.0, 2.5, 6.5] // 一致初值：v1=0.5+2·1=2.5、v2=−1+3·2.5=6.5
  close4(
    @sheaf.dirty_equivalence_residual(dag, w, bias, value, 0, 4.0),
    0.0,
    1.0e-12,
  )
  close4(@sheaf.dirty_closure_residual(dag, 0), 0.0, 1.0e-12)
}

///|
test "T4-pf-3 zero-copy 視圖：切片、複合、別名" {
  let base = [10.0, 20.0, 30.0, 40.0, 50.0]
  let v = @sheaf.ZView(base, off=1, len=3) // [20,30,40]
  close4(@sheaf.zview_readslice_residual(v), 0.0, 1.0e-12)
  close4(@sheaf.zview_compose_residual(v, 1, 2), 0.0, 1.0e-12)
  assert_true(
    @sheaf.zview_alias_witness(v, 0, 99.0),
    msg="底層變更即時可見",
  )
  close4(@sheaf.zview_get(v, 0), 99.0, 1.0e-12)
}

///|
test "T4-DSL1 eDSL 21 種全可調用" {
  // 高階 14
  let v = [1.0, 2.0, 3.0, 0.0]
  let _r = @sheaf.e_restrict(v, 0b1111, 0b0111)
  let site = @sheaf.subset_coverage(3)
  assert_true(@sheaf.e_site(site), msg="e_site")
  assert_true(
    @sheaf.e_descent([1.0, 2.0, 3.0, 0.0], 0b0111, [0.0, 2.0, 3.0, 4.0], 0b1110),
    msg="e_descent",
  )
  let _g = @sheaf.e_germ(v, 0b1111, 0b0111)
  let _s = @sheaf.e_sheafify(1.0, 0b111, 0b011, 3)
  let _p = @sheaf.e_pullback([1.0, 2.0, 0.0, 0.0], 0b0111, 0b0011, 0b0001)
  let _pf = @sheaf.e_pushforward(v, 0b0111, 0b1111, 0b0111)
  let alpha = [1.0, 1.0, 1.0]
  let gamma = @sheaf.compatible_gamma(alpha, alpha)
  let cell = @sheaf.CellSheaf(alpha~, beta=alpha, gamma~)
  let _c = @sheaf.e_cellular(cell)
  let _l = @sheaf.e_laplacian(cell, [1.0, 0.5, -1.0])
  let _h = @sheaf.e_cech([0b001, 0b010, 0b100], 3)
  assert_true(@sheaf.e_vorobev([0b011, 0b110]), msg="e_vorobev 樹")
  let _ci = @sheaf.e_ci(
    [@markov.Kernel(rows=1, cols=4, fn(_, _) { 0.25 })],
    [0b011],
    3,
    20,
  )
  let _margs = [
    @markov.Kernel(rows=1, cols=4, fn(_, _) { 0.25 }),
    @markov.Kernel(rows=1, cols=4, fn(_, _) { 0.25 }),
    @markov.Kernel(rows=1, cols=4, fn(_, _) { 0.25 }),
  ]
  let _q = @markov.Kernel(rows=1, cols=8, fn(_, col) {
    let par = (col & 1) + ((col >> 1) & 1) + ((col >> 2) & 1)
    if par % 2 == 0 {
      0.25
    } else {
      0.0
    }
  })
  let _m = @sheaf.e_maxent(
    @sheaf.ipfp(_margs, [0b011, 0b110, 0b101], 3, 30),
    _q,
    [0b011, 0b110, 0b101],
  )
  let _b = @sheaf.e_behaviour(6)
  // 底層 3
  let full = sparse4()
  let _bsr = @sheaf.e_bsr(full, 4, 2, [1.0, 2.0, 3.0, 4.0])
  let (dag, w, bias) = dag3()
  let _d = @sheaf.e_dirty(dag, w, bias, [1.0, 2.5, 6.5], 0, 2.0)
  let zv = @sheaf.ZView([1.0, 2.0, 3.0, 4.0], off=0, len=3)
  let _z = @sheaf.e_zview(zv, 1, 2)
  // 高階 4 新：弦圖、團樹、超圖、餘層黏合
  let c4 = @sheaf.Graph(n=4, [(0, 1), (1, 2), (2, 3), (3, 0)])
  let (ch, _m) = @sheaf.e_chord(c4)
  assert_true(ch, msg="e_chord 三角化弦")
  let jr = @sheaf.e_jtree(@sheaf.Graph(n=3, [(0, 1), (1, 2), (0, 2)]))
  assert_true(jr == 0.0, msg="e_jtree 殘差 0")
  let hg = @sheaf.Hypergraph(n=4, [0b0111, 0b1110])
  assert_true(@sheaf.e_hyper(hg), msg="e_hyper")
  let pa = @sheaf.Factor(mask=0b011, [1.0, 2.0, 3.0, 4.0])
  let pb = @sheaf.Factor(mask=0b110, [0.5, 1.5, 2.5, 3.5])
  let cg = @sheaf.e_coglue(
    @sheaf.Cosheaf(@sheaf.Hypergraph(n=3, [0b011, 0b110]), [pa, pb]),
  )
  assert_true(cg < 1.0e-9, msg="e_coglue 殘差 0")
  assert_true(@sheaf.edsl4_export() == 22, msg="eDSL 總數 = 22")
}

///|
test "T4-pf-2a 中間節點當外生輸入：增量 = 全量" {
  let (dag, w, bias) = dag3()
  let value = [1.0, 2.5, 6.5]
  // changed=1（有前驅 0）：全量須把 1 視為外生輸入（前驅不再注入），
  // 否則全量會算成 6 而增量為 4，殘差非零。
  close4(
    @sheaf.dirty_equivalence_residual(dag, w, bias, value, 1, 4.0),
    0.0,
    1.0e-12,
  )
  // 結果應為 [1, 4, 11]（dirty_recompute 的 value 須已帶入新值）
  let v1 = [1.0, 4.0, 6.5]
  let out = @sheaf.dirty_recompute(dag, w, bias, v1, 1)
  close4(out[0], 1.0, 1.0e-12)
  close4(out[1], 4.0, 1.0e-12)
  close4(out[2], 11.0, 1.0e-12)
}
