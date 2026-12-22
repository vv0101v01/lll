// 雙向管線（pipe）的可執行契約：名錄/握手、單跳重鑄、往返、外部出入港。
// 注意：跨接口 recast 以各接口的 marks 約定為準，只有形狀相容的載荷才能跨接口流通
// （如 1×n 分佈可作為 sheaf 截面、任意核可作為 ops 的 TypedOp）。

///|
fn close_pipe(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() <= eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

///|
test "P1 五接口名錄與全網握手" {
  let r = @pipe.roster()
  assert_true(r.length() == 5, msg="名錄須含五個內部接口")
  assert_true(
    r[0] == "markov@cat1" &&
    r[1] == "optics@cat2" &&
    r[2] == "fep@cat3" &&
    r[3] == "sheaf@cat4" &&
    r[4] == "ops@cat5",
    msg="名錄順序/內容錯誤",
  )
  assert_true(
    @pipe.mesh_handshake(),
    msg="五接口 × 六端口握手全通過",
  )
}

///|
test "P2 markov → ops → markov 往返（矩陣表示不變）" {
  let k = @markov.random_kernel(3, 2, 701)
  let env = @markov.iface_release(k)
  let pushed = @pipe.push(env, "ops@cat5")
  assert_true(
    pushed.tag == "ops@cat5",
    msg="推送後 tag 應改為目標接口",
  )
  assert_true(
    pushed.marks[0] == 3 && pushed.marks[1] == 2,
    msg="marks = [inn, out]",
  )
  assert_true(pushed.values.length() == 6, msg="矩陣攤平長度不變")
  let back = @pipe.pull(pushed, "markov@cat1")
  close_pipe(@markov.max_diff(@markov.iface_glue(back), k), 0.0, 1.0e-12)
  // roundtrip：先改掛 ops 再改回 markov
  let rt = @pipe.roundtrip(env, "markov@cat1", "ops@cat5")
  close_pipe(@markov.max_diff(@markov.iface_glue(rt), k), 0.0, 1.0e-12)
}

///|
test "P3 markov 分佈 → sheaf 截面 → markov" {
  // 1×4 分佈可作為遮罩 1、長度 4 的 sheaf 截面
  let d = @markov.mk_kernel(1, 4, fn(_, j) { if j == 1 { 0.7 } else { 0.1 } })
  let env = @markov.iface_release(d)
  let pushed = @pipe.push(env, "sheaf@cat4")
  assert_true(pushed.tag == "sheaf@cat4", msg="tag 改掛")
  assert_true(
    pushed.marks[0] == 1 && pushed.marks[1] == 4,
    msg="marks = [mask, len]",
  )
  let back = @pipe.pull(pushed, "markov@cat1")
  close_pipe(@markov.max_diff(@markov.iface_glue(back), d), 0.0, 1.0e-12)
}

///|
test "P4 外部出入港（external_in / external_out）" {
  let env = @pipe.external_in("external", [1.0, 2.0, 3.0], [3, 1])
  assert_true(env.tag == "external", msg="external_in 打上 external 標籤")
  let (vals, marks) = @pipe.external_out(env)
  assert_true(
    vals.length() == 3 && marks[0] == 3 && marks[1] == 1,
    msg="出港載荷完整",
  )
}

///|
test "P5 環流：單跳與空環" {
  let k = @markov.random_kernel(2, 2, 702)
  let env = @markov.iface_release(k)
  let one = @pipe.circulate(env, ["markov@cat1"])
  close_pipe(@markov.max_diff(@markov.iface_glue(one), k), 0.0, 1.0e-12)
  let none = @pipe.circulate(env, [])
  close_pipe(@markov.max_diff(@markov.iface_glue(none), k), 0.0, 1.0e-12)
  // 跨接口 recast 需要形狀相容（fep 須 values = x + x·y 且 marks=[x,y]）
  // 直接以 fep 格式載荷測試 push；
  let x = 2
  let y = 2
  let vals = Array::makei(x + x * y, fn(t) {
    if t == 0 {
      0.4
    } else if t == 1 {
      0.6
    } else if t == x + 0 || t == x + 3 {
      0.9
    } else {
      0.1
    }
  })
  let envf = @pipe.external_in("external", vals, [x, y])
  let one = @pipe.push(envf, "fep@cat3")
  assert_true(one.tag == "fep@cat3", msg="fep 重鑄成功")
  // 全環流（五接口一圈）對形狀相容載荷成立且零拷貝（同緩衝）
  let full = @pipe.circulate_full(envf)
  assert_true(full.tag == "ops@cat5", msg="全環流終點 ops")
  assert_true(
    physical_equal(full.values, envf.values),
    msg="全環流零拷貝",
  )
}

///|
test "P6 五範疇接口零拷貝：release → glue 共享物理緩衝（T-zc-5）" {
  // cat1：Kernel 往返（含 offset 視圖）
  let k = @markov.random_kernel(3, 4, 901)
  let e1 = @markov.iface_release(k)
  assert_true(physical_equal(e1.values, k.buf), msg="cat1 release 共享")
  assert_true(
    physical_equal(@markov.iface_glue(e1).buf, k.buf),
    msg="cat1 glue 共享",
  )
  assert_true(@markov.zshare(e1), msg="cat1 zshare")
  let s = @markov.zslide(k, 1, 1, 2, 2)
  let es = @markov.iface_release(s)
  let ks = @markov.iface_glue(es)
  assert_eq(ks.off, s.off)
  assert_true(
    (@markov.at(ks, 0, 0) - @markov.at(k, 1, 1)).abs() < 1.0e-15,
    msg="子視圖值正確",
  )
  ks.buf[ks.off] = 0.777
  assert_true(
    (@markov.at(k, 1, 1) - 0.777).abs() < 1.0e-15,
    msg="寫入別名可見",
  )
  // cat2：MonoOptic
  let kg = @markov.random_kernel(2, 3, 902)
  let mono = @optics.mk_mono(2, 3, kg)
  let e2 = @optics.iface_release(mono)
  assert_true(physical_equal(e2.values, kg.buf), msg="optics release 共享")
  let m2 = @optics.iface_glue(e2)
  assert_true(physical_equal(m2.get.buf, kg.buf), msg="optics glue 共享")
  // cat3：VarFree（mu ⧺ o 打包共享）
  let mu = @markov.mk_dist(2, fn(x) { if x == 0 { 0.35 } else { 0.65 } })
  let o = @markov.random_kernel(2, 3, 903)
  let v = @fep.mk_vfe(mu, o)
  assert_true(physical_equal(v.mu.buf, v.o.buf), msg="VarFree 打包共享")
  let e3 = @fep.iface_release(v)
  assert_true(physical_equal(e3.values, v.mu.buf), msg="fep release 共享")
  let v2 = @fep.iface_glue(e3)
  assert_true(physical_equal(v2.mu.buf, e3.values), msg="fep glue 共享")
  // cat4：sheaf 截面視圖
  let base = [1.0, 2.0, 3.0, 4.0]
  let env4 = @pipe.external_in("external", base, [0b111, 4])
  let sec = @sheaf.iface_glue(env4)
  assert_true(physical_equal(sec.0.base, base), msg="sheaf glue 共享")
  let e4 = @sheaf.iface_release(sec.0, sec.1)
  assert_true(physical_equal(e4.values, base), msg="sheaf release 共享")
  // cat5：TypedOp
  let op = @ops.mk_op(2, 3, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
  let e5 = @ops.iface_release(op)
  assert_true(physical_equal(e5.values, op.m.buf), msg="ops release 共享")
  let op2 = @ops.iface_glue(e5)
  assert_true(physical_equal(op2.m.buf, e5.values), msg="ops glue 共享")
  close_pipe(@ops.op_max_diff(op, op2), 0.0, 1.0e-15)
}

///|
test "回歸：optics／ops 出向接口於轉置視圖保值" {
  let k = @markov.mk_flat(2, 3, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
  let t = @markov.strided_to_kernel(
    @markov.strided_transpose(@markov.strided_of_kernel(k)),
  )
  let mono = @optics.iface_glue(@optics.iface_release(@optics.mk_mono(3, 2, t)))
  assert_true(@markov.max_diff(mono.get, t) == 0.0, msg="optics")
  let op = @ops.iface_glue(@ops.iface_release(@ops.mk_op_view(2, 3, t)))
  assert_true(@markov.max_diff(op.m, t) == 0.0, msg="ops")
  // markov 步長封包跨接口：與緊湊核經同一路徑結果一致
  let tight = @markov.mk_flat(3, 2, @markov.contiguous_buf(t))
  for target in ["optics@cat2", "ops@cat5"] {
    let a = @pipe.push(@markov.iface_release(t), target)
    let b = @pipe.push(@markov.iface_release(tight), target)
    assert_eq(a.values, b.values)
    assert_eq(a.marks, b.marks)
  }
}
