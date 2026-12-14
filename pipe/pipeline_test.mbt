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
}
