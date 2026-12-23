// 動態組織範疇與開放動力系統

// —— 動態組織 ——

///|
fn path3_adj() -> Array[Bool] {
  // 0→1→2
  Array::makei(9, fn(t) {
    let i = t / 3
    let j = t % 3
    j == i + 1
  })
}

///|
fn complete4_adj() -> Array[Bool] {
  Array::makei(16, fn(t) { t / 4 != t % 4 })
}

///|
fn complete5_adj() -> Array[Bool] {
  Array::makei(25, fn(t) { t / 5 != t % 5 })
}

///|
test "T5-dynorg-1 恆等嵌入 + 嵌入複合封閉 + 負見證" {
  assert_true(@ops.org_identity_embedding(4), msg="id 為嵌入")
  // 負見證：非單射 → 非嵌入
  let bad_inj : Array[Int32] = [0, 0, 2]
  assert_true(
    !@ops.is_org_embedding(path3_adj(), 3, complete4_adj(), 4, bad_inj),
    msg="非單射證偽",
  )
  // 負見證：保邊失效（f: 0→1 ↦ 0→2，path3 無此邊）→ 非嵌入
  let bad_edge : Array[Int32] = [0, 2, 1]
  assert_true(
    !@ops.is_org_embedding(path3_adj(), 3, path3_adj(), 3, bad_edge),
    msg="破壞邊證偽",
  )
  let a = path3_adj()
  let b = complete4_adj()
  let c = complete5_adj()
  let f : Array[Int32] = [0, 1, 2]
  let g : Array[Int32] = [0, 1, 2, 3]
  close5(
    @ops.org_compose_closure_residual(a, 3, b, 4, c, 5, f, g),
    0.0,
    1.0e-12,
  )
}

///|
test "T5-dynorg-2 輸送涵子性 transport(g∘f) = transport(g)∘transport(f)" {
  let f : Array[Int32] = [0, 1, 2]
  let g : Array[Int32] = [0, 1, 2, 3]
  let s = [1.0, 2.0, 3.0]
  close5(@ops.transport_functorial_residual(f, 4, g, 5, s), 0.0, 1.0e-12)
}

// —— 開放動力系統 / 介面餘代數 ——

///|
fn o1() -> @ops.OpenSys {
  @ops.OpenSys(ns=1, ni=1, no=1, a=[0.5], b=[1.0], c=[1.0], d=[0.0])
}

///|
fn o2() -> @ops.OpenSys {
  @ops.OpenSys(ns=1, ni=1, no=1, a=[0.3], b=[1.0], c=[1.0], d=[0.5])
}

///|
fn o3() -> @ops.OpenSys {
  @ops.OpenSys(ns=1, ni=1, no=1, a=[0.2], b=[1.0], c=[1.0], d=[0.0])
}

///|
test "T5-odsys-1 串聯結合律 (s₁∘s₂)∘s₃ = s₁∘(s₂∘s₃)" {
  close5(@ops.series_associative_residual(o1(), o2(), o3()), 0.0, 1.0e-12)
}

///|
test "T5-odsys-2 恆等介線為串聯單位" {
  close5(@ops.series_unital_residual(o1()), 0.0, 1.0e-12)
  close5(@ops.series_unital_residual(o2()), 0.0, 1.0e-12)
}
