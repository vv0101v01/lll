// T-hctx-2、T-hctx-3、T-hctx-6、T-hctx-7、T-hctx-8、T-hctx-10（P1 同名 test；呼叫 fep/hctx.mbt 檢查）

///|
test "T-hctx-2 層級 Blackwell 序：粗化後 E 一致、結合律、行和" {
  assert_true(@fep.t_hctx_2_check(), msg="T-hctx-2")
}

///|
test "T-hctx-3 DPI 充分性缺口：0=Δ0≤Δ1≤Δ2≤Δ3" {
  assert_true(@fep.t_hctx_3_check(), msg="T-hctx-3")
}

///|
test "T-hctx-6 動態形態轉換有界：子集重歸一恆等式、後驗 L1≤2" {
  assert_true(@fep.t_hctx_6_check(), msg="T-hctx-6")
}

///|
test "T-hctx-7 同單位 cert.l1 鏈式可加：三角/非擴張/L1∈[0,2]" {
  assert_true(@fep.t_hctx_7_check(), msg="T-hctx-7")
}

///|
test "T-hctx-8 驚奇門控遲滯：TV=切換次數、切換≤上下穿、帶內不切、遲滯無環" {
  assert_true(@fep.t_hctx_8_check(), msg="T-hctx-8")
}

///|
test "T-hctx-10 VFE/EFE 一致性：G_EFE+(Ve+Vp)≈0、argmin 平手取小、後驗 VFE 嚴格降" {
  assert_true(@fep.t_hctx_10_check(), msg="T-hctx-10")
}
