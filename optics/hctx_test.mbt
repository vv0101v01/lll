// T-hctx-4（P1 同名 test；呼叫 optics/hctx.mbt 檢查）

///|
test "T-hctx-4 跨層兩時間尺度奴役：慢軌跡貼 a、快慢分歧、dt/2 嚴格收斂" {
  assert_true(@optics.t_hctx_4_check(), msg="T-hctx-4")
}
