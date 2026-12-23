// T-hctx-4（P1 同名 test；呼叫 optics/hctx.mbt 檢查）

///|
test "T-hctx-4 跨層快學慢存：快層先到、慢層經快層吸收、結果與步長切法無關" {
  assert_true(@optics.t_hctx_4_check(), msg="T-hctx-4")
}
