// T-hctx-5、T-hctx-9（P1 同名 test；呼叫 sheaf/hctx.mbt 檢查）

///|
test "T-hctx-5 靜態形態保義：fn_restrict 洞位=0、BSR matvec≡dense" {
  assert_true(@sheaf.t_hctx_5_check(), msg="T-hctx-5")
}

///|
test "T-hctx-9 上下文黏合與視圖一致性：fn_glue 相容/不相容、2×2 視圖 GetPut/PutGet" {
  assert_true(@sheaf.t_hctx_9_check(), msg="T-hctx-9")
}
