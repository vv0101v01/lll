// T-hctx-1、T-lkri-6（P1 同名 test；呼叫 lm/hctx.mbt 檢查）

///|
test "T-hctx-1 退化保險絲：無槽/零槽權重下 ssm5≡state_step 鎖步、貝氏後驗對拍" {
  assert_true(@lm.t_hctx_1_check(), msg="T-hctx-1")
}

///|
test "T-lkri-6 機制消融承重：ZDD 13 態/ModelActionMask 開關/白名單剔外來/w_loss 開關" {
  assert_true(@lm.t_lkri_6_check(), msg="T-lkri-6")
}
