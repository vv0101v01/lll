// 預訓練暫停閘（第四輪內部整頓）：T-lm-pause-1..2

///|
test "T-lm-pause-1 預訓練閘：暫停中、不放行、理由非空" {
  assert_true(@lm.pretrain_paused(), msg="預訓練應為暫停")
  assert_false(@lm.pretrain_should_start(), msg="runner 不得放行")
  assert_true(
    @lm.pretrain_pause_reason().length() > 0,
    msg="暫停須附理由",
  )
}

///|
test "T-lm-pause-2 凍結狀態路線仍可用：解碼入口不受暫停影響" {
  // 暫停只作用於「訓練 runner」；既有狀態與解碼 API 保留且可調用。
  assert_false(@lm.pretrain_should_start(), msg="訓練不放行")
  let entry = @lm.pretrain_alternative_entry()
  assert_true(entry.length() > 0, msg="替代入口須非空")
  assert_true(
    @lm.pretrain_pause_reason().contains("NTF"),
    msg="暫停理由須指向 NTF 路線",
  )
}
