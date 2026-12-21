// 神經張量融合層測試輔助（原屬根層 markov_test.mbt 之共享輔助，隨 NTF 搬入範疇2）

///|
fn check_close(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() <= eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}
