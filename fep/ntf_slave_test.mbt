///|
test "T-ntf-2ts-6 Slave 端到端：學習先完成，儲存後完成" {
  let a = [2.0, 1.0, 0.5, 0.25]
  let at = steps => @fep.Slave(a, rank=2, steps~).run()
  // 一步（t = 0.5）：f 已學會 s 尚未
  let (learn, store, _) = at(1)
  assert_true(learn < 0.2 && store > 1.5, msg="learn=\{learn} store=\{store}")
  let (learn, store, rise) = at(120)
  close3(learn, 0.0, 1.0e-9)
  close3(store, 0.0, 1.0e-9)
  close3(rise, 0.0, 1.0e-12)
}
