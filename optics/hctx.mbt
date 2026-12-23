///|
/// ================================================================
/// T-hctx 層級上下文定理的可執行檢查
/// ---------------------------------------------------------------
/// T-hctx-4 跨層快學慢存
/// ================================================================

///|
/// T-hctx-4：快層先學會資料，慢層經由快層吸收，兩者都到達資料；
/// 且結果只取決於總時間，與步長切法無關。
pub fn t_hctx_4_check() -> Bool {
  let a = [0.7, -0.3, 0.5, 0.9]
  let r = 2
  let start = dt => SlaveSys(a, rank=r, fast=8.0, slow=2.0, prior=1.0, dt~)
  // (1) 時間尺度分離：t = 0.5 時快層誤差遠小於慢層
  let early = slave_run(start(0.01), 50)
  if !(slave_learn_error(early) < 0.5 * slave_store_error(early)) {
    return false
  }
  // (2) 長時間後 f → a、s → Πa；i ≥ r 的模態恆不進儲存
  let late = slave_run(start(0.01), 2000)
  if !(slave_learn_error(late) <= 1.0e-9 && slave_store_error(late) <= 1.0e-9) {
    return false
  }
  for i in r..<4 {
    if late.slow[i] != 0.0 {
      return false
    }
  }
  // (3) 半群性：總時間相同即同一狀態
  let coarse = slave_run(start(0.05), 10)
  for i in 0..<4 {
    if !((coarse.fast[i] - early.fast[i]).abs() <= 1.0e-12 &&
      (coarse.slow[i] - early.slow[i]).abs() <= 1.0e-12) {
      return false
    }
  }
  true
}
