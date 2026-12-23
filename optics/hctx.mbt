///|
/// ================================================================
/// T-hctx/T-lkri 可執行定理檢查（P1 落地；源自 PLAN §9.3 區塊）
/// ---------------------------------------------------------------
/// T-hctx-4 跨層兩時間尺度奴役
/// ================================================================

///|
/// T-hctx-4：跨層兩時間尺度奴役
fn t_hctx_4_euler(
  dt : Double,
  steps : Int32,
  a0 : Double,
  as_ : Double,
) -> Double {
  let mut s = 0.0
  for _ in 0..<steps {
    s = s + dt * (-as_ * (s - a0))
  }
  s
}

///|
pub fn t_hctx_4_check() -> Bool {
  let a = [0.7, -0.3, 0.5, 0.9]
  let r = 2
  let af = 8.0
  let as_ = 2.0
  // (1) 追蹤：長時間後前 r 分量 s→a、f→s；i ≥ r 恆 0
  let dt = 0.01
  let mut st = SlaveSys(a, rank=r, fast=af, slow=as_, dt~)
  for _ in 0..<2000 {
    st = slave_step(st)
  }
  for i in 0..<r {
    if (st.slow[i] - a[i]).abs() > 1.0e-9 {
      return false
    }
    if (st.fast[i] - st.slow[i]).abs() > 1.0e-9 {
      return false
    }
  }
  for i in r..<4 {
    if st.slow[i] != 0.0 {
      return false
    }
    if st.fast[i] != 0.0 {
      return false
    }
  }
  // (2) dt 減半偏離降：對照閉式 s(T) = a0·(1 − e^{−as·T})
  let a0 = 0.7
  let t_end = 1.0
  let exact = a0 * (1.0 - @math.exp(-as_ * t_end))
  let e1 = (t_hctx_4_euler(0.05, 20, a0, as_) - exact).abs()
  let e2 = (t_hctx_4_euler(0.025, 40, a0, as_) - exact).abs()
  if !(e2 < e1) {
    return false
  }
  if !(e1 > 1.0e-14) {
    return false
  }
  true
}
