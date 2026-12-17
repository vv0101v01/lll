///|
test "T-ntf-2ts-6 eDSL 十八：e_ntf_slave 端到端（絕熱界＋Lyapunov）" {
  let a = [2.0, 1.0, 0.5, 0.25]
  let (err, bound, viol) = @fep.e_ntf_slave(a, 2, 50.0, 0.5, 1.0e-3, 3000)
  assert_true(
    err <= bound + 1.0e-12,
    msg="絕熱界須控制役使誤差（err=\{err} bound=\{bound}）",
  )
  close3(viol, 0.0, 1.0e-12)
  // 與直接呼叫低階 API 一致（單一真實來源）
  let st = @markov.slave_run(@markov.slave_init(a, 2, 50.0, 0.5, 1.0e-3), 3000)
  close3(err, @markov.slave_error(st), 1.0e-15)
  close3(bound, @markov.slave_adiabatic_bound(st), 1.0e-15)
}
