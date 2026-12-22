///|
/// 由模型分佈反推 S_v 的馬可夫毯：P(S_v | R, 其餘感測器) 依賴哪些變數
/// （位元 0=R、u+1=S_u）。
fn model_blanket(
  l0 : Array[Double],
  l1 : Array[Double],
  n : Int32,
  v : Int32,
) -> Int32 {
  let cond = fn(l : Array[Double], y : Int32) -> Double {
    let y1 = y | (1 << v)
    let y0 = y1 ^ (1 << v)
    l[y1] / (l[y1] + l[y0])
  }
  let mut mb = 0
  for y in 0..<(1 << n) {
    if (cond(l0, y) - cond(l1, y)).abs() > 1.0e-9 {
      mb = mb | 1
    }
    for u in 0..<n {
      if u != v {
        let f = y ^ (1 << u)
        if (cond(l0, y) - cond(l0, f)).abs() > 1.0e-9 ||
          (cond(l1, y) - cond(l1, f)).abs() > 1.0e-9 {
          mb = mb | (1 << (u + 1))
        }
      }
    }
  }
  mb
}

///|
test "world DAG 的毯與模型分佈一致（自由、受害者、改接、鏈、移除）" {
  let n = 4
  // θ：各感測器 a_k ≠ b_k
  let th = Array::make(DIM, 0.0)
  for k in 0..<KMAX {
    th[1 + k] = -2.0 + 0.1 * k.to_double()
    th[9 + k] = 1.0 + 0.2 * k.to_double()
  }
  let cases : Array[Array[Int32]] = [
    [-1, -1, -1, -1], // 全自由
    [-1, -1, 0, -1], // S0→S2
    [-1, -1, 1, -1], // S2 改接 S1
    [-1, -1, 0, 2], // 鏈 S0→S2→S3
  ]
  for es in cases {
    let esrc = Array::makei(KMAX, fn(k) { if k < n { es[k] } else { -1 } })
    let emode = Array::makei(KMAX, fn(k) { if esrc[k] >= 0 { 1 } else { 0 } })
    let (_, l0, l1) = struct_probs(th, esrc, emode, n)
    let dag = @markov.mk_dag(9, world_dag_edges(esrc, n))
    for v in 0..<n {
      let mb = @markov.blanket(dag, v + 1)
      assert_eq(mb, model_blanket(l0, l1, n, v))
    }
  }
}
