// 因果干預截斷與反事實孿生圖（T-cf-1..4）

///|
/// 混淆模型：Z→X、Z→Y、X→Y（confounder 例）之二元 CPD 三元組。
fn conf_model() -> (@markov.Dag, Array[@markov.Kernel]) {
  let dag = @markov.Dag(n=3, [(0, 2), (0, 1), (1, 2)]) // 0=Z, 1=X, 2=Y
  let pz = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.4
    } else {
      0.6
    }
  })
  // X | Z：Z=0 → P(X=1)=0.2；Z=1 → P(X=1)=0.8
  let px = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.8 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  // Y | (X, Z)，父升序 [0,1] 故 row = z + 2x：P(Y=1) = 0.1 + 0.5x + 0.3z（截斷在 [0,1]）
  let py = @markov.Kernel(rows=4, cols=2, fn(r, v) {
    let z = r % 2
    let x = r / 2
    let p = 0.1 + 0.5 * x.to_double() + 0.3 * z.to_double()
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  (dag, [pz, px, py])
}

///|
test "T-cf-1 截斷 = 圖手術：衰減 CPD 與刪入邊同聯合" {
  let (dag, cpds) = conf_model()
  check_close(@markov.do_truncation_residual(dag, cpds, 1, 1), 0.0, 1.0e-12)
  check_close(@markov.do_truncation_residual(dag, cpds, 1, 0), 0.0, 1.0e-12)
  check_close(@markov.do_truncation_residual(dag, cpds, 0, 1), 0.0, 1.0e-12)
  // 手術圖確實刪除了入邊
  let g2 = @markov.graph_surgery(dag, 1)
  assert_eq(g2.par[1].length(), 0)
  assert_eq(g2.par[2].length(), 2) // Y 之父 (X, Z) 皆保留
}

///|
test "T-cf-2 後門調整：Σ_z P(y|x,z)P(z) = P(y|do(x))（無混淆時 Σ 退化）" {
  let (dag, cpds) = conf_model()
  // do(X=1)：截斷模型上讀 P(Y=1)（全邊緣 Y）
  let jd = @markov.do_truncate(dag, cpds, 1, 1)
  let my = @markov.keep_marg(jd, 1 << 2)
  let p_do = @markov.at(my, 0, 1) // rank 打包：單變數表索引 = 值
  // 後門調整（Z 為合法後門集）
  let adj = @markov.backdoor_adjust(dag, cpds, 1, 1, 2, 1 << 0)
  check_close(adj, p_do, 1.0e-9)
  // 反之不調整（z_mask=0）會有混淆偏差
  let naive = @markov.backdoor_adjust(dag, cpds, 1, 1, 2, 0)
  assert_true((naive - p_do).abs() > 1.0e-3, msg="混淆偏差存在")
  // 無混淆模型：X → Y 單邊
  let dag2 = @markov.Dag(n=2, [(0, 1)])
  let px = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.5
    } else {
      0.5
    }
  })
  let py = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.7 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let adj2 = @markov.backdoor_adjust(dag2, [px, py], 0, 1, 1, 0)
  check_close(adj2, 0.7, 1.0e-12)
}

///|
test "T-cf-3 孿生圖一致：事實邊緣 = 原聯合、反事實邊緣 = 截斷聯合" {
  let (dag, cpds) = conf_model()
  check_close(@markov.twin_consistency_residual(dag, cpds, 0, 0), 0.0, 1.0e-12)
  check_close(
    @markov.twin_consistency_residual(dag, cpds, 1 << 1, 1 << 1),
    0.0,
    1.0e-12,
  )
  check_close(
    @markov.twin_consistency_residual(dag, cpds, 1 << 1, 1 << 1),
    0.0,
    1.0e-12,
  )
  // 孿生聯合本身為分佈
  let tw = @markov.twin_joint(dag, cpds, 1 << 1, 1 << 1)
  assert_true(@markov.is_stochastic(tw), msg="孿生聯合列隨機")
}

///|
test "T-cf-4 反事實查詢：溯因／前推一致（與截斷模型數值對齊）" {
  let (dag, cpds) = conf_model()
  // P(Y'=1 | do(X=1)) 在孿生圖上（無事實證據）必等於截斷模型之 P(Y=1)
  let p_cf = @markov.cf_query(dag, cpds, 1 << 1, 1 << 1, 2, 0, 0)
  let jd = @markov.do_truncate(dag, cpds, 1, 1)
  let my = @markov.keep_marg(jd, 1 << 2)
  check_close(p_cf, @markov.at(my, 0, 1), 1.0e-9)
  // 證據 E = (X=1, Z=0)：反事實 P(Y'=1 | do(X=0), X=1, Z=0)
  // 由孿生聯合條件化求得（比對截斷模型之 P(Y=1 | X=1?…) 結構關係見 THEORY）
  let p_cf2 = @markov.cf_query(
    dag,
    cpds,
    1 << 1,
    0,
    2,
    (1 << 1) | (1 << 0),
    1 << 1,
  )
  assert_true(p_cf2 >= 0.0 && p_cf2 <= 1.0, msg="機率界內")
  // 無混淆例（X→Y）：反事實與觀測條件機率一致（一致性律）
  let dag2 = @markov.Dag(n=2, [(0, 1)])
  let px = @markov.Kernel(rows=1, cols=2, fn(_, _) { 0.5 })
  let py = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.7 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let cf = @markov.cf_query(dag2, [px, py], 1 << 0, 1, 1, 1 << 0, 1)
  check_close(cf, 0.7, 1.0e-9)
}
