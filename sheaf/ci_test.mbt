// 條件獨立黏合 / 最大熵提升、時間區間行為層

///|
/// 三角環上兩兩獨立的均勻邊緣。
fn uniform_ring() -> Array[@markov.Potential] {
  [(0, 1), (1, 2), (0, 2)].map(e => @sheaf.correlated(e.0, e.1, 0.0))
}

///|
test "T4-ci-1 IPFP：語境邊緣復原，且等於稠密對照" {
  let margs = uniform_ring()
  let p = @sheaf.ipfp(margs, n=3, sweeps=50)
  assert_true(@sheaf.ipfp_marginal_residual(p, margs) < 1.0e-12)
  close4(@markov.max_diff(p.joint(), @markov.uniform(8)), 0.0, 1.0e-12)
  // 帶迴圈且非均勻：環 0—1—2—3，邊緣取自一個已知聯合
  let q = @markov.random_kernel(1, 16, 7)
  let masks = [0b0011, 0b0110, 0b1100, 0b1001]
  let margs = masks.map(m => {
    let k = @markov.restrict(q, 15, m)
    @markov.Potential::of_mask(
      m,
      Array::makei(k.cols, c => @markov.at(k, 0, c)),
    )
  })
  let p = @sheaf.ipfp(margs, n=4, sweeps=400)
  close4(@sheaf.ipfp_marginal_residual(p, margs), 0.0, 1.0e-10)
  // 另以稠密的乘法更新逐格重算，兩者須收斂到同一點
  let dense = Array::make(16, 1.0 / 16.0)
  for _ in 0..<400 {
    for k, m in masks {
      let have = Array::make(4, 0.0)
      for x, w in dense {
        have[@markov.rank_of(x & m, m)] += w
      }
      for x in 0..<16 {
        let cell = @markov.rank_of(x & m, m)
        dense[x] = dense[x] * margs[k].lo[cell] / have[cell]
      }
    }
  }
  let dense = @markov.Kernel::flat(rows=1, cols=16, dense)
  close4(@markov.max_diff(p.joint(), dense), 0.0, 1.0e-10)
}

///|
test "T4-ci-2 有連結樹時一輪即精確：100 節點鏈，端點相關為各段之積" {
  // 語境故意倒序且交錯給出：次序由連結樹決定
  let edges = Array::makei(99, k => (k * 37 + 11) % 99)
  let e = k => if k % 3 == 0 { 0.98 } else { -0.99 }
  let margs = edges.map(k => @sheaf.correlated(k, k + 1, e(k)))
  let p = @sheaf.ipfp(margs, n=100, sweeps=1)
  close4(@sheaf.ipfp_marginal_residual(p, margs), 0.0, 1.0e-12)
  let ends = p.marginal([0, 99])
  let mut want = 1.0
  for k in 0..<99 {
    want = want * e(k)
  }
  close4(ends[0] - ends[1] - ends[2] + ends[3], want, 1.0e-12)
}

///|
test "T4-maxent-1 最大熵：KL(q‖p*) ≥ 0 且 H(q) ≤ H(p*)（奇偶見證）" {
  let masks = [0b011, 0b110, 0b101]
  let p_star = @sheaf.ipfp(uniform_ring(), n=3, sweeps=50).joint()
  // q = 偶校驗聯合：同成對邊緣（uniform）
  let q = @markov.Kernel(rows=1, cols=8, (_, x) => {
    if x.popcnt() % 2 == 0 {
      0.25
    } else {
      0.0
    }
  })
  assert_true(@sheaf.maxent_witness(p_star, q, masks), msg="KL ≥ 0")
  assert_true(@sheaf.maxent_entropy_order(p_star, q), msg="H(q) ≤ H(p*)")
  // 嚴格：H(even) = ln4 < ln8 = H(uniform)
  assert_true(
    @markov.entropy(q) < @markov.entropy(p_star) - 1.0e-6,
    msg="嚴格小（語境性）",
  )
}

///|
test "T4-behav-1 行為層：限制函子性 + 區間黏合" {
  close4(@sheaf.behaviour_functorial_residual(6), 0.0, 1.0e-12)
  // 相容：左[0,1]=(t0,t1)、右[1,3]=(t1,t2,t3) 在 t=1 一致
  let left = [0.0, 1.0, 0.0, 0.0]
  let right = [0.0, 1.0, 2.0, 3.0]
  let (g, ok) = @sheaf.behaviour_glue(left, right, 6)
  assert_true(ok, msg="相容黏合")
  assert_true(@sheaf.fn_eq(g, [0.0, 1.0, 2.0, 3.0]), msg="軌跡復原")
  assert_true(@sheaf.behaviour_compatible(left, right), msg="相容判定")
  // 不相容
  let right2 = [0.0, 9.0, 2.0, 3.0]
  let (_, ok2) = @sheaf.behaviour_glue(left, right2, 6)
  assert_true(!ok2, msg="不相容無黏合")
}
