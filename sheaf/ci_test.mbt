// 條件獨立黏合 / 最大熵提升、時間區間行為層

///|
test "T4-ci-1 IPFP：語境邊緣復原" {
  // 三語境 uniform 邊緣（AB、BC、CA）→ 最大熵 = 均勻獨立
  let mu_ab = @markov.mk_kernel(1, 4, fn(_, col) {
    if (col | 0b011) == 0b011 {
      0.25
    } else {
      0.0
    }
  })
  let mu_bc = @markov.mk_kernel(1, 8, fn(_, col) {
    if (col | 0b110) == 0b110 {
      0.25
    } else {
      0.0
    }
  })
  let mu_ca = @markov.mk_kernel(1, 8, fn(_, col) {
    if (col | 0b101) == 0b101 {
      0.25
    } else {
      0.0
    }
  })
  let margs = [mu_ab, mu_bc, mu_ca]
  let masks = [0b011, 0b110, 0b101]
  let p = @sheaf.ipfp(margs, masks, 3, 50)
  assert_true(
    @sheaf.ipfp_marginal_residual(p, margs, masks) < 1.0e-9,
    msg="邊緣復原",
  )
}

///|
test "T4-maxent-1 最大熵：KL(q‖p*) ≥ 0 且 H(q) ≤ H(p*)（奇偶見證）" {
  let mu_ab = @markov.mk_kernel(1, 4, fn(_, col) {
    if (col | 0b011) == 0b011 {
      0.25
    } else {
      0.0
    }
  })
  let mu_bc = @markov.mk_kernel(1, 8, fn(_, col) {
    if (col | 0b110) == 0b110 {
      0.25
    } else {
      0.0
    }
  })
  let mu_ca = @markov.mk_kernel(1, 8, fn(_, col) {
    if (col | 0b101) == 0b101 {
      0.25
    } else {
      0.0
    }
  })
  let margs = [mu_ab, mu_bc, mu_ca]
  let masks = [0b011, 0b110, 0b101]
  let p_star = @sheaf.ipfp(margs, masks, 3, 50)
  // q = 偶校驗聯合：同成對邊緣（uniform）
  let q = @markov.mk_kernel(1, 8, fn(_, col) {
    let par = (col & 1) + ((col >> 1) & 1) + ((col >> 2) & 1)
    if par % 2 == 0 {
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
