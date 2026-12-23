// c-component 分解（Tian–Pearl c-factorization）定理 T-cc-1..4

///|
/// front-door 半馬可夫模型：0=X、1=M、2=Y 觀測；3=U 潛在。
/// 邊：U→X、X→M、M→Y、U→Y。c-component = {X,Y}（共享 U）、{M}。
fn frontdoor_sm() -> @markov.SmModel {
  let dag = @markov.Dag(n=4, [(3, 0), (0, 1), (1, 2), (3, 2)])
  let pu = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.5
    } else {
      0.5
    }
  })
  let px = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.8 } else { 0.2 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let pm = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.9 } else { 0.1 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  // Y | (M, U)：父升序 [1, 3] → row = m + 2u
  let py = @markov.Kernel(rows=4, cols=2, fn(r, v) {
    let m = r % 2
    let u = r / 2
    let p = 0.1 + 0.5 * m.to_double() + 0.3 * u.to_double()
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  @markov.SmModel(dag, cpds=[px, pm, py, pu], observed=3)
}

///|
test "T-cc-1 front-door c-factorization：max_v |P(v) − Π Q_S(v)| ≈ 0" {
  let m = frontdoor_sm()
  // 分量：{X,Y} = 0b101、{M} = 0b010
  assert_eq(@markov.ccomponent_sets(m), [[0, 2], [1]])
  check_close(@markov.c_factorization_residual(m), 0.0, 1.0e-12)
  check_close(@markov.c_factor_normalization_residual(m), 0.0, 1.0e-12)
}

///|
test "T-cc-2 分量分割：union-find 與 BFS 雙向一致；無混淆 → 單點分量" {
  let m = frontdoor_sm()
  assert_true(@markov.ccomponent_partition_witness(m), msg="分割見證")
  let cls = @markov.ccomponents(m)
  assert_eq(cls.length(), 3)
  assert_true(cls[0] == cls[2], msg="X 與 Y 同分量（共享 U）")
  assert_true(cls[1] != cls[0], msg="M 自成一塊")
  // 無混淆：鏈 X0→X1→X2 觀測全節點
  let dag = @markov.Dag(n=3, [(0, 1), (1, 2)])
  let c0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.3
    } else {
      0.7
    }
  })
  let c1 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.8 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let c2 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.4 } else { 0.6 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let m2 = @markov.SmModel(dag, cpds=[c0, c1, c2], observed=3)
  assert_true(
    @markov.ccomponent_singleton_witness(m2),
    msg="無混淆單點分量",
  )
  assert_eq(@markov.ccomponent_sets(m2).length(), 3)
}

///|
test "T-cc-3 無混淆：c-factor 乘積 = BN 鏈式聯合" {
  let dag = @markov.Dag(n=3, [(0, 1), (1, 2), (0, 2)])
  let c0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.3
    } else {
      0.7
    }
  })
  let c1 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.8 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  // X2 | (X0, X1)：row = x0 + 2x1
  let c2 = @markov.Kernel(rows=4, cols=2, fn(r, v) {
    let x0 = r % 2
    let x1 = r / 2
    let p = 0.1 + 0.3 * x0.to_double() + 0.5 * x1.to_double()
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let m = @markov.SmModel(dag, cpds=[c0, c1, c2], observed=3)
  check_close(@markov.c_factor_chain_residual(m), 0.0, 1.0e-12)
  check_close(@markov.c_factorization_residual(m), 0.0, 1.0e-12)
}

///|
test "T-cc-4 歸一：c-factor 乘積為分佈（Σ = 1；逐點非負）" {
  let m = frontdoor_sm()
  check_close(@markov.c_factor_normalization_residual(m), 0.0, 1.0e-12)
  let groups = @markov.ccomponent_sets(m)
  for t in 0..<8 {
    let v = [t & 1, (t >> 1) & 1, t >> 2]
    let p = @markov.c_factor_product(m, groups, v)
    assert_true(p >= -1.0e-15 && p <= 1.0 + 1.0e-12, msg="機率界")
  }
}

///|
test "T-cc-5/6/7 三空間特化：正交分量邊際、對偶配對、商纖維常值" {
  let m = frontdoor_sm()
  // 正交：marginal_S(Π Q) = P(S)
  check_close(@markov.cc_orth_marginal_residual(m), 0.0, 1.0e-12)
  // 對偶：⟨P,(ΠQ)⁻¹⟩ = |supp P|、log 可加
  assert_true(@markov.cc_dual_pairing_witness(m), msg="對偶配對見證")
  // 商：Q_S 沿 V\S 纖維常值
  assert_true(@markov.cc_quotient_factor_witness(m), msg="商纖維常值")
  // 無混淆模型同樣成立
  let dag = @markov.Dag(n=2, [(0, 1)])
  let c0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.4
    } else {
      0.6
    }
  })
  let c1 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.3 } else { 0.7 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let m2 = @markov.SmModel(dag, cpds=[c0, c1], observed=2)
  check_close(@markov.cc_orth_marginal_residual(m2), 0.0, 1.0e-12)
  assert_true(@markov.cc_dual_pairing_witness(m2), msg="無混淆對偶")
  assert_true(@markov.cc_quotient_factor_witness(m2), msg="無混淆商")
}

///|
/// n 個觀測節點的鏈 V_0→V_1→…，每 3 個節點換一個潛在父共享給相鄰兩點。
fn confounded_chain(n : Int32) -> @markov.SmModel {
  let latents = (n - 1) / 3
  let edges = Array::makei(n - 1, i => (i, i + 1))
  for u in 0..<latents {
    edges.push((n + u, 3 * u))
    edges.push((n + u, 3 * u + 1))
  }
  let dag = @markov.Dag(n=n + latents, edges)
  let cpds = Array::makei(dag.n, v => {
    let rows = 1 << dag.par[v].length()
    @markov.random_kernel(rows, 2, 60 + v)
  })
  @markov.SmModel(dag, cpds~, observed=n)
}

///|
test "T-cc-8 因子化求值 = 稠密 do 分佈" {
  let m = confounded_chain(7)
  for group in @markov.ccomponent_sets(m) {
    let mask = group.fold(init=0, (acc, i) => acc | (1 << i))
    for t in 0..<(1 << 7) {
      let dense = @markov.restrict(@markov.sm_do(m, 127 ^ mask, t), 127, mask)
      check_close(
        @markov.c_factor(m, group, Array::makei(7, i => (t >> i) & 1)),
        @markov.at(dense, 0, @markov.rank_of(t & mask, mask)),
        1.0e-13,
      )
    }
  }
}

///|
test "T-cc-1 規模：70 觀測 + 23 潛在節點，P(v) = Π Q_S(v)" {
  let m = confounded_chain(70)
  assert_eq(m.dag.n, 93)
  let groups = @markov.ccomponent_sets(m)
  assert_eq(groups.length(), 70 - 23)
  let everyone = Array::makei(70, i => i)
  for seed in 0..<8 {
    let v = Array::makei(70, i => (i * (seed + 3) + i / 4) % 2)
    let p = @markov.c_factor(m, everyone, v)
    assert_true(p > 0.0)
    let q = @markov.c_factor_product(m, groups, v)
    check_close(q / p, 1.0, 1.0e-11)
  }
}

///|
test "T-cc-2 潛在節點之間的鏈與撞點：只有共用求和的觀測節點同塊" {
  let k = (parents : Int32, seed : Int32) => {
    @markov.random_kernel(1 << parents, 2, seed)
  }
  // u(3) → w(2) → A(0)、u → B(1)：A、B 沒有共同的潛在「父」，但共用 u
  let chain = @markov.SmModel(
    @markov.Dag(n=4, [(3, 2), (2, 0), (3, 1)]),
    cpds=[k(1, 1), k(1, 2), k(1, 3), k(0, 4)],
    observed=2,
  )
  assert_eq(@markov.ccomponent_sets(chain), [[0, 1]])
  assert_true(@markov.cc_shared_latent(chain, 0, 1))
  assert_true(@markov.ccomponent_partition_witness(chain))
  check_close(@markov.c_factorization_residual(chain), 0.0, 1.0e-12)
  // A(0) ← w₁(2) → x(4) ← w₂(3) → B(1)：x 無觀測後代，求和得 1，兩塊分開
  let barren = @markov.SmModel(
    @markov.Dag(n=5, [(2, 0), (2, 4), (3, 1), (3, 4)]),
    cpds=[k(1, 5), k(1, 6), k(0, 7), k(0, 8), k(2, 9)],
    observed=2,
  )
  assert_eq(@markov.ccomponent_sets(barren), [[0], [1]])
  check_close(@markov.c_factorization_residual(barren), 0.0, 1.0e-12)
  // 同一個 x 有了觀測子節點 C(2)，三者即同塊
  let open = @markov.SmModel(
    @markov.Dag(n=6, [(3, 0), (3, 5), (4, 1), (4, 5), (5, 2)]),
    cpds=[k(1, 5), k(1, 6), k(1, 10), k(0, 7), k(0, 8), k(2, 9)],
    observed=3,
  )
  assert_eq(@markov.ccomponent_sets(open), [[0, 1, 2]])
  check_close(@markov.c_factorization_residual(open), 0.0, 1.0e-12)
}
