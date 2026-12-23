///|
/// ---------------- 範疇4：條件獨立黏合 / 最大熵提升 ----------------
/// 給定相容的語境邊緣 μ_k（各帶自己的變數集）：
///   最大熵提升 p* = argmax H(p) s.t. p 的各語境邊緣 = μ_k。
/// p* 必為吉布斯形式 p ∝ Π_k θ_k(x_k)，故只存 θ_k，不展開 2^n 的聯合表；
/// 迭代比例擬合（IPFP）的每一步 θ_k ← θ_k·μ_k/p_k 所需的邊緣 p_k 由
/// `sum_product` 消去求得，成本只取決於語境族的誘導寬度。
/// 定理：
///   T4-ci-1 IPFP 收斂：終態各語境邊緣 = 給定（殘差 < eps）。
///   T4-ci-2 有連結樹時，依連結樹次序掃一遍即精確：掃到 k 時 p_k 的
///           修正因子恰為 μ_k/μ_{S_k}，S_k 為與父語境的交集。
///   T4-maxent-1 最大熵：對任何同邊緣之 q：KL(q‖p*) ≥ 0（H(q) ≤ H(p*)），
///           等號 ⟺ q = p*（奇偶例：H(even)=ln4 < ln8=H(uniform)）。

///|
/// 吉布斯分佈 p(x) ∝ Π_k θ_k(x_k)，x ∈ {0,1}^n；未出現的變數為均勻。
pub struct Gibbs {
  n : Int32
  theta : Array[@markov.Potential]
}

///|
/// 變數集 `over` 上的邊緣分佈，表按 over 升冪打包。
pub fn Gibbs::marginal(self : Gibbs, over : Array[Int32]) -> Array[Double] {
  let p = @markov.sum_product(self.theta, keep=over).exact()
  let z = p.fold(init=0.0, (a, b) => a + b)
  guard z > 0.0 else { abort("Gibbs: zero mass") }
  p.map(x => x / z)
}

///|
/// 展開成 1×2^n 的聯合表（小規模對照用，n ≤ 16）。
pub fn Gibbs::joint(self : Gibbs) -> @markov.Kernel {
  guard self.n <= 16 else { abort("Gibbs::joint: dense form capped at 16") }
  let p = self.marginal(Array::makei(self.n, v => v))
  @markov.Kernel::flat(rows=1, cols=p.length(), p)
}

///|
/// IPFP：至多 `sweeps` 輪；一輪之內所有邊緣都已吻合（1e-15）即提早結束。
/// 語境依連結樹次序處理（沒有連結樹時依給定次序）。
pub fn ipfp(
  margs : Array[@markov.Potential],
  n~ : Int32,
  sweeps~ : Int32,
) -> Gibbs {
  guard margs.all(m => m.vars.all(v => v >= 0 && v < n)) else {
    abort("ipfp: marginal outside the variable range")
  }
  let theta = margs.map(m => @markov.Potential::tabulate(m.vars, _ => 1.0))
  let g = Gibbs::{ n, theta, }
  let order = match @markov.join_tree(margs.map(m => m.vars)) {
    Some(tree) => tree.map(e => e.0)
    None => Array::makei(margs.length(), k => k)
  }
  for _ in 0..<sweeps {
    let mut moved = 0.0
    for k in order {
      let mu = margs[k]
      let have = g.marginal(mu.vars)
      moved = @markov.max_err(moved, tab_gap(have, mu.lo))
      theta[k] = @markov.Potential(
        mu.vars,
        mu.lo.mapi((i, want) => {
          guard have[i] > 0.0 || want <= 1.0e-12 else {
            abort("ipfp: zero cell with positive target")
          }
          if have[i] > 0.0 {
            theta[k].lo[i] * (want / have[i])
          } else {
            0.0
          }
        }),
      )
    }
    if moved <= 1.0e-15 {
      break
    }
  }
  g
}

///|
/// T4-ci-1 殘差：max_k ‖p|_{C_k} − μ_k‖_max。
pub fn ipfp_marginal_residual(
  p : Gibbs,
  margs : Array[@markov.Potential],
) -> Double {
  margs.fold(init=0.0, (mx, m) => {
    @markov.max_err(mx, tab_gap(p.marginal(m.vars), m.lo))
  })
}

///|
/// T4-maxent-1：最大熵見證——任何同邊緣 q 之 KL(q‖p*) ≥ 0。
/// （p* = ipfp 終態；q 以奇偶聯合例取：同成對邊緣、較低熵。）
pub fn maxent_witness(
  p_star : @markov.Kernel,
  q : @markov.Kernel,
  masks : Array[Int32],
) -> Bool {
  // 邊緣一致才比較
  for k in 0..<masks.length() {
    let a = @markov.collect_marg(p_star, masks[k])
    let b = @markov.collect_marg(q, masks[k])
    for i in 0..<a.length() {
      if !((a[i] - b[i]).abs() <= 1.0e-9) {
        return false // 邊緣不同：不屬本見證
      }
    }
  }
  @markov.kl(q, p_star) >= -1.0e-9
}

///|
/// 熵序：H(q) ≤ H(p*)（同邊緣）。
pub fn maxent_entropy_order(
  p_star : @markov.Kernel,
  q : @markov.Kernel,
) -> Bool {
  @markov.entropy(q) <= @markov.entropy(p_star) + 1.0e-9
}
