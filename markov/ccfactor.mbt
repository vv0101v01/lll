///|
/// ================================================================
/// c-component 分解（Tian–Pearl c-factorization）
/// ---------------------------------------------------------------
/// 模型：半馬可夫 BN——觀測節點 0..n_obs−1、潛在節點 n_obs..N−1；
/// 共享潛在父即雙向混淆邊。
/// c-component：觀測節點上「共享潛在父」生成之連通分量。
/// 分解定理（Tian–Pearl）：
///   P(v) = Π_{S ∈ cc} Q_S(v),   Q_S(v) := P(v_S | do(V\S = v_{V\S})),
/// 其中 do 之賦值取自 v 本身（Q_S 為 (S, 父分量賦值) 的函數）。
/// 譜系定位（普適定理→三空間特化）：
///   [商空間] c-factor Q_S 是聯合在 S-纖維上之商因子（纖維化投影 π_S）；
///   [正交特化] 不同分量之 Q_S 乘積為直和分解（e-factor 的乘法對偶）；
///   [對偶特化] 由 Q_S 族反演聯合（逐點乘積）；
///   [列生成] 見 `colgen.mbt`：Q_S 視為極射線（extreme ray）之生成元。
/// 定理：
///   T-cc-1 【c-factorization】max_v |P(v) − Π_S Q_S(v)| ≈ 0（front-door 例）。
///   T-cc-2 【分量分割】union-find 連通正確；無混淆 → 分量皆單點。
///   T-cc-3 【鏈式化約】無混淆模型：分解退化為 BN 鏈式法則（精確）。
///   T-cc-4 【歸一】Σ_v Π_S Q_S(v) = 1。
///   T-cc-8 【因子化求值】Q_S(v) = Σ_u Π_{i∈S} P(v_i | pa_i)·Π_{u∈U_S} P(u | pa_u)，
///           U_S = S 的潛在祖先。觀測值全部代入，只需消去潛在變數，故成本取決於
///           潛在圖的寬度而非 |V|；取 S = 全體觀測節點即得 P(v)。

///|
/// 半馬可夫模型：觀測前 n_obs 個節點；cpds 覆蓋全 N 節點。
pub struct SmModel {
  dag : Dag
  cpds : Array[Kernel]
  n_obs : Int32
}

///|
pub fn SmModel::SmModel(
  dag : Dag,
  cpds~ : Array[Kernel],
  observed~ : Int32,
) -> SmModel {
  if cpds.length() != dag.n {
    abort("SmModel: need one CPD per node")
  }
  if observed < 1 || observed > dag.n {
    abort("SmModel: observed must be 1..|V|")
  }
  { dag, cpds, n_obs: observed, }
}

///|
/// 觀測邊際：P(V_obs)（rank 打包，大小 2^{n_obs}）。
pub fn sm_observational(m : SmModel) -> Kernel {
  let obs_mask = (1 << m.n_obs) - 1
  let j = bn_joint(m.dag, m.cpds)
  restrict(j, j.cols - 1, obs_mask)
}

///|
/// do 干預（觀測節點上之遮罩/值）：P(V_obs | do(V_A = a))。
pub fn sm_do(m : SmModel, do_mask : Int32, do_val : Int32) -> Kernel {
  let obs_mask = (1 << m.n_obs) - 1
  let j = bn_do_joint(m.dag, m.cpds, do_mask, do_val)
  restrict(j, j.cols - 1, obs_mask)
}

///|
/// c-component 分量類別（class_of：長 n_obs）。
pub fn ccomponents(m : SmModel) -> Array[Int32] {
  let n = m.n_obs
  let edges = []
  for u in m.n_obs..<m.dag.n {
    // 共享隱變數 u 的可觀測子節點同屬一個分量：依序兩兩相連即可。
    let mut prev = -1
    for v in 0..<n {
      if m.dag.par[v].contains(u) {
        if prev >= 0 {
          edges.push((prev, v))
        }
        prev = v
      }
    }
  }
  equiv_classes(n, edges)
}

///|
/// 由關係 `edges` 在 {0..n-1} 上生成的最小等價關係；類號依首次出現連續編號
/// （union-find，路徑壓縮）。
pub fn equiv_classes(n : Int32, edges : Array[(Int32, Int32)]) -> Array[Int32] {
  let parent = Array::makei(n, fn(i) { i })
  for e in edges {
    guard e.0 >= 0 && e.0 < n && e.1 >= 0 && e.1 < n else {
      abort("equiv_classes: edge out of range")
    }
    parent[uf_find(parent, e.1)] = uf_find(parent, e.0)
  }
  let id = Array::make(n, -1)
  let mut next = 0
  Array::makei(n, fn(i) {
    let r = uf_find(parent, i)
    if id[r] < 0 {
      id[r] = next
      next = next + 1
    }
    id[r]
  })
}

///|
/// 類數：連續編號的類別表之最大類號加一。
pub fn class_count(cls : Array[Int32]) -> Int32 {
  cls.fold(init=0, (k, c) => if c >= k { c + 1 } else { k })
}

///|
fn uf_find(parent : Array[Int32], x : Int32) -> Int32 {
  let mut root = x
  while parent[root] != root {
    root = parent[root]
  }
  let mut cur = x
  while parent[cur] != root {
    let up = parent[cur]
    parent[cur] = root
    cur = up
  }
  root
}

///|
/// c-component 節點族（按分量序號）。
pub fn ccomponent_sets(m : SmModel) -> Array[Array[Int32]] {
  let cls = ccomponents(m)
  let sets = Array::makei(class_count(cls), _ => [])
  for i, c in cls {
    sets[c].push(i)
  }
  sets
}

///|
/// 觀測賦值的位元展開：第 i 位元 → 節點 i。
fn bits(t : Int32, n : Int32) -> Array[Int32] {
  Array::makei(n, i => (t >> i) & 1)
}

///|
/// T-cc-8 c-factor 逐點求值 Q_S(v) = P(v_S | do(V∖S = v_{V∖S}))；
/// `v` 為全部觀測節點的取值。`group` 取全體觀測節點即為觀測機率 P(v)。
pub fn c_factor(m : SmModel, group : Array[Int32], v : Array[Int32]) -> Double {
  guard v.length() == m.n_obs else {
    abort("c_factor: one value per observed node")
  }
  let need = Array::make(m.dag.n, false)
  let stack = group.copy()
  let fs : Array[Potential] = []
  while stack.pop() is Some(i) {
    if need[i] {
      continue
    }
    need[i] = true
    let mut f = cpd_potential(m.dag, m.cpds, i, i, p => p)
    for u in f.vars {
      if u < m.n_obs {
        f = f.fix(u, v[u])
      }
    }
    fs.push(f)
    stack.append(m.dag.par[i].filter(p => p >= m.n_obs))
  }
  let q = sum_product(fs, keep=[])
  guard q.is_exact() else { abort("c_factor: latent width exceeds 20") }
  q.lo[0]
}

///|
/// Π_S Q_S(v)。
pub fn c_factor_product(
  m : SmModel,
  groups : Array[Array[Int32]],
  v : Array[Int32],
) -> Double {
  groups.fold(init=1.0, (p, g) => p * c_factor(m, g, v))
}

///|
/// T-cc-1 殘差：max_v |P(v) − Π_j Q_j(v)|。
pub fn c_factorization_residual(m : SmModel) -> Double {
  let obs_mask = (1 << m.n_obs) - 1
  let p = sm_observational(m)
  let groups = ccomponent_sets(m)
  let mut d = 0.0
  for v in 0..<(1 << m.n_obs) {
    let got = c_factor_product(m, groups, bits(v, m.n_obs))
    let e = (got - at(p, 0, rank_of(v & obs_mask, obs_mask))).abs()
    d = max_err(d, e)
  }
  d
}

///|
/// T-cc-4 殘差：|Σ_v Π_j Q_j(v) − 1|。
pub fn c_factor_normalization_residual(m : SmModel) -> Double {
  let groups = ccomponent_sets(m)
  let mut z = 0.0
  for v in 0..<(1 << m.n_obs) {
    z = z + c_factor_product(m, groups, bits(v, m.n_obs))
  }
  (z - 1.0).abs()
}

///|
/// T-cc-3 見證：無混淆（無潛在父）之模型，c-factor 乘積 = bn 鏈式聯合。
/// 回傳與 bn_joint 之最大差。
pub fn c_factor_chain_residual(m : SmModel) -> Double {
  if m.cpds.length() != m.dag.n || m.n_obs != m.dag.n {
    abort(
      "c_factor_chain_residual: confounder-free full-observed model required",
    )
  }
  for v in 0..<m.dag.n {
    for p in m.dag.par[v] {
      if p >= m.n_obs {
        abort("c_factor_chain_residual: latent parent present")
      }
    }
  }
  let j = bn_joint(m.dag, m.cpds)
  let groups = ccomponent_sets(m)
  let mut d = 0.0
  for v in 0..<(1 << m.n_obs) {
    let got = c_factor_product(m, groups, bits(v, m.n_obs))
    let e = (got - at(j, 0, rank_of(v, (1 << m.n_obs) - 1))).abs()
    d = max_err(d, e)
  }
  d
}

///|
/// 兩觀測節點是否共享潛在父（雙向邊）。
pub fn cc_shared_latent(m : SmModel, x : Int32, y : Int32) -> Bool {
  m.dag.par[x].any(u => u >= m.n_obs && m.dag.par[y].contains(u))
}

///|
/// T-cc-2 見證：分量分割與逐點 BFS 之雙向包含一致。
pub fn ccomponent_partition_witness(m : SmModel) -> Bool {
  let cls = ccomponents(m)
  let n = m.n_obs
  // 獨立 BFS 求連通（共享潛在父之觀測圖）
  let reach = Array::make(n, 0)
  for s in 0..<n {
    let frontier = Array::make(0, 0)
    frontier.push(s)
    let seen = Array::make(n, false)
    seen[s] = true
    let mut mask = 1 << s
    let mut h = 0
    while h < frontier.length() {
      let x = frontier[h]
      h = h + 1
      for y in 0..<n {
        if !seen[y] {
          if cc_shared_latent(m, x, y) {
            seen[y] = true
            frontier.push(y)
            mask = mask | (1 << y)
          }
        }
      }
    }
    reach[s] = mask
  }
  // 類別相同 ⟺ 互相可達
  for i in 0..<n {
    for j in 0..<n {
      let same_class = cls[i] == cls[j]
      let same_reach = ((reach[i] >> j) & 1) == 1
      if same_class != same_reach {
        return false
      }
    }
  }
  true
}

///|
/// T-cc-2 見證 b：無混淆模型之分量數 = n_obs（各節點自成一塊）。
pub fn ccomponent_singleton_witness(m : SmModel) -> Bool {
  if m.cpds.length() != m.dag.n || m.n_obs != m.dag.n {
    return false
  }
  for v in 0..<m.dag.n {
    for p in m.dag.par[v] {
      if p >= m.n_obs {
        return false
      }
    }
  }
  ccomponent_sets(m).length() == m.dag.n
}

///|
/// ===== c-factorization 的三空間特化（普適定理：分解 P = Π_S Q_S） =====
/// [正交空間] 分量邊際直和：由乘積 Π Q_S 對分量遮罩 S 取邊緣 = P(S)。
/// [對偶空間] 對偶配對：⟨P, (Π Q_S)⁻¹⟩ = Σ_v P(v)/ΠQ(v) = |supp P|；
///            支撐上 log 可加：Σ_S ln Q_S(v) = ln P(v)。
/// [商空間]   Q_S 是「V\S → Δ(S)」之纖維族（核）：對每個纖維（V\S 之賦值）
///            Q_S(· | v_{V\S}) 為 S 上的分佈（Σ_{v_S} = 1）——即
///            c-factor 為商對象「纖維 → 分佈」之態射。
/// 定理：
///   T-cc-5 【正交特化】∀S: marginal_S(Π Q) = P(S)（殘差 0）。
///   T-cc-6 【對偶特化】配對拾取支撐 + log 可加。
///   T-cc-7 【商特化】∀ 纖維 t: Σ_{v_S} Q_S(v_S | t) = 1（纖維分佈歸一）。

///|
/// T-cc-5 正交特化殘差：對每個分量 S，marginal_S(Π Q_S) 與 P(S) 之最大差。
pub fn cc_orth_marginal_residual(m : SmModel) -> Double {
  let obs_mask = (1 << m.n_obs) - 1
  let p = sm_observational(m)
  let groups = ccomponent_sets(m)
  let mut d = 0.0
  for g in groups {
    let s_mask = g.fold(init=0, (acc, i) => acc | (1 << i))
    let sz = mask_size(s_mask)
    let got = Array::make(sz, 0.0)
    for v in 0..<(1 << m.n_obs) {
      let pv = c_factor_product(m, groups, bits(v, m.n_obs))
      let key = rank_of(v & s_mask, s_mask)
      got[key] = got[key] + pv
    }
    let pm = restrict(p, obs_mask, s_mask)
    for t in 0..<sz {
      let e = (got[t] - at(pm, 0, t)).abs()
      d = max_err(d, e)
    }
  }
  d
}

///|
/// T-cc-6 對偶特化見證：⟨P, (Π Q)⁻¹⟩ = |supp P| 且 log 可加（支撐上）。
pub fn cc_dual_pairing_witness(m : SmModel) -> Bool {
  let obs_mask = (1 << m.n_obs) - 1
  let p = sm_observational(m)
  let groups = ccomponent_sets(m)
  let mut pairing = 0.0
  let mut supp = 0
  let mut max_log = 0.0
  for v in 0..<(1 << m.n_obs) {
    let pv = at(p, 0, rank_of(v & obs_mask, obs_mask))
    let q = c_factor_product(m, groups, bits(v, m.n_obs))
    if pv > 1.0e-12 {
      if !(q > 1.0e-12) {
        return false
      }
      supp = supp + 1
      pairing = pairing + pv / q
      let mut lsum = 0.0
      for g in groups {
        lsum = lsum + @math.ln(c_factor(m, g, bits(v, m.n_obs)))
      }
      let e = (lsum - @math.ln(pv)).abs()
      max_log = max_err(max_log, e)
    }
  }
  (pairing - supp.to_double()).abs() <= 1.0e-9 && max_log <= 1.0e-9
}

///|
/// T-cc-7 商特化見證：c-factor Q_S 為「V\S → Δ(S)」纖維族：
/// 對每個纖維 t（V\S 之賦值）Σ_{v_S} Q_S(v_S | t) = 1。
pub fn cc_quotient_factor_witness(m : SmModel) -> Bool {
  let obs_mask = (1 << m.n_obs) - 1
  let groups = ccomponent_sets(m)
  for g in groups {
    let s_mask = g.fold(init=0, (acc, i) => acc | (1 << i))
    let rest = obs_mask ^ s_mask
    let ns = mask_size(s_mask)
    let nr = mask_size(rest)
    for ri in 0..<nr {
      let rkey = expand_key(ri, rest)
      let mut z = 0.0
      for si in 0..<ns {
        let v = rkey | expand_key(si, s_mask)
        z = z + c_factor(m, g, bits(v, m.n_obs))
      }
      if !((z - 1.0).abs() <= 1.0e-12) {
        return false
      }
    }
  }
  true
}
