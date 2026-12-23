///|
/// ================================================================
/// 因果層：干預截斷（do-calculus 的圖手術）與反事實孿生圖
/// ---------------------------------------------------------------
/// 模型：二元 BN（Dag + 每節點二元 CPD，同 blanket.mbt 之 bn_joint 編碼）。
///   [干預截斷] do(X_v = x)：刪除 v 的所有入邊、CPD_v 換成點質量 δ_x。
///   [孿生圖]   每節點外生 u_v ~ U[0,1)（逆 CDF 機制）：
///             事實 X_v = 1[u_v < p_v(par_v)]；反事實 X'_v = 1[u_v < p'_v(par'_v)]。
///             共享 u 使孿生聯合分解為每節點區間長度之積：
///             P(x,x') = Π_v |I_v(x_v;p_f) ∩ I_v(x'_v;p_cf)|。
///   [查詢]     `cf_query` 不展開聯合表：把上式的每個因子寫成局部勢表，交給
///             `sum_product` 消去。看見、介入、反事實三層查詢是同一個函數：
///             P(y|e)（pin 空）、P(y|do)（given 空）、P(y'|do, e)。
/// 定理：
///   T-cf-1 【截斷 ＝ 圖手術】：手術後 bn_joint 邊緣 = 截斷模型 bn_joint。
///   T-cf-2 【後門調整】：後門集合 Z 之調整公式 = do 分佈邊緣（混淆例子）。
///   T-cf-3 【孿生圖一致】：孿生聯合之事實邊緣 = 原 BN 聯合；反事實邊緣 =
///           截斷模型聯合（三律：溯因／前推／邊緣化）。
///   T-cf-4 【反事實查詢】：P(Y'=y | E=e) 可由孿生聯合條件化求得；
///           do(X=x) 與觀察值一致時退化為觀測條件機率（一致性律）。
///   T-cf-5 【孿生合併】v 不是 pin 內節點的後代時 X'_v = X_v 幾乎必然
///           （父值與 u_v 皆同），故兩份變數可合併為一；只有 pin 的後代需要副本。
///   T-cf-6 【貧節點】只需保留查詢與證據的祖先：其餘節點求和得 1。
///           兩者合用後，查詢成本只取決於剩餘圖的誘導寬度。
/// `twin_joint` 是小規模（n ≤ 6）的稠密對照。

///|
/// 圖手術：刪除節點 v 的入邊（保留其餘 DAG 結構）。
pub fn graph_surgery(dag : Dag, v : Int32) -> Dag {
  guard v >= 0 && v < dag.n else { abort("graph_surgery: node out of range") }
  { ..dag, par: dag.par.mapi((w, ps) => if w == v { [] } else { ps }), }
}

///|
/// CPD 截斷：把節點 v 的 CPD 換成點質量 δ_val（父列全部相同）。
pub fn cpd_truncate(
  cpds : Array[Kernel],
  v : Int32,
  val : Int32,
) -> Array[Kernel] {
  guard val == 0 || val == 1 else {
    abort("cpd_truncate: binary value expected")
  }
  cpds.mapi((u, c) => {
    if u == v {
      Kernel(rows=c.rows, cols=c.cols, (_, j) => {
        if j == val {
          1.0
        } else {
          0.0
        }
      })
    } else {
      c
    }
  })
}

///|
/// do-截斷模型的稠密聯合：do(X_v = val) 只替換 CPD。
/// （T-cf-1：父列因 CPD 為常量而無影響，與刪除入邊同分佈。）
pub fn do_truncate(
  dag : Dag,
  cpds : Array[Kernel],
  v : Int32,
  val : Int32,
) -> Kernel {
  bn_joint(dag, cpd_truncate(cpds, v, val))
}

///|
/// T-cf-1 殘差：截斷模型（原圖 + 衰減 CPD）vs 手術模型（刪入邊 + δ CPD）
/// 之聯合分佈最大差。
pub fn do_truncation_residual(
  dag : Dag,
  cpds : Array[Kernel],
  v : Int32,
  val : Int32,
) -> Double {
  let cut = cpds.copy()
  cut[v] = Kernel(rows=1, cols=2, (_, j) => if j == val { 1.0 } else { 0.0 })
  max_diff(do_truncate(dag, cpds, v, val), bn_joint(graph_surgery(dag, v), cut))
}

///|
/// 邊緣化：bn 聯合（滿宇宙位元序 = 主序乘積）對變數集 keep 之邊緣：
/// 回傳緊密 rank 打包表（大小 2^{|keep|}，索引 = rank_of(col & keep, keep)）。
pub fn keep_marg(j : Kernel, keep : Int32) -> Kernel {
  if j.rows != 1 {
    abort("keep_marg: joint Dist required")
  }
  let size = mask_size(keep)
  let out = Array::make(size, 0.0)
  for col in 0..<j.cols {
    let key = rank_of(col & keep, keep)
    out[key] = out[key] + at(j, 0, col)
  }
  Kernel::flat(rows=1, cols=size, out)
}

///|
/// 節點 v 的 CPD 作為勢表：父節點 p 的變數編號為 name(p)、自身為 self_id。
fn cpd_potential(
  dag : Dag,
  cpds : Array[Kernel],
  v : Int32,
  self_id : Int32,
  name : (Int32) -> Int32,
) -> Potential {
  let ps = dag.par[v].map(name)
  Potential::tabulate(ps + [self_id], bit => {
    at(cpds[v], cpd_row(ps, bit), bit(self_id))
  })
}

///|
/// 共享外生 u 之下 (X, X') = (x, x') 的機率：兩個區間的交集長度。
fn coupled(pf : Double, pc : Double, x : Int32, xc : Int32) -> Double {
  match (x == 1, xc == 1) {
    (true, true) => if pf < pc { pf } else { pc }
    (true, false) => max_err(pf - pc, 0.0)
    (false, true) => max_err(pc - pf, 0.0)
    (false, false) => 1.0 - max_err(pf, pc)
  }
}

///|
/// 指派表 [(節點, 0/1)] → 每節點的值，未指派為 −1。
fn assignment(
  n : Int32,
  pairs : Array[(Int32, Int32)],
  by : String,
) -> Array[Int32] {
  let out = Array::make(n, -1)
  for p in pairs {
    let (v, x) = p
    guard v >= 0 && v < n && (x == 0 || x == 1) && out[v] < 0 else {
      abort(by + ": bad assignment")
    }
    out[v] = x
  }
  out
}

///|
/// 反事實查詢 P(Y'=1 | do(pin), given)（T-cf-4..6）。
///   pin：介入 [(節點, 值)]，空 = 觀測查詢；
///   given：事實側證據，空 = 介入查詢；
///   rules：事實世界已知成立的命題規則（T-lg-2，證據的推廣）。
/// 誘導寬度不超過 `width` 時區間退化為精確值，否則為夾住真值的界（T-ve-2）。
pub fn cf_query(
  dag : Dag,
  cpds : Array[Kernel],
  y : Int32,
  pin~ : Array[(Int32, Int32)] = [],
  given~ : Array[(Int32, Int32)] = [],
  rules~ : Array[Clause] = [],
  width~ : Int32 = 20,
) -> Interval {
  check_cpds(dag, cpds)
  let n = dag.n
  guard y >= 0 && y < n else { abort("cf_query: node out of range") }
  let forced = assignment(n, pin, "cf_query")
  let seen = assignment(n, given, "cf_query")
  if forced[y] >= 0 {
    let x = forced[y].to_double()
    return Interval(x, x)
  }
  // T-cf-5：只有 pin 的後代有反事實副本 n+v
  let moved = Array::makei(n, v => forced[v] >= 0)
  let mut grew = true
  while grew {
    grew = false
    for v in 0..<n {
      if !moved[v] && dag.par[v].any(p => moved[p]) {
        moved[v] = true
        grew = true
      }
    }
  }
  let alt = v => if moved[v] { n + v } else { v }
  // T-cf-6：只保留查詢與證據的祖先
  let need = Array::make(2 * n, false)
  let stack = [alt(y)]
  for g in given {
    stack.push(g.0)
  }
  for r in rules {
    guard r.scope().all(v => v < n) else {
      abort("cf_query: rule out of range")
    }
    stack.append(r.scope())
  }
  while stack.pop() is Some(id) {
    if need[id] {
      continue
    }
    need[id] = true
    if id < n {
      stack.append(dag.par[id])
    } else if forced[id - n] < 0 {
      stack.append(dag.par[id - n].map(alt))
    }
  }
  let fs : Array[Potential] = []
  for v in 0..<n {
    let twin = need[n + v] && forced[v] < 0
    if need[v] && twin {
      let (ps, qs) = (dag.par[v], dag.par[v].map(alt))
      fs.push(
        Potential::tabulate(ps + qs + [v, n + v], bit => {
          coupled(
            at(cpds[v], cpd_row(ps, bit), 1),
            at(cpds[v], cpd_row(qs, bit), 1),
            bit(v),
            bit(n + v),
          )
        }),
      )
    } else if need[v] {
      fs.push(cpd_potential(dag, cpds, v, v, p => p))
    } else if twin {
      fs.push(cpd_potential(dag, cpds, v, n + v, alt))
    }
  }
  fs.append(rules.map(r => r.factor()))
  // 代入已知值；查詢變數本身若有證據則保留為指示勢表
  let ask = alt(y)
  let known = (id : Int32, x : Int32) => {
    if id == ask {
      fs.push(
        Potential::tabulate([id], bit => if bit(id) == x { 1.0 } else { 0.0 }),
      )
    } else {
      for i, f in fs {
        if f.vars.contains(id) {
          fs[i] = f.fix(id, x)
        }
      }
    }
  }
  for v in 0..<n {
    if seen[v] >= 0 {
      known(v, seen[v])
    }
    if forced[v] >= 0 {
      known(n + v, forced[v])
    }
  }
  match sum_product(fs, keep=[ask], width~).posterior() {
    Some(p) => p
    None => abort("cf_query: zero evidence")
  }
}

///|
/// 後門調整公式（T-cf-2）：
///   P(y | do(X_v=x)) = Σ_z P(y | x, z)·P(z)
/// 純觀測量計算（不經過 do 模型）；z 為空時退為 P(y|x)。
/// 合法後門集合下必等於 `cf_query(y, pin=[(v, val)])`。只列出 {v, y} ∪ z 的邊緣表。
pub fn backdoor_adjust(
  dag : Dag,
  cpds : Array[Kernel],
  v : Int32,
  val : Int32,
  y : Int32,
  z : Array[Int32],
  width~ : Int32 = 20,
) -> Interval {
  check_cpds(dag, cpds)
  let need = Array::make(dag.n, false)
  let stack = [v, y] + z
  let keep = stack.copy()
  while stack.pop() is Some(u) {
    if !need[u] {
      need[u] = true
      stack.append(dag.par[u])
    }
  }
  let fs = [
    for u in 0..<dag.n if need[u] => cpd_potential(dag, cpds, u, u, p => p)
  ]
  let joint = sum_product(fs, keep~, width~)
  let side = x => joint.fix(v, x)
  let cell = (p : Potential, t) => Interval(p.lo[t], p.hi[t])
  let (hit, miss) = (side(val), side(1 - val))
  let (y0, y1) = (hit.fix(y, 0), hit.fix(y, 1))
  let (m0, m1) = (miss.fix(y, 0), miss.fix(y, 1))
  let mut lo = 0.0
  let mut hi = 0.0
  for t in 0..<y0.lo.length() {
    // Z 層 t：P(z) 的界為四格之和
    if odds(cell(y0, t), cell(y1, t)) is Some(r) {
      lo = lo + r.lo * (y0.lo[t] + y1.lo[t] + m0.lo[t] + m1.lo[t])
      hi = hi + r.hi * (y0.hi[t] + y1.hi[t] + m0.hi[t] + m1.hi[t])
    }
  }
  Interval(lo, hi)
}

///|
/// 孿生聯合 1×(2^{2n}) 的稠密對照（位元 v = 事實、位元 n+v = 反事實；n ≤ 6）。
/// 事實側照原 CPD；反事實側對 v ∈ s_mask 套用 do(X_v = s_val 的第 v 位)。
pub fn twin_joint(
  dag : Dag,
  cpds : Array[Kernel],
  s_mask : Int32,
  s_val : Int32,
) -> Kernel {
  check_cpds(dag, cpds)
  let n = dag.n
  guard n <= 6 else { abort("twin_joint: dense reference capped at 6 nodes") }
  Kernel(rows=1, cols=1 << (2 * n), (_, col) => {
    let bit = id => (col >> id) & 1
    let mut p = 1.0
    for v in 0..<n {
      let ps = dag.par[v]
      let pf = at(cpds[v], cpd_row(ps, bit), 1)
      let pc = if ((s_mask >> v) & 1) == 1 {
        ((s_val >> v) & 1).to_double()
      } else {
        at(cpds[v], cpd_row(ps, u => bit(n + u)), 1)
      }
      p = p * coupled(pf, pc, bit(v), bit(n + v))
    }
    p
  })
}

///|
/// T-cf-3 孿生圖一致殘差：max(‖事實邊緣 − 原聯合‖, ‖反事實邊緣 − 截斷聯合‖)。
/// 事實邊緣 = 對反事實位元求和；反事實邊緣 = 對事實位元求和。
pub fn twin_consistency_residual(
  dag : Dag,
  cpds : Array[Kernel],
  s_mask : Int32,
  s_val : Int32,
) -> Double {
  let n = dag.n
  let tw = twin_joint(dag, cpds, s_mask, s_val)
  let total = 1 << n
  let fact = Array::make(total, 0.0)
  let cf = Array::make(total, 0.0)
  for col in 0..<tw.cols {
    fact[col & (total - 1)] = fact[col & (total - 1)] + at(tw, 0, col)
    cf[col >> n] = cf[col >> n] + at(tw, 0, col)
  }
  let jf = bn_joint(dag, cpds)
  let jc = bn_do_joint(dag, cpds, s_mask, s_val)
  let a = max_diff(Kernel::flat(rows=1, cols=total, fact), jf)
  let b = max_diff(Kernel::flat(rows=1, cols=total, cf), jc)
  max_err(a, b)
}

///|
/// do 截斷聯合（多位元聯合干預）：對 s_mask 中每個位元以其 s_val 值截斷，
/// 回傳滿宇宙 bn 聯合（1×2^n，主序乘積位元序）。
pub fn bn_do_joint(
  dag : Dag,
  cpds : Array[Kernel],
  s_mask : Int32,
  s_val : Int32,
) -> Kernel {
  let cut = mask_bits(s_mask).fold(init=cpds, (cs, v) => {
    cpd_truncate(cs, v, (s_val >> v) & 1)
  })
  bn_joint(dag, cut)
}
