///|
/// ================================================================
/// 因果層：干預截斷（do-calculus 的圖手術）與反事實孿生圖
/// ---------------------------------------------------------------
/// 模型：二元 BN（Dag + 每節點二元 CPD，同 blanket.mbt 之 bn_joint 編碼）。
///   [干預截斷] do(X_v = x) 之模型 = 圖手術：刪除 v 的所有入邊、
///             CPD_v 換成點質量 δ_x。等價實作：僅替換 CPD（父列衰減為常數）。
///   [孿生圖]   每節點外生 u_v ~ U[0,1)（逆 CDF 機制）：
///             事實 X_v = 1[u_v < p_v(par_v)]；反事實 X'_v = 1[u_v < p'_v(par'_v)]，
///             其中 do 截斷只作用在反事實側（前推），事實側供溯因（abduction）。
///             共享 u 使孿生聯合分解為每節點區間長度之積：
///             P(x,x') = Π_v |I_v(x_v;p_f) ∩ I_v(x'_v;p_cf)|。
/// 定理：
///   T-cf-1 【截斷 ＝ 圖手術】：手術後 bn_joint 邊緣 = 截斷模型 bn_joint。
///   T-cf-2 【後門調整】：後門集合 Z 之調整公式 = do 分佈邊緣（混淆例子）。
///   T-cf-3 【孿生圖一致】：孿生聯合之事實邊緣 = 原 BN 聯合；反事實邊緣 =
///           截斷模型聯合（三律：溯因／前推／邊緣化）。
///   T-cf-4 【反事實查詢】：P(Y'=y | E=e) 可由孿生聯合條件化求得；
///           do(X=x) 與觀察值一致時退化為觀測條件機率（一致性律）。

///|
/// 圖手術：刪除節點 v 的入邊（保留其餘 DAG 結構）。
pub fn graph_surgery(dag : Dag, v : Int32) -> Dag {
  if v < 0 || v >= dag.n {
    abort("graph_surgery: node out of range")
  }
  let edges = Array::make(0, (0, 0))
  for w in 0..<dag.n {
    for p in dag.par[w] {
      if !(w == v && p != w) {
        edges.push((p, w))
      }
    }
  }
  // 出邊保留：僅 v 之入邊消失
  let kept = Array::make(0, (0, 0))
  for e in edges {
    if e.1 != v {
      kept.push(e)
    }
  }
  Dag(n=dag.n, kept)
}

///|
/// CPD 截斷：把節點 v 的 CPD 換成點質量 δ_val（父列全部相同）。
pub fn cpd_truncate(
  cpds : Array[Kernel],
  v : Int32,
  val : Int32,
) -> Array[Kernel] {
  if val != 0 && val != 1 {
    abort("cpd_truncate: binary value expected")
  }
  let out = Array::makei(cpds.length(), fn(i) { cpds[i] })
  let c = cpds[v]
  out[v] = Kernel(rows=c.rows, cols=c.cols, fn(_, j) {
    if j == val {
      1.0
    } else {
      0.0
    }
  })
  out
}

///|
/// do-截斷模型：do(X_v = val) ⟹ 手術 CPD（父列衰減為常量）。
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
/// 之聯合分佈最大差——父列雖仍存在，CPD 已不讀父值，兩者必同。
pub fn do_truncation_residual(
  dag : Dag,
  cpds : Array[Kernel],
  v : Int32,
  val : Int32,
) -> Double {
  // 手術後 v 無父（CPD 用 rows = 1 的常數列建構）
  let g2 = graph_surgery(dag, v)
  let c2 = Array::makei(cpds.length(), fn(i) { cpds[i] })
  c2[v] = Kernel(rows=1, cols=2, fn(_, j) { if j == val { 1.0 } else { 0.0 } })
  let k1 = bn_joint(dag, cpd_truncate(cpds, v, val))
  let k2 = bn_joint(g2, c2)
  max_diff(k1, k2)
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
/// 後門調整公式（T-cf-2）：
///   P(y | do(X_v=x)) = Σ_z P(y | x, z)·P(z) = Σ_z P(x,y,z)/P(x,z) · P(z)
/// 純觀測量計算（不經過 do 模型）；z_mask = 0 時退為 Σ_z=P(y|x)。
/// 合法後門集合下必等於截斷模型之 P(y | do(X_v=x))。
pub fn backdoor_adjust(
  dag : Dag,
  cpds : Array[Kernel],
  v : Int32,
  val : Int32,
  y : Int32,
  z_mask : Int32,
) -> Double {
  let j = bn_joint(dag, cpds)
  let mut acc = 0.0
  let mut zi = 0
  let zsize = mask_size(z_mask)
  while zi < zsize {
    let z = expand_key(zi, z_mask)
    let mut pxyz = 0.0
    let mut pxz = 0.0
    let mut pz = 0.0
    for col in 0..<j.cols {
      let w = at(j, 0, col)
      if (col & z_mask) == z {
        pz = pz + w
        if ((col >> v) & 1) == val {
          pxz = pxz + w
          if ((col >> y) & 1) == 1 {
            pxyz = pxyz + w
          }
        }
      }
    }
    if pxz > 1.0e-300 {
      acc = acc + pxyz / pxz * pz
    }
    zi = zi + 1
  }
  acc
}

///|
/// [孿生圖] 綜合：回傳孿生聯合 1×(2^{2n})（位元 v = 事實、位元 n+v = 反事實）。
/// 回溯性：事實側照原 CPD；反事實側對 v ∈ s_mask 套用 do(X_v = s_val) 截斷。
/// 每節點以共享外生 u_v 之區間長度乘積分解（逆 CDF 機制）。
pub fn twin_joint(
  dag : Dag,
  cpds : Array[Kernel],
  s_mask : Int32,
  s_val : Int32,
) -> Kernel {
  if cpds.length() != dag.n {
    abort("twin_joint: need one CPD per node")
  }
  if dag.n > 6 {
    abort("twin_joint: dense twin graph capped at 6 nodes")
  }
  let n = dag.n
  let total = 1 << (2 * n)
  Kernel(rows=1, cols=total, fn(_, col) {
    let mut p = 1.0
    for v in 0..<n {
      let xf = (col >> v) & 1
      let xc = (col >> (n + v)) & 1
      // 事實父列（rank 編碼）
      let mut rowf = 0
      let mut rank = 0
      for pv in dag.par[v] {
        if ((col >> pv) & 1) == 1 {
          rowf = rowf + (1 << rank)
        }
        rank = rank + 1
      }
      let pf = at(cpds[v], rowf, 1) // P(X_v=1 | 事實父)
      // 反事實父列（注意：父為反事實副本）
      let mut rowc = 0
      let mut rank2 = 0
      for pv in dag.par[v] {
        if ((col >> (n + pv)) & 1) == 1 {
          rowc = rowc + (1 << rank2)
        }
        rank2 = rank2 + 1
      }
      let pc = if ((s_mask >> v) & 1) == 1 {
        if ((s_val >> v) & 1) == 1 {
          1.0
        } else {
          0.0
        }
      } else {
        at(cpds[v], rowc, 1)
      }
      // 區間交集長度：I_f(x; p) = [0,p) 若 x=1，[p,1) 若 x=0
      let len = if xf == 1 && xc == 1 {
        if pf < pc {
          pf
        } else {
          pc
        }
      } else if xf == 1 && xc == 0 {
        if pf > pc {
          pf - pc
        } else {
          0.0
        }
      } else if xf == 0 && xc == 1 {
        if pc > pf {
          pc - pf
        } else {
          0.0
        }
      } else {
        let mx = if pf > pc { pf } else { pc }
        1.0 - mx
      }
      p = p * len
    }
    p
  })
}

///|
/// 反事實查詢：P(Y' = y | E = e)——事實證據遮罩 e_mask / 值 e_val，
/// 對 s_mask/s_val 截斷之反事實側讀取 Y 的位元 (n+y)。
pub fn cf_query(
  dag : Dag,
  cpds : Array[Kernel],
  s_mask : Int32,
  s_val : Int32,
  y : Int32,
  e_mask : Int32,
  e_val : Int32,
) -> Double {
  let tw = twin_joint(dag, cpds, s_mask, s_val)
  let n = dag.n
  let mut num = 0.0
  let mut den = 0.0
  for col in 0..<tw.cols {
    if (col & e_mask) == (e_val & e_mask) {
      let w = at(tw, 0, col)
      den = den + w
      if ((col >> (n + y)) & 1) == 1 {
        num = num + w
      }
    }
  }
  if den <= 1.0e-300 {
    abort("cf_query: zero evidence")
  }
  num / den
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
  let jc = trunc_single(dag, cpds, s_mask, s_val)
  let a = max_diff(Kernel::flat(rows=1, cols=total, fact), jf)
  let b = max_diff(Kernel::flat(rows=1, cols=total, cf), jc)
  if a > b {
    a
  } else {
    b
  }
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
  let c2 = Array::makei(cpds.length(), fn(i) { cpds[i] })
  for v in 0..<dag.n {
    if ((s_mask >> v) & 1) == 1 {
      let val = (s_val >> v) & 1
      let c = cpds[v]
      c2[v] = Kernel(rows=c.rows, cols=c.cols, fn(_, j) {
        if j == val {
          1.0
        } else {
          0.0
        }
      })
    }
  }
  bn_joint(dag, c2)
}

///|
/// 內部別名（保留舊呼叫點）。
fn trunc_single(
  dag : Dag,
  cpds : Array[Kernel],
  s_mask : Int32,
  s_val : Int32,
) -> Kernel {
  bn_do_joint(dag, cpds, s_mask, s_val)
}
