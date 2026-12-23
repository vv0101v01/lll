///|
/// ---------------- 範疇4：樹分解 / 團樹 + 變數消去 ----------------
/// 以 MCS 選序（PEO 之逆）構造弦圖之袋族與團樹（父 = 較早且交集最大之袋）。
/// 因子系統：Factor = (遮罩, 表)，表鍵為遮罩位元之 rank 打包（2^{|mask|} 元）。
/// 定理：
///   T4-jt-1 【running intersection】PEO 袋族與其父鏈滿足：每個節點 x
///           在樹中所含之袋連通（殘差 0 見證）。
///   T4-jt-2 【消去序合流】Σ_a Σ_b f = Σ_b Σ_a f（Church–Rosser；殘差 0）。
///   T4-jt-3 【消去 = 邊緣化】eliminate(f, v) = 對 v 之邊緣（殘差 0）。
///   T4-jt-4 【三角化等價】MCS 填充邊 = 消去導出填充（is_chordal 見證）。

///|
/// 位元計數（Int32 遮罩）。
fn popc(x : Int32) -> Int32 {
  x.popcnt()
}

///|
/// 團樹：回傳 (袋族, 父陣列)。袋 i = MCS 選序第 i 位（PEO 序之逆序）頂點之
/// 封閉後鄰 B_i = {v_i} ∪ N⁺(v_i)；父 i = 較早且交集最大之袋（i = 0 為根，−1）。
/// 選序使 B_i ∩ (B_0 ∪ … ∪ B_{i−1}) = N⁺(v_i) 含於某一較早袋
/// （running intersection）；直接按 PEO 序編號則不成立。
pub fn junction_tree(g : Graph) -> (Array[Int32], Array[Int32]) {
  let tg = triangulate(g)
  let n = tg.n
  let ord = mcs_order(tg)
  let pos = Array::make(n, 0)
  for i in 0..<n {
    pos[ord[i]] = i
  }
  let bags = Array::make(n, 0)
  for i in 0..<n {
    let v = ord[n - 1 - i]
    let mut m = 1 << v
    for u in 0..<n {
      if tg.adj[v * n + u] && pos[u] > pos[v] {
        m = m | (1 << u)
      }
    }
    bags[i] = m
  }
  let par = Array::make(n, -1)
  for i in 1..<n {
    let b = bags[i]
    let mut best = -1
    let mut best_inter = -1
    for j in 0..<i {
      let isz = popc(b & bags[j])
      if isz > best_inter {
        best_inter = isz
        best = j
      }
    }
    par[i] = best
  }
  (bags, par)
}

///|
/// T4-jt-1 running intersection 殘差：對每節點 x，其所在袋集合於樹中
/// 誘導子圖連通（等價：∀i,j 含 x，路徑上每袋皆含 x）。
pub fn running_intersection_residual(
  bags : Array[Int32],
  par : Array[Int32],
  n : Int32,
) -> Double {
  let m = bags.length()
  let depth = Array::make(m, 0)
  for i in 0..<m {
    let mut c = par[i]
    let mut d = 0
    while c != -1 {
      d = d + 1
      c = par[c]
      if d > m {
        break
      }
    }
    depth[i] = d
  }
  let mut bad = 0.0
  for x in 0..<n {
    for i in 0..<m {
      for j in 0..<m {
        if ((bags[i] >> x) & 1) == 1 && ((bags[j] >> x) & 1) == 1 {
          // 路徑 i→LCA→j 上每袋皆須含 x
          let mut a = i
          let mut b = j
          while depth[a] > depth[b] {
            if ((bags[a] >> x) & 1) == 0 {
              bad = bad + 1.0
            }
            a = par[a]
          }
          while depth[b] > depth[a] {
            if ((bags[b] >> x) & 1) == 0 {
              bad = bad + 1.0
            }
            b = par[b]
          }
          while a != b {
            if ((bags[a] >> x) & 1) == 0 {
              bad = bad + 1.0
            }
            if ((bags[b] >> x) & 1) == 0 {
              bad = bad + 1.0
            }
            a = par[a]
            b = par[b]
          }
          if a != -1 && ((bags[a] >> x) & 1) == 0 {
            bad = bad + 1.0
          }
        }
      }
    }
  }
  bad
}

///|
/// 因子：mask = 變數遮罩（全域位元），tab = rank 打包表（2^{|mask|} 元）。
pub struct Factor {
  mask : Int32
  tab : Array[Double]
}

///|
/// 因子建構：表長須 = 2^{|mask|}。
pub fn Factor::Factor(mask~ : Int32, tab : Array[Double]) -> Factor {
  let sz = 1 << popc(mask)
  if tab.length() != sz {
    abort("Factor: table must be 2^|mask| (rank encoding)")
  }
  Factor::{ mask, tab, }
}

///|
/// 變數消去：Σ_v f（f.mask 須含 v）。
pub fn eliminate(f : Factor, v : Int32) -> Factor {
  if ((f.mask >> v) & 1) == 0 {
    abort("eliminate: v not in mask")
  }
  let nm = f.mask ^ (1 << v)
  let sz = 1 << popc(nm)
  let out = Array::make(sz, 0.0)
  let full = 1 << popc(f.mask)
  for t in 0..<full {
    let key = @markov.expand_key(t, f.mask)
    let k2 = @markov.rank_of(key & nm, nm)
    out[k2] = out[k2] + f.tab[t]
  }
  Factor::{ mask: nm, tab: out, }
}

///|
/// T4-jt-2 消去序合流：兩種消去序 (a,b) 與 (b,a) 之終表最大差。
pub fn eliminate_order_residual(f : Factor, a : Int32, b : Int32) -> Double {
  if ((f.mask >> a) & 1) == 0 || ((f.mask >> b) & 1) == 0 || a == b {
    abort("eliminate_order_residual: bad variables")
  }
  let r1 = eliminate(eliminate(f, a), b)
  let r2 = eliminate(eliminate(f, b), a)
  if r1.mask != r2.mask || r1.tab.length() != r2.tab.length() {
    return 1.0e300
  }
  let mut mx = 0.0
  for i in 0..<r1.tab.length() {
    let d = (r1.tab[i] - r2.tab[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-jt-3 消去 = 邊緣化：eliminate(f, v) 與直接對 v 求和之最大差。
/// 直接法與 eliminate 的 key 對映無共用：v 在打包索引中是第 p 位（p = 遮罩中
/// 低於 v 的位元數），插入 0／1 即得兩個切片，逐項相加。
pub fn eliminate_marginal_residual(f : Factor, v : Int32) -> Double {
  let e = eliminate(f, v)
  let p = popc(f.mask & ((1 << v) - 1))
  let low = (1 << p) - 1
  let sz = 1 << popc(f.mask ^ (1 << v))
  let mut mx = 0.0
  for k in 0..<sz {
    let i0 = (k >> p << (p + 1)) | (k & low)
    let d = (e.tab[k] - (f.tab[i0] + f.tab[i0 | (1 << p)])).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-jt-4 三角化等價見證：回傳 triangulate 後弦性與邊單調（皆 Bool）。
pub fn triangulation_witness(g : Graph) -> (Bool, Bool) {
  let tg = triangulate(g)
  let chord = is_chordal(tg)
  let mut mono = true
  for i in 0..<(g.n * g.n) {
    if g.adj[i] && !tg.adj[i] {
      mono = false
    }
  }
  (chord, mono)
}

///|
/// ===== 三空間特化（普適定理置換：定理 → 正交／對偶／商空間 → 三演算法） =====
/// 沿 linalg.mbt 第一同構定理之三特化體例，把 T4-jt-1..4 投映到三空間：
///   [正交空間] T4-jt-5 `jt_orth_check`：袋邊緣算子 Π_B = E∘M/2^{|V∖B|}
///     （先消去補變數、再沿纖維均攤）為正交投影——對稱、冪等，且保留 B-邊緣
///     （與 T4-jt-3 消去法一致）。
///   [對偶空間] T4-jt-6 `jt_dual_check`：消去 M 與擴張 E 之配對恆等式
///     ⟨M f, g⟩ = ⟨f, E g⟩；複合反序 ⟨M_u M_v f, h⟩ = ⟨f, E_u E_v h⟩
///     （消去 u→v 對應擴張 v→u，反同態面）。
///   [商空間]   T4-jt-7 `jt_quot_check`：團樹乘積公式
///     p(x) = Π_i p(x_{B_i}) / Π_{i>0} p(x_{B_i ∩ B_{par(i)}})
///     沿分隔子黏合復原聯合（袋子＝商片、分隔子＝重疊同意；RT 為良定條件）。

///|
/// Π_B：表上正交投影（對固定遮罩 B；x 為全域遮罩 V 之 rank 表）。
fn orth_project_b(
  x : Array[Double],
  v_mask : Int32,
  b_mask : Int32,
) -> Array[Double] {
  let sz = x.length()
  Array::makei(sz, fn(t) {
    let kb = @markov.rank_of(@markov.expand_key(t, v_mask) & b_mask, b_mask)
    let mut s = 0.0
    let mut n = 0
    for t2 in 0..<sz {
      if @markov.rank_of(@markov.expand_key(t2, v_mask) & b_mask, b_mask) == kb {
        s = s + x[t2]
        n = n + 1
      }
    }
    s / n.to_double()
  })
}

///|
/// 邊緣化到子遮罩（依序消去遮罩外變數）。
fn marg_to(f : Factor, target : Int32) -> Factor {
  let mut m = f
  for v in 0..<16 {
    if ((m.mask >> v) & 1) == 1 && ((target >> v) & 1) == 0 {
      m = eliminate(m, v)
    }
  }
  m
}

///|
/// 擴張 E：子遮罩表 → 全域遮罩表（沿被消去變數廣播）。
fn expand_to(x : Array[Double], sub : Int32, v_mask : Int32) -> Array[Double] {
  let total = 1 << popc(v_mask)
  Array::makei(total, fn(t) {
    x[@markov.rank_of(@markov.expand_key(t, v_mask) & sub, sub)]
  })
}

///|
/// T4-jt-5 正交特化：袋投影對稱冪等、保留袋邊緣；非袋向量被真投影（見證）。
pub fn jt_orth_check() -> Bool {
  let g = Graph(n=4, [(0, 1), (1, 2), (0, 2), (2, 3)])
  let (bags, _par) = junction_tree(g)
  let v_mask = 0b1111
  let f = Factor(
    mask=v_mask,
    Array::makei(16, fn(t) { 0.25 + (t * 7 % 5).to_double() * 0.5 }),
  )
  let a = Array::makei(16, fn(t) { (t * 5 % 7).to_double() * 0.3 - 0.9 })
  let b = Array::makei(16, fn(t) { (t * 3 % 11).to_double() * 0.2 - 1.1 })
  let mut ok = true
  let mut projected_something = false
  for bm in bags {
    let pa = orth_project_b(a, v_mask, bm)
    let ppa = orth_project_b(pa, v_mask, bm)
    let pb = orth_project_b(b, v_mask, bm)
    // 冪等
    for t in 0..<16 {
      if (pa[t] - ppa[t]).abs() > 1.0e-12 || pa[t].is_nan() {
        ok = false
      }
      if (pa[t] - a[t]).abs() > 1.0e-6 {
        projected_something = true
      }
    }
    // 對稱：⟨Πa, b⟩ = ⟨a, Πb⟩
    let mut lhs = 0.0
    let mut rhs = 0.0
    for t in 0..<16 {
      lhs = lhs + pa[t] * b[t]
      rhs = rhs + a[t] * pb[t]
    }
    if (lhs - rhs).abs() > 1.0e-12 {
      ok = false
    }
    // 邊緣一致：Π_B f 之 B-邊緣 = f 之 B-邊緣（消去法雙徑）
    let pf = orth_project_b(f.tab, v_mask, bm)
    let m1 = marg_to(f, bm)
    let m2 = marg_to(Factor(mask=v_mask, pf), bm)
    if m1.mask != bm || m2.mask != bm || m1.tab.length() != m2.tab.length() {
      ok = false
    } else {
      for t in 0..<m1.tab.length() {
        if (m1.tab[t] - m2.tab[t]).abs() > 1.0e-12 {
          ok = false
        }
      }
    }
  }
  ok && projected_something
}

///|
/// T4-jt-6 對偶特化：消去–擴張配對恆等式與複合反序。
pub fn jt_dual_check() -> Bool {
  let v_mask = 0b1111
  let f = Factor(
    mask=v_mask,
    Array::makei(16, fn(t) { 0.5 + (t * 11 % 6).to_double() * 0.4 }),
  )
  let u = 0
  let v = 2
  let mask_u = v_mask ^ (1 << u)
  let mask_uv = v_mask ^ (1 << u) ^ (1 << v)
  let g = Array::makei(8, fn(t) { (t * 4 % 9).to_double() * 0.25 - 1.0 })
  let h = Array::makei(4, fn(t) { (t * 5 % 6).to_double() * 0.3 - 0.7 })
  // ⟨M_u f, g⟩ = ⟨f, E_u g⟩
  let mu_f = eliminate(f, u)
  let eu_g = expand_to(g, mask_u, v_mask)
  let mut lhs1 = 0.0
  for t in 0..<mu_f.tab.length() {
    lhs1 = lhs1 + mu_f.tab[t] * g[t]
  }
  let mut rhs1 = 0.0
  for t in 0..<16 {
    rhs1 = rhs1 + f.tab[t] * eu_g[t]
  }
  // 反序：⟨M_v M_u f, h⟩ = ⟨f, E_u E_v h⟩（消去 u→v；擴張 v→u）
  let mm = eliminate(eliminate(f, u), v)
  let ev_h = expand_to(h, mask_uv, mask_u)
  let euev_h = expand_to(ev_h, mask_u, v_mask)
  let mut lhs2 = 0.0
  for t in 0..<mm.tab.length() {
    lhs2 = lhs2 + mm.tab[t] * h[t]
  }
  let mut rhs2 = 0.0
  for t in 0..<16 {
    rhs2 = rhs2 + f.tab[t] * euev_h[t]
  }
  (lhs1 - rhs1).abs() <= 1.0e-12 &&
  (lhs2 - rhs2).abs() <= 1.0e-12 &&
  mm.mask == mask_uv
}

///|
/// T4-jt-7 商特化：團樹乘積公式復原（RT 良定 + 沿分隔子黏合精確）。
pub fn jt_quot_check() -> Bool {
  let g = Graph(n=4, [(0, 1), (1, 2), (0, 2), (2, 3)])
  let (bags, par) = junction_tree(g)
  if running_intersection_residual(bags, par, 4) > 1.0e-12 {
    return false
  }
  // 袋勢函數之積（正；對團樹分解之聯合）
  let tab = Array::makei(16, fn(_t) { 1.0 })
  for i in 0..<bags.length() {
    let bm = bags[i]
    let sz = 1 << popc(bm)
    let psi = Array::makei(sz, fn(t) {
      0.5 + ((t * 3 + i * 5) % 7).to_double() * 0.3
    })
    for t in 0..<16 {
      let key = @markov.expand_key(t, 0b1111)
      tab[t] = tab[t] * psi[@markov.rank_of(key & bm, bm)]
    }
  }
  // 歸一化為機率
  let mut z = 0.0
  for x in tab {
    z = z + x
  }
  let p = Array::makei(16, fn(t) { tab[t] / z })
  // 各袋邊緣與分隔子邊緣
  let full = Factor(mask=0b1111, p)
  let bmarg : Array[Array[Double]] = []
  for bm in bags {
    bmarg.push(marg_to(full, bm).tab)
  }
  // 重構 p̂(x) = Π_i p(x_{B_i}) / Π_{i>0} p(x_{B_i ∩ B_par})
  let mut worst = 0.0
  for t in 0..<16 {
    let key = @markov.expand_key(t, 0b1111)
    let mut num = 1.0
    let mut den = 1.0
    for i in 0..<bags.length() {
      num = num * bmarg[i][@markov.rank_of(key & bags[i], bags[i])]
      if i > 0 {
        let s = bags[i] & bags[par[i]]
        // 分隔邊緣：袋 i 之表邊緣化到 s（不能以 s-rank 直接索引袋表）
        let ssz = 1 << popc(s)
        let sep = Array::make(ssz, 0.0)
        for r in 0..<(1 << popc(bags[i])) {
          let cell = @markov.expand_key(r, bags[i])
          sep[@markov.rank_of(cell & s, s)] = sep[@markov.rank_of(cell & s, s)] +
            bmarg[i][r]
        }
        den = den * sep[@markov.rank_of(key & s, s)]
      }
    }
    let d = (num / den - p[t]).abs()
    if d > worst || d.is_nan() {
      worst = d
    }
  }
  worst <= 1.0e-12
}
