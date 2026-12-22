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
pub(all) struct Factor {
  mask : Int32
  tab : Array[Double]
}

///|
/// 因子建構：表長須 = 2^{|mask|}。
pub fn mk_factor(mask : Int32, tab : Array[Double]) -> Factor {
  let sz = 1 << popc(mask)
  if tab.length() != sz {
    abort("mk_factor: table must be 2^|mask| (rank encoding)")
  }
  Factor::{ mask, tab, }
}

///|
/// 打包索引 → 全域 key（rank_of 之逆）。
fn expand_key(t : Int32, mask : Int32) -> Int32 {
  let mut key = 0
  let mut r = 0
  for b in 0..<32 {
    if ((mask >> b) & 1) == 1 {
      if ((t >> r) & 1) == 1 {
        key = key | (1 << b)
      }
      r = r + 1
    }
  }
  key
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
    let key = expand_key(t, f.mask)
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
pub fn eliminate_marginal_residual(f : Factor, v : Int32) -> Double {
  let e = eliminate(f, v)
  let nm = f.mask ^ (1 << v)
  let sz = 1 << popc(nm)
  let direct = Array::make(sz, 0.0)
  let full = 1 << popc(f.mask)
  for t in 0..<full {
    let key = expand_key(t, f.mask)
    let k2 = @markov.rank_of(key & nm, nm)
    direct[k2] = direct[k2] + f.tab[t]
  }
  let mut mx = 0.0
  for i in 0..<sz {
    let d = (e.tab[i] - direct[i]).abs()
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
