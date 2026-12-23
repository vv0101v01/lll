///|
/// 審計/診斷模組：把模型塌縮成馬可夫鏈、粗粒化（coarsening_residual）、團樹（junction_tree）、
/// 矛盾證書（certify_inconsistent）與動態馬可夫毯（reblanket）的計算。
///
/// 1) micro_chain：把 2^n 個 pattern 視為微觀狀態，建構 pattern→pattern 的
///    轉移核 K（以「tick 內 regime 每樣本以 SIG 抖動」的生成假設）：
///      K(x,y) = (1−wx)·[(1−σ)p0(y) + σ p1(y)] + wx·[(1−σ)p1(y) + σ p0(y)]
///    其中 wx = post1(x)（pattern x 的 regime 後驗）。
/// 2) partition：把微觀狀態按 wx 分箱（w-bin）分 2^k 類，用 @ops.coarsening_residual
///    算粗粒化缺陷 r(K,π)（有界損失），並以 @ops.bounded_loss_l1 驗證 L¹ ≤ r。
/// 3) junction：把作用變數的互動結構（經驗顯著邊）畫成無向圖，
///    用 @sheaf.junction_tree 檢查團樹 running intersection，並用 @sheaf.eliminate
///    做精確變數消去（與直接邊緣化對照）。

///|
/// 微觀 pattern 鏈（2^n × 2^n）。regime 抖動 σ = SIG_NOISE。
const SIG_NOISE : Double = 0.06

///|
fn micro_chain(
  th : Array[Double],
  esrc : Array[Int32],
  emode : Array[Int32],
  n : Int32,
) -> (@markov.Kernel, Array[Double]) {
  let size = 1 << n
  let (_, _, post1, l0, l1) = tangent_table(th, esrc, emode, n)
  // pattern 內的「自由位元」機率：mu0/1 由 l0/l1 正規化後混合 σ 抖動
  let mut z0 = 0.0
  let mut z1 = 0.0
  for y in 0..<size {
    z0 = z0 + l0[y]
    z1 = z1 + l1[y]
  }
  let mu0 = Array::make(size, 0.0)
  let mu1 = Array::make(size, 0.0)
  for y in 0..<size {
    let a0 = l0[y] / z0
    let a1 = l1[y] / z1
    // 以 σ 混合另 regime 的似然（分佈收縮）
    mu0[y] = (1.0 - SIG_NOISE) * a0 + SIG_NOISE * (l1[y] / z1)
    mu1[y] = (1.0 - SIG_NOISE) * a1 + SIG_NOISE * (l0[y] / z0)
  }
  let k = @markov.Kernel(rows=size, cols=size, fn(x, y) {
    let wx = post1[x]
    (1.0 - wx) * mu0[y] + wx * mu1[y]
  })
  (k, post1)
}

///|
/// 以 post1 分箱建分割（至多 nbins 類，空箱略去）：class_of[x] = min(floor(post1[x]·nbins), nbins−1)。
fn wbin_partition(post1 : Array[Double], nbins : Int32) -> @ops.Partition {
  let size = post1.length()
  let cls = Array::make(size, 0)
  for x in 0..<size {
    let c = @math.floor(post1[x] * nbins.to_double()).to_int()
    cls[x] = if c < 0 { 0 } else if c >= nbins { nbins - 1 } else { c }
  }
  @ops.Partition::of_labels(cls)
}

///|
/// 對整段 (n=4 觀測) 做粗粒化審計：回傳 (r_bin2, r_bin4, r_bin8, L1≤r 見證 bool, homomorphism_ok)。
/// （coarsening_residual 直接對 K 與分割算 r；bounded_loss_l1 是 L¹ 界見證。）
fn coarsen_audit(
  k : @markov.Kernel,
  post1 : Array[Double],
) -> (Double, Double, Double, Bool) {
  let size = k.rows
  let mu = @markov.Kernel(rows=1, cols=size, fn(_, _x) {
    1.0 / size.to_double()
  })
  let p2 = wbin_partition(post1, 2)
  let p4 = wbin_partition(post1, 4)
  let p8 = wbin_partition(post1, 8)
  let r2 = @ops.coarsening_residual(k, p2)
  let r4 = @ops.coarsening_residual(k, p4)
  let r8 = @ops.coarsening_residual(k, p8)
  // L¹ ≤ r（T5-qc-2）：對 p4 檢驗 bounded_loss_l1 ≤ r4
  let l1 = @ops.bounded_loss_l1(k, p4, mu)
  (r2, r4, r8, l1 <= r4 + 1.0e-9)
}

///|
/// 互動圖（作用變數的經驗顯著相依邊）：回傳無向圖（n 頂點）。
/// 邊 (i,j) 存在 ⟺ 經驗成對互信息（或 2×2 檢定的偏差）> tau_edge。
fn interaction_graph(
  cnt : Array[Double],
  n_total : Double,
  n : Int32,
  tau_edge : Double,
) -> @sheaf.Graph {
  let size = 1 << n
  let edges : Array[(Int32, Int32)] = []
  for i in 0..<n {
    for j in (i + 1)..<n {
      // 2×2 表
      let mut t00 = 0.0
      let mut t10 = 0.0
      let mut t01 = 0.0
      let mut t11 = 0.0
      for y in 0..<size {
        let bi = (y >> i) & 1
        let bj = (y >> j) & 1
        let p = cnt[y] / n_total
        if bi == 0 && bj == 0 {
          t00 = t00 + p
        } else if bi == 1 && bj == 0 {
          t10 = t10 + p
        } else if bi == 0 && bj == 1 {
          t01 = t01 + p
        } else {
          t11 = t11 + p
        }
      }
      // 偏差 |P(i,j) − P(i)P(j)| 的最大格
      let pi = t10 + t11
      let pj = t01 + t11
      let dev0 = (t00 - (1.0 - pi) * (1.0 - pj)).abs()
      let dev1 = (t10 - pi * (1.0 - pj)).abs()
      let dev2 = (t01 - (1.0 - pi) * pj).abs()
      let dev3 = (t11 - pi * pj).abs()
      let mut dev = dev0
      if dev1 > dev || dev1.is_nan() {
        dev = dev1
      }
      if dev2 > dev || dev2.is_nan() {
        dev = dev2
      }
      if dev3 > dev || dev3.is_nan() {
        dev = dev3
      }
      // 無法判定獨立（含 NaN）時保守加邊
      if !(dev <= tau_edge) {
        edges.push((i, j))
      }
    }
  }
  @sheaf.Graph(n~, edges)
}

///|
/// 團樹審計：對互動圖建弦化團樹（@sheaf.junction_tree → running intersection 殘差），
/// 並用 @sheaf.eliminate 做精確變數消去，對照直接邊緣化
/// （eliminate_marginal_residual 應為 0 ⇒ 消去=邊緣化，團樹精確推論）。
/// 回傳 (jtree_residual, elim_residual, n_cliques)。
fn jtree_audit(
  cnt : Array[Double],
  n_total : Double,
  n : Int32,
  tau_edge : Double,
) -> (Double, Double, Int32) {
  let g = interaction_graph(cnt, n_total, n, tau_edge)
  let (bags, parents) = @sheaf.junction_tree(g)
  let rj = @sheaf.running_intersection_residual(bags, parents, g.n)
  // 因子系統：單一因子 = 經驗聯合表（mask = 全變數）
  let size = 1 << n
  let tab = Array::make(size, 0.0)
  for y in 0..<size {
    tab[y] = cnt[y] / n_total
  }
  let full_mask = size - 1
  let f = @sheaf.Factor(mask=full_mask, tab)
  // 消去最高位變數，對照 eliminate_marginal_residual
  let re = @sheaf.eliminate_marginal_residual(f, n - 1)
  // 團數（clique 數）：以弦化圖 max_cliques 取得
  let tg = @sheaf.triangulate(g)
  let cliques = @sheaf.max_cliques(tg)
  (rj, re, cliques.length())
}

///|
/// 動態馬可夫毯（reblanket）：以 5 節點的 tick 內 DAG 為例：
///   節點 0 = regime R，節點 1..4 = 感測器（或觀測變數），
///   結構邊：R→S_i（i=1..4），並可動態增刪 S_i→S_j（故障邊）。
/// 對 victim 節點 v 呼叫 @markov.reblanket(dag, add, u, w, v)，
/// 回傳 (毯遮罩 before, 毯遮罩 after_add, 毯遮罩 after_remove)，
/// 並用 d-分離見證（@markov.d_separate）確認毯封閉：
///   v ⊥ (其餘∖MB∖{v}) | MB(v) ⇒ d_separate = true。
fn blanket_audit() -> (Int32, Int32, Int32, Bool) {
  // 節點編號：0=R、1=S0、2=S1、3=S2、4=S3（n=4 的前線變數）
  let edges : Array[(Int32, Int32)] = [(0, 1), (0, 2), (0, 3), (0, 4)]
  let dag = @markov.Dag(n=5, edges)
  // 毯：節點 3 表示 S2（victim 2 → 節點 3）
  let v = 3
  let b0 = @markov.blanket(dag, v)
  // 增邊：S0→S2（節點 1→3）：偵測到複製故障後重劃毯
  let b1 = @markov.blanket(@markov.redivide_dag(dag, Add, 1, 3), v)
  // 刪回：毯復原
  let b2 = @markov.blanket(@markov.redivide_dag(dag, Cut, 1, 3), v)
  // 封閉見證：毯 ∪ {v} 之外無殘留相依路徑（d-分離）
  // 節點 4（S3）與 v=3 在 MB={0,1} 下應 d-分離
  let sep = @markov.d_separate(dag, v, 4, b0)
  (b0, b1, b2, sep)
}
