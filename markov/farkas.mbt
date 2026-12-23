///|
/// ================================================================
/// 法卡斯二擇一、最小衝突核與最省修復
/// ---------------------------------------------------------------
/// 定理：
///   T-fk-1【二擇一】對任意 A、b，恰有一者成立：
///             (i) ∃x ≥ 0：Ax = b；  (ii) ∃y：yᵀA ≤ 0 且 yᵀb > 0。
///           第一階段單純形同時給出兩邊的憑證：最優值 0 ⇒ x；最優值 > 0 ⇒
///           其對偶解即 y。兩種憑證都可獨立代回檢查，不必信任求解過程。
///           求解前以 R、C、β 平衡列、行與右端：R·A·C·x′ = βR·b 與原題同解
///           （x = C·x′/β、y = R·y′），故判定不受單位影響。
///   T-fk-2【最小衝突核】相容性對取子集封閉時，QuickXplain 以
///           O(k·log(n/k)) 次判定回傳一個不相容子集，且去掉其中任一項即相容。
///   T-fk-3【最省修復】修復（移除後其餘相容的集合）恰為所有衝突核的碰集。只取部分
///           核 K 時，K 的最省碰集是修復成本的下界；它一旦可行即為最優。故逐次加入
///           未被碰到的核（隱式碰集法）即可求得最優，不必枚舉全部核（T-zdd-10 給出
///           每一輪的最省碰集）。

///|
/// `Point(x)`：可行解；`Refuted(y)`：無解的憑證。
pub enum Farkas {
  Point(Array[Double])
  Refuted(Array[Double])
}

///|
/// T-fk-1 判定 {x ≥ 0 : a·x = b} 是否非空。
pub fn farkas(a : Kernel, b : Array[Double]) -> Farkas {
  let (m, n) = (a.rows, a.cols)
  guard b.length() == m else { abort("farkas: rhs length mismatch") }
  // 平衡：先令每列最大絕對值為 1，再令每行為 1（零列、零行不縮放）
  let unit = top => if top > 0.0 { 1.0 / top } else { 1.0 }
  let row = Array::makei(m, i => {
    let mut top = 0.0
    for j in 0..<n {
      top = max_err(top, at(a, i, j).abs())
    }
    unit(top)
  })
  let col = Array::makei(n, j => {
    let mut top = 0.0
    for i in 0..<m {
      top = max_err(top, (row[i] * at(a, i, j)).abs())
    }
    unit(top)
  })
  let b = b.mapi((i, x) => row[i] * x)
  let beta = unit(b.fold(init=0.0, (top, x) => max_err(top, x.abs())))
  // 表列 [± RAC | I | ± βRb]；右端為負的列變號使人工基可行
  let sign = b.map(x => if x < 0.0 { -1.0 } else { 1.0 })
  let w = n + m + 1
  let rhs = n + m
  let t = Array::makei(m, i => {
    Array::makei(w, j => {
      if j < n {
        sign[i] * row[i] * at(a, i, j) * col[j]
      } else if j == rhs {
        sign[i] * beta * b[i]
      } else if j - n == i {
        1.0
      } else {
        0.0
      }
    })
  })
  // 目標列：最小化人工變數之和
  let cost = Array::makei(w, j => {
    if j >= n && j < rhs {
      0.0
    } else {
      t.fold(init=0.0, (s, row) => s - row[j])
    }
  })
  let basis = Array::makei(m, i => n + i)
  let eps = 1.0e-10
  let mut stalled = 0
  while true {
    // 平常取最負者；連續退化時改用 Bland 規則，保證不循環
    let mut enter = -1
    for j in 0..<n {
      if cost[j] < -eps && (enter < 0 || cost[j] < cost[enter]) {
        enter = j
        if stalled > 2 * m {
          break
        }
      }
    }
    if enter < 0 {
      break
    }
    let mut leave = -1
    for i in 0..<m {
      if t[i][enter] > eps {
        if leave < 0 {
          leave = i
          continue
        }
        let gap = t[i][rhs] / t[i][enter] - t[leave][rhs] / t[leave][enter]
        if gap < -1.0e-13 || (gap <= 1.0e-13 && basis[i] < basis[leave]) {
          leave = i
        }
      }
    }
    guard leave >= 0 else { abort("farkas: phase-one objective unbounded") }
    stalled = if t[leave][rhs] <= 1.0e-13 { stalled + 1 } else { 0 }
    let pivot = t[leave]
    let scale = 1.0 / pivot[enter]
    for j in 0..<w {
      pivot[j] = pivot[j] * scale
    }
    let clear = (row : Array[Double]) => {
      let c = row[enter]
      if c != 0.0 {
        for j in 0..<w {
          row[j] = row[j] - c * pivot[j]
        }
        row[enter] = 0.0
      }
    }
    for i in 0..<m {
      if i != leave {
        clear(t[i])
      }
    }
    clear(cost)
    basis[leave] = enter
  }
  // 右端已縮到最大 1，故最優值（各列殘差之和）可直接與列數比較
  if -cost[rhs] <= 1.0e-10 * m.to_double() {
    let x = Array::make(n, 0.0)
    for i in 0..<m {
      if basis[i] < n {
        x[basis[i]] = max_err(t[i][rhs], 0.0) * col[basis[i]] / beta
      }
    }
    Point(x)
  } else {
    Refuted(Array::makei(m, i => sign[i] * row[i] * (1.0 - cost[n + i])))
  }
}

///|
/// T-fk-2 最小衝突核。`holds` 判定一個子集是否相容；它必須對取子集封閉。
/// 全體相容時回 `None`；空集合已不相容時核為空。
/// `hint` 是據憑證推測的矛盾範圍，只用來加速：它若相容就改查全體，不影響答案。
pub fn conflict_core(
  items : Array[Int32],
  hint~ : Array[Int32] = items,
  holds : (Array[Int32]) -> Bool,
) -> Array[Int32]? {
  let items = if !holds(hint) {
    hint
  } else if hint.length() < items.length() && !holds(items) {
    items
  } else {
    return None
  }
  // 在背景 base 之上找使其不相容的最小子集；fresh 表示 base 剛增加過
  letrec find = (base : Array[Int32], fresh : Bool, rest : Array[Int32]) => {
    if fresh && !holds(base) {
      return []
    }
    if rest.length() <= 1 {
      return rest
    }
    let cut = rest.length() / 2
    let (left, right) = (rest[:cut].to_owned(), rest[cut:].to_owned())
    let tail = find(base + left, true, right)
    let head = find(base + tail, !tail.is_empty(), left)
    head + tail
  }
  Some(find([], true, items))
}

///|
/// T-fk-3 最省修復：移除後其餘項相容的集合中，成本總和最小的一個（項的編號）。
/// `cost[k] ≥ 0` 為移除第 k 項的代價；`holds` 同 `conflict_core`，須對取子集封閉。
/// 空集合已不相容時沒有修復，回 `None`。
pub fn cheapest_repair(
  cost : Array[Double],
  holds : (Array[Int32]) -> Bool,
) -> Array[Int32]? {
  let cores : Array[Array[Int32]] = []
  let all = Array::makei(cost.length(), k => k)
  for cut = [] {
    let mut rest = all.filter(k => !cut.contains(k))
    let known = cores.length()
    // 一輪之內取出兩兩不交的核，下界上升得快，重解碰集的次數就少
    while conflict_core(rest, holds) is Some(core) {
      guard !core.is_empty() else { return None }
      cores.push(core)
      rest = rest.filter(k => !core.contains(k))
    }
    if cores.length() == known {
      break Some(cut)
    }
    continue cheapest_cut(cores, cost)
  }
}

///|
/// 各核至少取一項的最省集合。決策圖的變數依核中首見次序編號，互不相交的核因而
/// 各佔一段，圖不會因交錯而膨脹。
fn cheapest_cut(
  cores : Array[Array[Int32]],
  cost : Array[Double],
) -> Array[Int32] {
  let items : Array[Int32] = []
  for core in cores {
    items.append(core.filter(k => !items.contains(k)))
  }
  let z = Zdd(items.length())
  let family = cores.fold(init=0, (f, core) => {
    zdd_union(z, f, zdd_set(z, core.map(k => items.search(k).unwrap())))
  })
  guard zdd_cheapest(z, zdd_blocker(z, family), items.map(k => cost[k]))
    is Some(cut) else {
    abort("cheapest_cut: non-empty cores always have a hitting set")
  }
  cut.map(i => items[i])
}
