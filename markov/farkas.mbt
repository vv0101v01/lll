///|
/// ================================================================
/// 法卡斯二擇一與最小衝突核
/// ---------------------------------------------------------------
/// 定理：
///   T-fk-1【二擇一】對任意 A、b，恰有一者成立：
///             (i) ∃x ≥ 0：Ax = b；  (ii) ∃y：yᵀA ≤ 0 且 yᵀb > 0。
///           第一階段單純形同時給出兩邊的憑證：最優值 0 ⇒ x；最優值 > 0 ⇒
///           其對偶解即 y。兩種憑證都可獨立代回檢查，不必信任求解過程。
///   T-fk-2【最小衝突核】相容性對取子集封閉時，QuickXplain 以
///           O(k·log(n/k)) 次判定回傳一個不相容子集，且去掉其中任一項即相容。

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
  // 表列 [± A | I | ± b]；b < 0 的列變號使人工基可行
  let sign = b.map(x => if x < 0.0 { -1.0 } else { 1.0 })
  let w = n + m + 1
  let rhs = n + m
  let t = Array::makei(m, i => {
    Array::makei(w, j => {
      if j < n {
        sign[i] * at(a, i, j)
      } else if j == rhs {
        sign[i] * b[i]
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
  let size = b.fold(init=1.0, (s, x) => s + x.abs())
  if -cost[rhs] <= 1.0e-10 * size {
    let x = Array::make(n, 0.0)
    for i in 0..<m {
      if basis[i] < n {
        x[basis[i]] = max_err(t[i][rhs], 0.0)
      }
    }
    Point(x)
  } else {
    Refuted(Array::makei(m, i => sign[i] * (1.0 - cost[n + i])))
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
