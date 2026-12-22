///|
/// ---------------- 範疇4：效能層語法（3 種底層優化） ----------------
/// e_bsr   — 分塊稀疏行（Block Sparse Row）：row_ptr/col_idx/vals 三陣列
/// e_dirty — 髒標記與局部影響域擴散：只在影響域內重算
/// e_zview — zero-copy 視圖：偏移+長度切片（共享底層緩衝）
/// 定理：
///   T4-pf-1 BSR matvec = 稠密 matvec（等值）；稀疏模式存儲 < 稠密。
///   T4-pf-2 髒擴散：增量結果 = 全量重算；觸發節點 = 影響域（不多不少）。
///   T4-pf-3 視圖：讀值 = 底層切片；視圖複合偏移相加；底層變更即時可見。

///|
pub(all) struct Bsr {
  n : Int32 // 方陣 n×n
  bs : Int32 // 分塊邊長
  row_ptr : Array[Int32] // 長 n/bs+1
  col_idx : Array[Int32] // 塊列
  vals : Array[Double] // 塊值，塊內 row-major bs×bs
}

///|
/// 從稠密矩陣構造 BSR（跳過全零塊）。
pub fn bsr_from_dense(full : Array[Double], n : Int32, bs : Int32) -> Bsr {
  if bs < 1 || n % bs != 0 || full.length() != n * n {
    abort("bsr_from_dense: shape mismatch (bs must be >= 1 and divide n)")
  }
  let nb = n / bs
  let row_ptr = Array::make(nb + 1, 0)
  let col_idx = Array::make(0, 0)
  let vals = Array::make(0, 0.0)
  for br in 0..<nb {
    row_ptr[br] = col_idx.length()
    for bc in 0..<nb {
      let mut nz = false
      for i in 0..<bs {
        for j in 0..<bs {
          if full[(br * bs + i) * n + bc * bs + j].abs() > 0.0 {
            nz = true
          }
        }
      }
      if nz {
        col_idx.push(bc)
        for i in 0..<bs {
          for j in 0..<bs {
            vals.push(full[(br * bs + i) * n + bc * bs + j])
          }
        }
      }
    }
  }
  row_ptr[nb] = col_idx.length()
  Bsr::{ n, bs, row_ptr, col_idx, vals, }
}

///|
/// BSR matvec y = A·x。
pub fn bsr_matvec(a : Bsr, x : Array[Double]) -> Array[Double] {
  if a.bs < 1 {
    abort("bsr_matvec: invalid block size")
  }
  if x.length() != a.n {
    abort("bsr_matvec: dim mismatch")
  }
  let nb = a.n / a.bs
  let y = Array::make(a.n, 0.0)
  for br in 0..<nb {
    let s0 = a.row_ptr[br]
    let s1 = a.row_ptr[br + 1]
    for t in s0..<s1 {
      let bc = a.col_idx[t]
      let base = t * a.bs * a.bs
      for i in 0..<a.bs {
        let mut acc = 0.0
        for j in 0..<a.bs {
          acc = acc + a.vals[base + i * a.bs + j] * x[bc * a.bs + j]
        }
        y[br * a.bs + i] = y[br * a.bs + i] + acc
      }
    }
  }
  y
}

///|
/// 稠密 matvec 參考。
pub fn dense_matvec(
  full : Array[Double],
  n : Int32,
  x : Array[Double],
) -> Array[Double] {
  Array::makei(n, fn(i) {
    let mut s = 0.0
    for j in 0..<n {
      s = s + full[i * n + j] * x[j]
    }
    s
  })
}

///|
/// T4-pf-1 殘差：BSR vs 稠密。
pub fn bsr_residual(
  full : Array[Double],
  n : Int32,
  bs : Int32,
  x : Array[Double],
) -> Double {
  let a = bsr_from_dense(full, n, bs)
  let y1 = bsr_matvec(a, x)
  let y2 = dense_matvec(full, n, x)
  let mut mx = 0.0
  for i in 0..<n {
    let d = (y1[i] - y2[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// 稀疏存儲優勢：vals+idx+ptr 長度 < n²（對嚴格稀疏模式）。
pub fn bsr_saves_storage(full : Array[Double], n : Int32, bs : Int32) -> Bool {
  let a = bsr_from_dense(full, n, bs)
  a.vals.length() + a.col_idx.length() + a.row_ptr.length() < n * n
}

// ————— 髒標記與局部影響域擴散 —————

///|
/// 依賴圖：dag[v] = v 之直接前驅（值依賴）；節點值 f(v) = 前驅之加權和 + bias[v]。
pub fn dirty_compute(
  dag : Array[Array[Int32]],
  weight : Array[Array[Double]],
  bias : Array[Double],
) -> Array[Double] {
  let n = dag.length()
  let out = Array::make(n, 0.0)
  // 拓撲序假設：節點編號即拓撲序（前驅 < v）
  for v in 0..<n {
    let mut s = bias[v]
    let mut k = 0
    while k < dag[v].length() {
      s = s + weight[v][k] * out[dag[v][k]]
      k = k + 1
    }
    out[v] = s
  }
  out
}

///|
/// 影響域：從 changed 出發沿「後繼」（誰依賴我）BFS；回傳髒集合（含自身）。
pub fn influence_domain(
  dag : Array[Array[Int32]],
  changed : Int32,
) -> Array[Bool] {
  let n = dag.length()
  // 後繼表
  let succ = Array::makei(n, fn(_i) { Array::make(0, 0) })
  for v in 0..<n {
    for u in dag[v] {
      succ[u].push(v)
    }
  }
  let dirty = Array::make(n, false)
  let queue = Array::make(0, 0)
  queue.push(changed)
  dirty[changed] = true
  let mut head = 0
  while head < queue.length() {
    let u = queue[head]
    head = head + 1
    for w in succ[u] {
      if !dirty[w] {
        dirty[w] = true
        queue.push(w)
      }
    }
  }
  dirty
}

///|
/// 增量重算（髒標記擴散）：changed 為外生輸入——保持傳入新值不重算，
/// 只在影響域內按拓撲序重算其後繼；髒集合外節點原樣保留。
pub fn dirty_recompute(
  dag : Array[Array[Int32]],
  weight : Array[Array[Double]],
  bias : Array[Double],
  value : Array[Double],
  changed : Int32,
) -> Array[Double] {
  let n = dag.length()
  let dirty = influence_domain(dag, changed)
  let out = Array::makei(n, fn(i) { value[i] })
  for v in 0..<n {
    if dirty[v] && v != changed {
      let mut s = bias[v]
      let mut k = 0
      while k < dag[v].length() {
        s = s + weight[v][k] * out[dag[v][k]]
        k = k + 1
      }
      out[v] = s
    }
  }
  out
}

///|
/// T4-pf-2 殘差：增量 vs 全量（changed 之外生值改為 new_val 後）。
/// 全量 = 以 bias[changed] := new_val 重算；增量 = 保留新值、擴散重算後繼。
pub fn dirty_equivalence_residual(
  dag : Array[Array[Int32]],
  weight : Array[Array[Double]],
  bias : Array[Double],
  value : Array[Double],
  changed : Int32,
  new_val : Double,
) -> Double {
  let n = dag.length()
  let v1 = Array::makei(n, fn(i) { value[i] })
  v1[changed] = new_val
  // 全量：把 changed 視為外生輸入——其前驅不影響其值，後繼照新值重算
  let dag2 = Array::makei(n, fn(i) {
    if i == changed {
      Array::make(0, 0)
    } else {
      dag[i]
    }
  })
  let weight2 = Array::makei(n, fn(i) {
    if i == changed {
      Array::make(0, 0.0)
    } else {
      weight[i]
    }
  })
  let bias2 = Array::makei(n, fn(i) {
    if i == changed {
      new_val
    } else {
      bias[i]
    }
  })
  let full = dirty_compute(dag2, weight2, bias2)
  // 增量：changed 保持新值，只在影響域內重算後繼
  let inc = dirty_recompute(dag, weight, bias, v1, changed)
  let mut mx = 0.0
  for i in 0..<n {
    let d = (full[i] - inc[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-pf-2b 觸發精確性：髒集合 = 影響域（此處以 BFS 定義，驗證閉包性：
/// 髒集合外之節點不依賴髒節點，且髒集合內每個節點可达）。
pub fn dirty_closure_residual(
  dag : Array[Array[Int32]],
  changed : Int32,
) -> Double {
  let dirty = influence_domain(dag, changed)
  let n = dag.length()
  let mut bad = 0.0
  for v in 0..<n {
    if !dirty[v] {
      // 非髒：其前驅皆非髒（否則 v 應被擴散標記）
      for u in dag[v] {
        if dirty[u] {
          bad = 1.0
        }
      }
    } else if v != changed {
      // 髒（非源點）：至少一前驅髒
      let mut has = false
      for u in dag[v] {
        if dirty[u] {
          has = true
        }
      }
      if !has {
        bad = 1.0
      }
    }
  }
  bad
}

// ————— zero-copy 視圖 —————

///|
pub(all) struct ZView {
  base : Array[Double]
  off : Int32
  len : Int32
}

///|
pub fn zview(base : Array[Double], off : Int32, len : Int32) -> ZView {
  if off < 0 || len < 0 || off + len > base.length() {
    abort("zview: out of range")
  }
  ZView::{ base, off, len, }
}

///|
pub fn zview_get(v : ZView, i : Int32) -> Double {
  if i < 0 || i >= v.len {
    abort("zview_get: out of range")
  }
  v.base[v.off + i]
}

///|
/// 視圖複合：sub(v, i, m) 偏移相加（零拷貝）。
pub fn zview_sub(v : ZView, i : Int32, m : Int32) -> ZView {
  if i < 0 || m < 0 || i + m > v.len {
    abort("zview_sub: out of range")
  }
  ZView::{ base: v.base, off: v.off + i, len: m, }
}

///|
/// T4-pf-3a：視圖讀值 = 底層切片。
pub fn zview_readslice_residual(v : ZView) -> Double {
  let mut mx = 0.0
  for i in 0..<v.len {
    let d = (zview_get(v, i) - v.base[v.off + i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-pf-3b：複合偏移：zview_get(sub(v,i,m), j) = zview_get(v, i+j)。
pub fn zview_compose_residual(v : ZView, i : Int32, m : Int32) -> Double {
  let s = zview_sub(v, i, m)
  let mut mx = 0.0
  for j in 0..<m {
    let d = (zview_get(s, j) - zview_get(v, i + j)).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-pf-3c：零拷貝——改底層即時反映於視圖（同一緩衝）。
pub fn zview_alias_witness(v : ZView, i : Int32, new_val : Double) -> Bool {
  v.base[v.off + i] = new_val
  (zview_get(v, i) - new_val).abs() < 1.0e-12
}
