///|
/// ---------------- 範疇3：同步映射（廣義同步 = 置換共軛） ----------------
/// 兩有限馬可夫鏈 P、Q 的同步映射 = 置換 h：X→X 使
///     h∘P = Q∘h（即 P[i][j] = Q[h(i)][h(j)]，共軛）。
/// 定理：
///   T3-sync-1 存在性判定（窮舉 ≤6!）：共軛對 → 殘差 0 的同步映射；
///           非共軛對（譜不變量異）→ 不存在（搜尋窮盡即證明）。

///|
/// 階乘。
pub fn fact(n : Int32) -> Int64 {
  let mut r : Int64 = 1
  let mut i = 1
  while i <= n {
    r = r * i.to_int64()
    i = i + 1
  }
  r
}

///|
/// Lehmer 碼解碼：第 k 個置換（0-based，k < n!）。
pub fn nth_perm(n : Int32, k : Int64) -> Array[Int32] {
  let mut kk = k
  let avail = Array::makei(n, fn(_i) { 0 })
  for i in 0..<n {
    avail[i] = i
  }
  let out = Array::makei(n, fn(_i) { 0 })
  for i in 0..<n {
    let f = fact(n - 1 - i)
    let d = (kk / f).to_int()
    kk = kk % f
    out[i] = avail[d]
    // 移除第 d 個（有效長度 = n − i）
    let mut jj = d
    while jj + 1 < n - i {
      avail[jj] = avail[jj + 1]
      jj = jj + 1
    }
  }
  out
}

///|
/// 共軛構造：給定置換 h，Q = h∘P∘h⁻¹（即 Q[h(i)][h(j)] = P[i][j]）。
/// h 非置換 → abort（明確契約，避免索引陷阱）。
pub fn conjugate(p : @markov.Kernel, h : Array[Int32]) -> @markov.Kernel {
  let n = p.rows
  if p.cols != n || h.length() != n {
    abort("conjugate: shape mismatch")
  }
  let inv = Array::make(n, 0)
  let used = Array::make(n, false)
  for i in 0..<n {
    let hi = h[i]
    if hi < 0 || hi >= n || used[hi] {
      abort("conjugate: h is not a permutation")
    }
    used[hi] = true
    inv[hi] = i
  }
  @markov.Kernel(rows=n, cols=n, fn(a, b) { @markov.at(p, inv[a], inv[b]) })
}

///|
/// 同步殘差：max_{i,j} |P[i][j] − Q[h(i)][h(j)]|（h 元素須在 [0,n)）。
pub fn sync_residual(
  h : Array[Int32],
  p : @markov.Kernel,
  q : @markov.Kernel,
) -> Double {
  let n = p.rows
  if p.cols != n || h.length() != n || q.rows != n || q.cols != n {
    abort("sync_residual: shape mismatch")
  }
  for i in 0..<n {
    if h[i] < 0 || h[i] >= n {
      abort("sync_residual: h out of range")
    }
  }
  let mut m = 0.0
  for i in 0..<n {
    for j in 0..<n {
      let d = (@markov.at(p, i, j) - @markov.at(q, h[i], h[j])).abs()
      if d > m || d.is_nan() {
        m = d
      }
    }
  }
  m
}

///|
/// 搜索同步映射：窮舉全部 n! 置換（n ≤ 6）；回傳最優（殘差最小）且 ≤ 1e-9 者。
pub fn find_sync(p : @markov.Kernel, q : @markov.Kernel) -> Array[Int32]? {
  let n = p.rows
  if p.cols != n || q.rows != n || q.cols != n {
    abort("find_sync: need square kernels of equal size")
  }
  if n < 1 || n > 6 {
    abort("find_sync: n must be in 1..6")
  }
  let total = fact(n)
  let mut best : Array[Int32]? = None
  let mut best_r = 1.0e300
  let mut k : Int64 = 0
  while k < total {
    let h = nth_perm(n, k)
    let r = sync_residual(h, p, q)
    if r < best_r {
      best_r = r
      best = Some(h)
    }
    k = k + 1
  }
  if best_r <= 1.0e-9 {
    best
  } else {
    None
  }
}
