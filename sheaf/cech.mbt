///|
/// ---------------- 範疇4：切赫上同調 ----------------
/// 有限點空間 X（|X| = n）之開覆蓋 {U_1..U_k}（遮罩）：
///   C⁰ = ∏_i R^{U_i}（各開集截面）、C¹ = ∏_{i<j} R^{U_i∩U_j}；
///   (δ⁰ s)_{ij} = s_j|_{∩} − s_i|_{∩}。
/// H⁰ = ker δ⁰（相容族 = 全域截面）、H¹ = ker δ¹ / im δ⁰。
/// 定理：
/// 函式層是鬆弛層（flabby），故對**任意**覆蓋：
///   T4-cech-1 dim H⁰ = |X|；
///   T4-cech-2 H¹ = 0（δ¹ 核 = δ⁰ 像）。

///|
/// 秩（高斯消去，列主元；矩陣為 row-major r×c）。
pub fn cech_rank(rows : Int32, cols : Int32, a : Array[Double]) -> Int32 {
  if a.length() != rows * cols {
    abort("cech_rank: shape mismatch")
  }
  let m = Array::makei(rows, fn(i) {
    Array::makei(cols, fn(j) { a[i * cols + j] })
  })
  let mut rank = 0
  for col in 0..<cols {
    if rank >= rows {
      break
    }
    let mut piv = rank
    for r in rank..<rows {
      if m[r][col].abs() > m[piv][col].abs() {
        piv = r
      }
    }
    if m[piv][col].abs() < 1.0e-10 {
      continue
    }
    if piv != rank {
      let tmp = m[rank]
      m[rank] = m[piv]
      m[piv] = tmp
    }
    for r in 0..<rows {
      if r != rank {
        let f = m[r][col] / m[rank][col]
        for c in 0..<cols {
          m[r][c] = m[r][c] - f * m[rank][c]
        }
      }
    }
    rank = rank + 1
  }
  rank
}

///|
/// 覆蓋：遮罩陣列（要求 ∪ = 全域）。
pub fn cech_cover_ok(cov : Array[Int32], n : Int32) -> Bool {
  let mut u = 0
  for m in cov {
    u = u | m
  }
  u == @markov.mask_of(Array::makei(n, x => x))
}

///|
/// 開集（遮罩）中的點，升序。
fn points(mask : Int32, n : Int32) -> Array[Int32] {
  Array::makei(n, x => x).filter(x => ((mask >> x) & 1) == 1)
}

///|
/// 點 x 在 mask 中的序位。
fn local_index(mask : Int32, x : Int32) -> Int32 {
  (mask & ((1 << x) - 1)).popcnt()
}

///|
/// C¹ 的座標：offs[i·k+j] 是對 (i,j)（i<j）的起點，每個交點各佔一格；
/// 第二個回傳值為 dim C¹。
fn pair_offsets(cov : Array[Int32]) -> (Array[Int32], Int32) {
  let k = cov.length()
  let offs = Array::make(k * k, -1)
  let mut dim = 0
  for i in 0..<k {
    for j in (i + 1)..<k {
      offs[i * k + j] = dim
      dim += (cov[i] & cov[j]).popcnt()
    }
  }
  (offs, dim)
}

///|
/// δ⁰ 矩陣（row-major）：行 = C¹ 分量，對 (i,j) 的**每個交點**各一行；
/// 列 = C⁰ 分量（∑_i |U_i|）。
pub fn cech_delta0(
  cov : Array[Int32],
  n : Int32,
) -> (Int32, Int32, Array[Double]) {
  let k = cov.length()
  let offs = Array::make(k, 0)
  let mut cols = 0
  for i in 0..<k {
    offs[i] = cols
    cols += cov[i].popcnt()
  }
  let (pair, rows) = pair_offsets(cov)
  let a = Array::make(rows * cols, 0.0)
  for i in 0..<k {
    for j in (i + 1)..<k {
      for r, x in points(cov[i] & cov[j], n) {
        let row = (pair[i * k + j] + r) * cols
        a[row + offs[i] + local_index(cov[i], x)] = -1.0
        a[row + offs[j] + local_index(cov[j], x)] = 1.0
      }
    }
  }
  (rows, cols, a)
}

///|
/// T4-cech-1：dim H⁰ = cols − rank(δ⁰)；與 |X| 比較。
pub fn cech_h0_dim(cov : Array[Int32], n : Int32) -> Int32 {
  let (rows, cols, a) = cech_delta0(cov, n)
  cols - cech_rank(rows, cols, a)
}

///|
/// δ¹ 矩陣：行 = C² 分量，三重交 (i,j,l)（i<j<l）的每個點各一行；列 = C¹ 分量。
/// (δ¹ t)_{ijl} = t_{jl} − t_{il} + t_{ij}（於逐點交集上）。
pub fn cech_delta1(
  cov : Array[Int32],
  n : Int32,
) -> (Int32, Int32, Array[Double]) {
  let k = cov.length()
  let (pair, cols) = pair_offsets(cov)
  let a : Array[Double] = []
  let mut rows = 0
  for i in 0..<k {
    for j in (i + 1)..<k {
      for l in (j + 1)..<k {
        let at = (p, q, x) => pair[p * k + q] + local_index(cov[p] & cov[q], x)
        for x in points(cov[i] & cov[j] & cov[l], n) {
          let row = Array::make(cols, 0.0)
          row[at(i, j, x)] = 1.0
          row[at(i, l, x)] = -1.0
          row[at(j, l, x)] = 1.0
          a.append(row)
          rows += 1
        }
      }
    }
  }
  (rows, cols, a)
}

///|
/// T4-cech-2：H¹ = 0 ⟺ dim ker δ¹ = rank δ⁰
/// （im δ⁰ ⊆ ker δ¹ 且維數相等）。回傳 dim H¹。
pub fn cech_h1_dim(cov : Array[Int32], n : Int32) -> Int32 {
  let (r0, c0, a0) = cech_delta0(cov, n)
  let rank0 = cech_rank(r0, c0, a0)
  let (r1, c1, a1) = cech_delta1(cov, n)
  let rank1 = cech_rank(r1, c1, a1)
  // dim ker δ¹ = c1 − rank1；dim H¹ = dim ker δ¹ − rank δ⁰
  c1 - rank1 - rank0
}
