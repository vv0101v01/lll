///|
/// ---------------- 範疇4：切赫上同調 ----------------
/// 有限點空間 X（|X| = n）之開覆蓋 {U_1..U_k}（遮罩）：
///   C⁰ = ∏_i R^{U_i}（各開集截面）、C¹ = ∏_{i<j} R^{U_i∩U_j}；
///   (δ⁰ s)_{ij} = s_j|_{∩} − s_i|_{∩}。
/// H⁰ = ker δ⁰（相容族 = 全域截面）、H¹ = ker δ¹ / im δ⁰。
/// 定理：
///   T4-cech-1 dim H⁰ = |X|（函式層；覆蓋夠細時）；
///   T4-cech-2 好覆蓋（單純形式覆蓋）H¹ = 0（δ¹ 核 = δ⁰ 像）。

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
  u == (1 << n) - 1
}

///|
/// δ⁰ 矩陣（row-major）：行 = 對 (i,j) i<j 之 C¹ 分量、
/// 列 = C⁰ 全分量（∑_i |U_i|）。
pub fn cech_delta0(
  cov : Array[Int32],
  n : Int32,
) -> (Int32, Int32, Array[Double]) {
  let k = cov.length()
  // 行偏移
  let offs = Array::makei(k + 1, fn(i) {
    let mut s = 0
    let mut t = 0
    while t < i {
      let m = cov[t]
      let mut b = 0
      while b < n {
        if ((m >> b) & 1) == 1 {
          s = s + 1
        }
        b = b + 1
      }
      t = t + 1
    }
    s
  })
  let cols = offs[k]
  // 對 (i,j)
  let pairs = Array::make(0, 0)
  for i in 0..<k {
    for j in (i + 1)..<k {
      pairs.push(i * k + j)
    }
  }
  let rows = pairs.length()
  let a = Array::make(rows * cols, 0.0)
  for r in 0..<rows {
    let pi = pairs[r] / k
    let pj = pairs[r] % k
    let inter = cov[pi] & cov[pj]
    // s_j|∩ − s_i|∩：對交集每個點 x
    let mut b = 0
    while b < n {
      if ((inter >> b) & 1) == 1 {
        // 找 x 在 U_pi 與 U_pj 之局部索引
        let li = local_index(cov[pi], b, n)
        let lj = local_index(cov[pj], b, n)
        // 行 r、列 offs[pi]+li 應 −1；列 offs[pj]+lj 應 +1
        a[r * cols + offs[pi] + li] = a[r * cols + offs[pi] + li] - 1.0
        a[r * cols + offs[pj] + lj] = a[r * cols + offs[pj] + lj] + 1.0
      }
      b = b + 1
    }
  }
  (rows, cols, a)
}

///|
fn local_index(mask : Int32, x : Int32, n : Int32) -> Int32 {
  let mut idx = 0
  let mut b = 0
  while b < n {
    if b == x {
      return idx
    }
    if ((mask >> b) & 1) == 1 {
      idx = idx + 1
    }
    b = b + 1
  }
  idx
}

///|
/// T4-cech-1：dim H⁰ = cols − rank(δ⁰)；與 |X| 比較。
pub fn cech_h0_dim(cov : Array[Int32], n : Int32) -> Int32 {
  let (rows, cols, a) = cech_delta0(cov, n)
  cols - cech_rank(rows, cols, a)
}

///|
/// δ¹ 矩陣：三重交 (i,j,l)（i<j<l）之 C¹ 分量 × C¹ 行。
/// (δ¹ t)_{ijl} = t_{jl} − t_{il} + t_{ij}（於逐點交集上）。
pub fn cech_delta1(
  cov : Array[Int32],
  n : Int32,
) -> (Int32, Int32, Array[Double]) {
  let k = cov.length()
  // C¹ 列索引：對 (i,j) i<j 之交集點
  let eoffs = Array::make(k * k, -1)
  let mut ecnt = 0
  for i in 0..<k {
    for j in (i + 1)..<k {
      eoffs[i * k + j] = ecnt
      let inter = cov[i] & cov[j]
      let mut b = 0
      while b < n {
        if ((inter >> b) & 1) == 1 {
          ecnt = ecnt + 1
        }
        b = b + 1
      }
    }
  }
  let cols = ecnt
  // 三重組
  let trips = Array::make(0, 0)
  for i in 0..<k {
    for j in (i + 1)..<k {
      for l in (j + 1)..<k {
        trips.push((i * k + j) * k + l)
      }
    }
  }
  let rows = trips.length()
  let a = Array::make(rows * cols, 0.0)
  for r in 0..<rows {
    let t = trips[r]
    let i = t / (k * k)
    let j = t / k % k
    let l = t % k
    // 逐點於三交
    let inter = cov[i] & cov[j] & cov[l]
    let mut b = 0
    while b < n {
      if ((inter >> b) & 1) == 1 {
        let c_ij = eoffs[i * k + j] + local_index(cov[i] & cov[j], b, n)
        let c_il = eoffs[i * k + l] + local_index(cov[i] & cov[l], b, n)
        let c_jl = eoffs[j * k + l] + local_index(cov[j] & cov[l], b, n)
        // +t_ij − t_il + t_jl
        a[r * cols + c_ij] = a[r * cols + c_ij] + 1.0
        a[r * cols + c_il] = a[r * cols + c_il] - 1.0
        a[r * cols + c_jl] = a[r * cols + c_jl] + 1.0
      }
      b = b + 1
    }
  }
  (rows, cols, a)
}

///|
/// T4-cech-2：好覆蓋 H¹ = 0 ⟺ dim ker δ¹ = rank δ⁰
/// （im δ⁰ ⊆ ker δ¹ 且維數相等）。回傳 dim H¹。
pub fn cech_h1_dim(cov : Array[Int32], n : Int32) -> Int32 {
  let (r0, c0, a0) = cech_delta0(cov, n)
  let rank0 = cech_rank(r0, c0, a0)
  let (r1, c1, a1) = cech_delta1(cov, n)
  let rank1 = cech_rank(r1, c1, a1)
  // dim ker δ¹ = c1 − rank1；dim H¹ = dim ker δ¹ − rank δ⁰
  c1 - rank1 - rank0
}
