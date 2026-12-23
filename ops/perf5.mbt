///|
/// ---------------- 範疇5.15：效能層底層優化（Perf5）----------------
/// 四種硬體導向計算優化，並與 `TypedOp` / `prim.mbt` 統一（消除重複矩陣乘）：
///   - `e_sram` — SRAM 暫存器駐留（熱點地址駐留片上）；
///   - `e_fuse` — 算子融合（消去中間張量寫回）；
///   - `e_tile` — Tile 分塊矩陣乘（支援任意 n 與 bs ≥ 1 尾塊，並提供 `op_compose_tiled` 銜接 `TypedOp`）；
///   - `e_pim`  — PIM 近存計算（O(n) 單趟 bank 局部歸約）。
///
/// 定理：
///   T5-sram-1 駐留方案 DRAM 存取 ≤ 朴素（熱點重複下嚴格節省）。
///   T5-fuse-1 融合等值（殘差 0）且寫流量自 2n 降至 n。
///   T5-tile-1 一般分塊乘（含 n % bs != 0 尾塊）= 朴素乘（殘差 < eps）。
///   T5-pim-1  PIM 部分和歸約 = 全和（殘差 0）且搬運量 min(n, banks)。

///|
/// 朴素 DRAM 存取數（無駐留：每筆存取皆上 DRAM）。
pub fn dram_accesses_naive(seq : Array[Int32]) -> Int32 {
  seq.length()
}

///|
/// 駐留後 DRAM 存取數：pinned[addr] = true 者片上命中。
pub fn dram_accesses_pinned(seq : Array[Int32], pinned : Array[Bool]) -> Int32 {
  let mut miss = 0
  for addr in seq {
    guard addr >= 0 && addr < pinned.length() else {
      abort("dram_accesses_pinned: addr out of range")
    }
    if !pinned[addr] {
      miss = miss + 1
    }
  }
  miss
}

///|
/// 熱點駐留方案：取存取頻率最高的前 cap 名地址（平手取小地址）。
pub fn pin_hot(seq : Array[Int32], n_addrs : Int32, cap : Int32) -> Array[Bool] {
  guard n_addrs >= 1 else { abort("pin_hot: n_addrs must be >= 1") }
  let freq = Array::make(n_addrs, 0)
  for addr in seq {
    guard addr >= 0 && addr < n_addrs else {
      abort("pin_hot: addr out of range")
    }
    freq[addr] = freq[addr] + 1
  }
  let chosen = Array::make(n_addrs, false)
  let mut picked = 0
  while picked < cap {
    let mut best = -1
    let mut bestf = -1
    for a in 0..<n_addrs {
      if !chosen[a] && freq[a] > bestf {
        bestf = freq[a]
        best = a
      }
    }
    if best < 0 {
      break
    }
    chosen[best] = true
    picked = picked + 1
  }
  chosen
}

///|
/// T5-sram-1 節省量 = 朴素 − 駐留（≥ 0；重複熱點下 > 0）。
pub fn sram_saved_accesses(
  seq : Array[Int32],
  n_addrs : Int32,
  cap : Int32,
) -> Int32 {
  let pinned = pin_hot(seq, n_addrs, cap)
  dram_accesses_naive(seq) - dram_accesses_pinned(seq, pinned)
}

///|
/// T5-fuse-1(a) 融合等值殘差：materialize(g∘f) 與單循環融合之逐點最大差。
pub fn fuse_residual(
  f : (Double) -> Double,
  g : (Double) -> Double,
  x : Array[Double],
) -> Double {
  let tmp = [ for v in x => f(v) ]
  let out1 = [ for v in tmp => g(v) ]
  let out2 = [ for v in x => g(f(v)) ]
  vec_max_diff(out1, out2)
}

///|
/// T5-fuse-1(b) 寫流量（實際物化陣列元素數）：[未融合 2n, 融合 n]。
pub fn fuse_write_traffic(
  f : (Double) -> Double,
  g : (Double) -> Double,
  x : Array[Double],
) -> Array[Int32] {
  let tmp = [ for v in x => f(v) ]
  let out1 = [ for v in tmp => g(v) ]
  let out2 = [ for v in x => g(f(v)) ]
  [tmp.length() + out1.length(), out2.length()]
}

///|
/// 朴素方陣乘法（直接委派 `prim.mbt::mat_mul_flat`，消除重複迴圈）。
pub fn matmul_naive(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
) -> Array[Double] {
  mat_mul_flat(a, n, n, b, n, n)
}

///|
/// 一般矩形／方陣分塊乘法（支援任意 bs ≥ 1，自動處理尾塊 n % bs != 0）。
fn matmul_tiled_rect(
  a : Array[Double],
  ra : Int32,
  ca : Int32,
  b : Array[Double],
  cb : Int32,
  bs : Int32,
) -> Array[Double] {
  guard ra >= 1 && ca >= 1 && cb >= 1 && bs >= 1 else {
    abort("matmul_tiled: dimensions and bs must be >= 1")
  }
  guard a.length() == ra * ca && b.length() == ca * cb else {
    abort("matmul_tiled: shape mismatch")
  }
  let out = Array::make(ra * cb, 0.0)
  let mut bi = 0
  while bi < ra {
    let i_end = if bi + bs < ra { bi + bs } else { ra }
    let mut bk = 0
    while bk < ca {
      let k_end = if bk + bs < ca { bk + bs } else { ca }
      let mut bj = 0
      while bj < cb {
        let j_end = if bj + bs < cb { bj + bs } else { cb }
        for i in bi..<i_end {
          let i_off = i * ca
          let o_off = i * cb
          for k in bk..<k_end {
            let aik = a[i_off + k]
            let k_off = k * cb
            for j in bj..<j_end {
              out[o_off + j] = out[o_off + j] + aik * b[k_off + j]
            }
          }
        }
        bj = bj + bs
      }
      bk = bk + bs
    }
    bi = bi + bs
  }
  out
}

///|
/// 分塊方陣乘法（塊邊長 bs ≥ 1，支援任意 n 含 n % bs != 0 尾塊）。
pub fn matmul_tiled(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
  bs : Int32,
) -> Array[Double] {
  matmul_tiled_rect(a, n, n, b, n, bs)
}

///|
/// `TypedOp` 分塊複合（將硬體 Tile 優化直接橋接至範疇5 核心算子代數）。
pub fn op_compose_tiled(f : TypedOp, g : TypedOp, bs : Int32) -> TypedOp {
  guard f.inn == g.out else { abort("op_compose_tiled: shape mismatch") }
  let a = @markov.contiguous_buf(f.m)
  let b = @markov.contiguous_buf(g.m)
  TypedOp(
    inn=g.inn,
    out=f.out,
    matmul_tiled_rect(a, f.out, f.inn, b, g.inn, bs),
  )
}

///|
/// T5-tile-1 分塊等值殘差：‖matmul_naive − matmul_tiled‖。
pub fn tile_residual(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
  bs : Int32,
) -> Double {
  mat_max_diff(matmul_naive(a, b, n), matmul_tiled(a, b, n, bs))
}

///|
/// PIM bank 局部歸約（O(n) 單趟步長分配至 banks 個 bank，回傳部分和）。
pub fn pim_partial_sums(x : Array[Double], banks : Int32) -> Array[Double] {
  guard banks >= 1 else { abort("pim_partial_sums: banks must be >= 1") }
  let parts = Array::make(banks, 0.0)
  for i in 0..<x.length() {
    let b = i % banks
    parts[b] = parts[b] + x[i]
  }
  parts
}

///|
/// T5-pim-1(a) PIM 歸約等值殘差：|Σ partials − Σ x|。
pub fn pim_sum_residual(x : Array[Double], banks : Int32) -> Double {
  let parts = pim_partial_sums(x, banks)
  let mut s = 0.0
  for p in parts {
    s = s + p
  }
  let mut total = 0.0
  for v in x {
    total = total + v
  }
  (s - total).abs()
}

///|
/// T5-pim-1(b) PIM 搬運量：min(x_len, banks)。
pub fn pim_moves(x_len : Int32, banks : Int32) -> Int32 {
  if banks > x_len {
    x_len
  } else {
    banks
  }
}

///|
/// 朴素搬運量（所有操作數經匯流排搬運）。
pub fn naive_moves(x_len : Int32) -> Int32 {
  x_len
}
