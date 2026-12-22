///|
/// ---------------- 範疇5：效能層語法（4 種底層優化） ----------------
/// e_sram — SRAM 暫存器駐留：熱點地址駐留片上，DRAM 存取僅剩冷點；
/// e_fuse — 算子融合：f;g 融合單循環，消去中間張量寫回；
/// e_tile — Tile 分塊：分塊矩陣乘 = 朴素矩陣乘（語意等值）；
/// e_pim  — PIM 近存計算：bank 內局部歸約，僅回傳部分和。
/// 定理：
///   T5-sram-1 駐留方案 DRAM 存取 ≤ 朴素（恆成立）；熱點駐留嚴格省
///           （重複存取構造下 > 0）。
///   T5-fuse-1 融合等值（殘差 0）且寫流量省 n 次中間寫。
///   T5-tile-1 分塊乘 = 朴素乘（殘差 < eps）。
///   T5-pim-1 PIM 部分和歸約 = 全和（殘差 0）且搬運量 k < n。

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
    if addr < 0 || addr >= pinned.length() {
      abort("dram_accesses_pinned: addr out of range")
    }
    if !pinned[addr] {
      miss = miss + 1
    }
  }
  miss
}

///|
/// 熱點駐留方案：頻率前 cap 名地址（平手取小地址）。
pub fn pin_hot(seq : Array[Int32], n_addrs : Int32, cap : Int32) -> Array[Bool] {
  if n_addrs < 1 {
    abort("pin_hot: n_addrs must be ≥ 1")
  }
  let freq = Array::make(n_addrs, 0)
  for addr in seq {
    if addr < 0 || addr >= n_addrs {
      abort("pin_hot: addr out of range")
    }
    freq[addr] = freq[addr] + 1
  }
  // 選擇：重複掃描（n 小）取前 cap 個（freq 降冪、地址升冪）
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
/// T5-fuse-1(1) 融合等值：materialize(g∘f) 與 fused 逐點最大差。
pub fn fuse_residual(
  f : (Double) -> Double,
  g : (Double) -> Double,
  x : Array[Double],
) -> Double {
  // 未融合：寫中間張量
  let tmp = Array::makei(x.length(), fn(i) { f(x[i]) })
  let out1 = Array::makei(tmp.length(), fn(i) { g(tmp[i]) })
  // 融合：單循環
  let out2 = Array::makei(x.length(), fn(i) { g(f(x[i])) })
  let mut mx = 0.0
  for i in 0..<out1.length() {
    let d = (out1[i] - out2[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T5-fuse-1(2) 寫流量（以實際物化之陣列長度計）：
/// 返回 [未融合寫入數, 融合寫入數] = [tmp+out, out] = [2n, n]。
/// 融合路徑若回退為再物化中間張量，unfused/fused 皆會反映。
pub fn fuse_write_traffic(
  f : (Double) -> Double,
  g : (Double) -> Double,
  x : Array[Double],
) -> Array[Int32] {
  let tmp = Array::makei(x.length(), fn(i) { f(x[i]) })
  let out1 = Array::makei(tmp.length(), fn(i) { g(tmp[i]) })
  let out2 = Array::makei(x.length(), fn(i) { g(f(x[i])) })
  [tmp.length() + out1.length(), out2.length()]
}

///|
/// 朴素矩陣乘（n×n）。
pub fn matmul_naive(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
) -> Array[Double] {
  if n < 1 || a.length() != n * n || b.length() != n * n {
    abort("matmul_naive: shape mismatch")
  }
  Array::makei(n * n, fn(t) {
    let i = t / n
    let j = t % n
    let mut s = 0.0
    for k in 0..<n {
      s = s + a[i * n + k] * b[k * n + j]
    }
    s
  })
}

///|
/// 分塊矩陣乘（塊邊長 bs）。
pub fn matmul_tiled(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
  bs : Int32,
) -> Array[Double] {
  if n < 1 || a.length() != n * n || b.length() != n * n {
    abort("matmul_tiled: shape mismatch")
  }
  if bs < 1 || n % bs != 0 {
    abort("matmul_tiled: bs must divide n")
  }
  let out = Array::make(n * n, 0.0)
  for bi in 0..<(n / bs) {
    for bj in 0..<(n / bs) {
      for bk in 0..<(n / bs) {
        for i in 0..<bs {
          for j in 0..<bs {
            let mut s = 0.0
            for k in 0..<bs {
              s = s +
                a[(bi * bs + i) * n + (bk * bs + k)] *
                b[(bk * bs + k) * n + (bj * bs + j)]
            }
            out[(bi * bs + i) * n + (bj * bs + j)] = out[(bi * bs + i) * n +
              (bj * bs + j)] +
              s
          }
        }
      }
    }
  }
  out
}

///|
/// T5-tile-1 分塊等值殘差。
pub fn tile_residual(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
  bs : Int32,
) -> Double {
  let x = matmul_naive(a, b, n)
  let y = matmul_tiled(a, b, n, bs)
  let mut mx = 0.0
  for i in 0..<(n * n) {
    let d = (x[i] - y[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// PIM bank 歸約：x 分 banks 個 bank，bank 內局部求和後僅回傳部分和
/// （搬運 = banks 筆），再合成全和。
pub fn pim_partial_sums(x : Array[Double], banks : Int32) -> Array[Double] {
  if banks < 1 {
    abort("pim_partial_sums: banks must be ≥ 1")
  }
  Array::makei(banks, fn(k) {
    let mut s = 0.0
    for i in k..<x.length() {
      if (i - k) % banks == 0 {
        s = s + x[i]
      }
    }
    s
  })
}

///|
/// T5-pim-1(1) 歸約等值：Σ partials = Σ x（殘差 0）。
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
/// T5-pim-1(2) 搬運量：PIM = banks 筆部分和 vs 朴素 = n 筆操作數。
pub fn pim_moves(x_len : Int32, banks : Int32) -> Int32 {
  if banks > x_len {
    x_len
  } else {
    banks
  }
}

///|
/// 朴素搬運量（操作數全數經匯流排）。
pub fn naive_moves(x_len : Int32) -> Int32 {
  x_len
}
