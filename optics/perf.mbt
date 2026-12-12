///|
/// ---------------- 範疇2：底層優化三件套（Cache Line / DMA / 雙緩衝） ----------------
/// T2-pf-1 Cache Line 命中率：行主序 vs stride 遊走的命中率可計算、可比較。
/// T2-pf-2 DMA 分段預取：分段 staging 與直接複製逐位元相等（等價性、無撕裂）。
/// T2-pf-3 雙緩衝區：front 寫入、swap 零拷貝切換（ping-pong 保持）。

///|
/// 遊走陣列（每元素 8 位元組）：前 window 條 line 為 LRU 窗口；
/// 回傳 (命中率, 未命中率)。
pub fn cl_stats(
  arr : Array[Double],
  lines : Int32,
  window : Int32,
) -> (Double, Double) {
  if lines < 1 || window < 1 {
    abort("cl_stats: lines/window must be >= 1")
  }
  if arr.length() < 1 {
    abort("cl_stats: empty walk (0/0 guard)")
  }
  let ring = Array::make(window, -1)
  let mut head = 0
  let mut hits = 0.0
  let mut misses = 0.0
  for v in arr {
    // v = 位元組位址（Double 表示）；所屬 line = (v/8)/lines
    let lid32 = (v / 8.0 / lines.to_double()).to_int()
    let mut hit = false
    for i in 0..<window {
      if ring[i] == lid32 {
        hit = true
      }
    }
    if hit {
      hits = hits + 1.0
    } else {
      misses = misses + 1.0
      ring[head] = lid32
      head = (head + 1) % window
    }
  }
  let total = hits + misses
  (hits / total, misses / total)
}

///|
/// DMA 分段預取模擬：src 的 [off, off+len) 經 staging 分段搬入 out。
/// 不變量：與直接複製逐元素相等（T2-pf-2）。
pub fn dma_stage(
  src : Array[Double],
  off : Int32,
  len : Int32,
  staging : Array[Double],
  stage_len : Int32,
) -> Array[Double] {
  if off < 0 || len < 0 || off + len > src.length() || stage_len < 1 {
    abort("dma_stage: bad range")
  }
  if staging.length() < stage_len {
    abort("dma_stage: staging buffer shorter than stage_len")
  }
  let out = Array::make(len, 0.0)
  let mut k = 0
  while k < len {
    let chunk = if len - k < stage_len { len - k } else { stage_len }
    // 1) DMA 填 staging
    for j in 0..<chunk {
      staging[j] = src[off + k + j]
    }
    // 2) CPU 自 staging 寫出（分段边界不撕裂：chunk 內原子完成）
    for j in 0..<chunk {
      out[k + j] = staging[j]
    }
    k = k + chunk
  }
  out
}

///|
/// 雙緩衝區（ping-pong）：front 為活躍面，swap 零拷貝切換。
pub(all) struct DblBuf {
  mut front : Array[Double]
  mut back : Array[Double]
}

///|
pub fn mk_dbl_buf(n : Int32) -> DblBuf {
  if n < 1 {
    abort("mk_dbl_buf: size must be >= 1")
  }
  DblBuf::{ front: Array::make(n, 0.0), back: Array::make(n, 0.0), }
}

///|
/// 只寫活躍面（zero-copy：不經由中轉陣列）。
pub fn write_active(b : DblBuf, i : Int32, v : Double) -> Unit {
  if i < 0 || i >= b.front.length() {
    abort("write_active: index out of range")
  }
  b.front[i] = v
}

///|
/// 零拷貝切換：front ⇄ back（僅交換引用）。
pub fn swap_buf(b : DblBuf) -> Unit {
  let t = b.front
  b.front = b.back
  b.back = t
}
