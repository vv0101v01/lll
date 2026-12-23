///|
/// ================================================================
/// T-hctx 層級上下文定理的可執行檢查
/// ---------------------------------------------------------------
/// T-hctx-5 靜態形態保義
/// T-hctx-9 上下文黏合與視圖一致性
/// ================================================================

///|
/// T-hctx-5：靜態形態保義
pub fn t_hctx_5_check() -> Bool {
  // (1) 零成本重編碼：同一緩衝、逐位觀測不變
  let buf = Array::make(12, 0.0)
  for i in 0..<12 {
    buf[i] = (i + 1).to_double() * 0.5
  }
  let k = @markov.Kernel::flat(rows=3, cols=4, buf)
  let k2 = @edsl_low.recode_zero_copy(k, 3, 4, 7)
  if !physical_equal(k.buf, k2.buf) {
    return false
  }
  for i in 0..<3 {
    for j in 0..<4 {
      if @markov.at(k, i, j) != @markov.at(k2, i, j) {
        return false
      }
    }
  }
  // (2) BSR 殘差小：4×4 稠密 → BSR → matvec ≡ 稠密 matvec
  let full = Array::make(16, 0.0)
  for i in 0..<16 {
    full[i] = (i * 7 % 5).to_double() * 0.25 - 0.4
  }
  let b = @edsl_low.Bsr(full, n=4, block=2)
  let x = [1.0, -2.0, 0.5, 3.0]
  let y1 = @edsl_low.bsr_matvec(b, x)
  for i in 0..<4 {
    let mut acc = 0.0
    for j in 0..<4 {
      acc = acc + full[i * 4 + j] * x[j]
    }
    if !((y1[i] - acc).abs() <= 1.0e-12) {
      return false
    }
  }
  true
}

///|
/// T-hctx-9：上下文黏合與視圖一致性
fn t_hctx_9_view_get(t : Array[Double]) -> Array[Double] {
  [t[0], t[2], t[1], t[3]]
}

///|
fn t_hctx_9_view_put(a : Array[Double]) -> Array[Double] {
  [a[0], a[2], a[1], a[3]]
}

///|
pub fn t_hctx_9_check() -> Bool {
  // (1) fn_restrict：V ⊆ U，原長度、洞位 0、保留位相等
  let v = [0.4, 0.3, 0.2, 0.5]
  let ru = fn_restrict(v, 7, 6)
  if ru.length() != 4 {
    return false
  }
  if ru[0] != 0.0 || ru[3] != 0.0 {
    return false
  }
  if !((ru[1] - 0.3).abs() <= 1.0e-15) || !((ru[2] - 0.2).abs() <= 1.0e-15) {
    return false
  }
  // (2) fn_glue 相容 → ok=true 且逐位符合（U 上取 su、V\\U 上取 sv）
  let su = [0.4, 0.3, 0.2, 0.0]
  let sv = [0.0, 0.3, 0.2, 0.5]
  let (g1, ok1) = fn_glue(su, 7, sv, 14)
  if !ok1 {
    return false
  }
  let want = [0.4, 0.3, 0.2, 0.5]
  for i in 0..<4 {
    if !((g1[i] - want[i]).abs() <= 1.0e-12) {
      return false
    }
  }
  // (3) 不相容 → ok=false（必須檢查 Bool；回傳陣列仍為同長）
  let sv2 = [0.0, 0.9, 0.2, 0.5]
  let (g2, ok2) = fn_glue(su, 7, sv2, 14)
  if ok2 {
    return false
  }
  if g2.length() != 4 {
    return false
  }
  // (4) 真正可逆視圖（2×2 轉置為對合）才驗透鏡律
  let x = [1.0, 2.0, 3.0, 4.0]
  let gx = t_hctx_9_view_get(x)
  let px = t_hctx_9_view_put(gx)
  for i in 0..<4 {
    if !((px[i] - x[i]).abs() <= 1.0e-15) {
      return false
    }
  }
  let a2 = [5.0, 6.0, 7.0, 8.0]
  let pa = t_hctx_9_view_put(a2)
  let gpa = t_hctx_9_view_get(pa)
  for i in 0..<4 {
    if !((gpa[i] - a2[i]).abs() <= 1.0e-15) {
      return false
    }
  }
  true
}
