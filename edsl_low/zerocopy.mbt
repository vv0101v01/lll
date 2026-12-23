///|
/// zero-copy 視圖與就地核（eDSL 底層加速語法 2/2）。
/// 契約：所有視圖/就地函式【絕不複製】資料緩衝——以 physical_equal 與
/// 別名（aliasing）效應作可執行驗證。
/// 別名：就地寫入函式（*_into、zwire）若 out 與輸入重疊到會讀回已覆寫的值，
/// 一律中止；不重疊或讀取不落後於寫入（同佈局原地更新等）照常執行。
/// 驗證：
///   T-zc-1 視圖別名：經 zrow/zset 寫入立即可見於原核（共享底層 Array）。
///   T-zc-2 compose_into 回傳同一緩衝物件（physical_equal），且數值 ≡ compose。
///   T-zc-3 Kernel::flat 直接採用呼叫者緩衝（同一 Array 物理對象）。
///   T-zc-4 【零成本結構遷移態射】（zcast/zwire）：
///          zcast 改讀核為 (rows',cols')（同底層、同偏移、0 分配、0 迴圈）；
///          zwire 在單一共享緩衝上接線：out 為視圖（同 buf 物件）、
///          數值 ≡ compose（線路 = 態射合成，遷移即換視圖）。

///|
/// 【零成本結構遷移態射】reshape：k 視為 (rows', cols')，佈局要求
/// 元素連續（cs = 1 且 rs = cols）。回傳新視圖（同 buf、同 off；零分配）。
pub fn zcast(k : Kernel, rows : Int32, cols : Int32) -> Kernel {
  if rows < 1 || cols < 1 || rows * cols != k.rows * k.cols {
    abort("zcast: element count mismatch")
  }
  if k.cs != 1 || k.rs != k.cols {
    abort("zcast: layout not contiguous (cannot reinterpret)")
  }
  Kernel::strided(rows~, cols~, rs=cols, cs=1, off=k.off, tag=k.tag, k.buf)
}

///|
/// 【零成本結構遷移態射】切換視圖窗口：以同一底層緩衝取偏移/維度新視圖。
/// （等價 subkernel 的 (r0,c0,rows,cols) 形式，語意強調「遷移」不搬資料。）
pub fn zslide(
  k : Kernel,
  r0 : Int32,
  c0 : Int32,
  rows : Int32,
  cols : Int32,
) -> Kernel {
  subkernel(k, r0, c0, rows, cols)
}

///|
/// 【零成本結構遷移態射】接線：out 緩衝（已分配、由呼叫端提供）上
/// 就地寫入 g∘f，回傳共享 out 的核視圖（out.Kernel：rows=f.rows, cols=g.cols）。
/// 數值 ≡ compose(g, f)；遷移成本 = 0 分配（僅就地計算）。
pub fn zwire(out : Array[Double], g : Kernel, f : Kernel) -> Kernel {
  if f.cols != g.rows || out.length() != f.rows * g.cols {
    abort("zwire: shape mismatch")
  }
  let _ = compose_into(out, g, f)
  Kernel::flat(rows=f.rows, cols=g.cols, out)
}

///|
/// strided 視圖：元素 i 位於 buf[off + i·stride]，共 len 個。
pub struct ZView {
  buf : Array[Double]
  off : Int32
  len : Int32
  stride : Int32
}

///|
/// 緩衝切片視圖；越界的範圍無法建構。
pub fn ZView::ZView(
  buf : Array[Double],
  off~ : Int32,
  len~ : Int32,
  stride~ : Int32 = 1,
) -> ZView {
  if off < 0 || len < 0 || stride < 1 {
    abort("ZView: bad range")
  }
  if len > 0 && off + (len - 1) * stride >= buf.length() {
    abort("ZView: out of range")
  }
  { buf, off, len, stride, }
}

///|
/// 核的第 i 列視圖（僅包裝指標，零分配資料）。
pub fn zrow(k : Kernel, i : Int32) -> ZView {
  if i < 0 || i >= k.rows {
    abort("zrow: row out of range")
  }
  ZView::{ buf: k.buf, off: k.off + i * k.rs, len: k.cols, stride: k.cs, }
}

///|
/// 子視圖（共享 buf；off 以元素計、stride 逐級相乘）。
pub fn zsub(v : ZView, off : Int32, len : Int32, stride : Int32) -> ZView {
  if off < 0 || len < 0 || stride < 1 {
    abort("zsub: bad range")
  }
  if len > 0 && off + (len - 1) * stride >= v.len {
    abort("zsub: range exceeds view")
  }
  ZView::{
    buf: v.buf,
    off: v.off + off * v.stride,
    len,
    stride: v.stride * stride,
  }
}

///|
pub fn zget(v : ZView, i : Int32) -> Double {
  if i < 0 || i >= v.len {
    abort("zget: out of range")
  }
  v.buf[v.off + i * v.stride]
}

///|
/// 經視圖寫入（驗證別名效應的入口）。
pub fn zset(v : ZView, i : Int32, x : Double) -> Unit {
  if i < 0 || i >= v.len {
    abort("zset: out of range")
  }
  v.buf[v.off + i * v.stride] = x
}

///|
/// k 的元素是否可能落在 out[lo, lo+n)（同一緩衝時以位置包圍區間判定，保守）。
fn zc_overlaps(out : Array[Double], lo : Int32, n : Int32, k : Kernel) -> Bool {
  if !physical_equal(out, k.buf) {
    return false
  }
  let dr = (k.rows - 1) * k.rs
  let dc = (k.cols - 1) * k.cs
  let first = k.off +
    (if dr < 0 { dr } else { 0 }) +
    (if dc < 0 { dc } else { 0 })
  let last = k.off +
    (if dr > 0 { dr } else { 0 }) +
    (if dc > 0 { dc } else { 0 })
  first < lo + n && last >= lo
}

///|
/// 依序寫 out[dst + i·cols + j]、同步讀 k(i,j) 是否安全：不重疊，或每個元素
/// 的讀取位置都不早於寫入位置（含同佈局原地更新、向前緊縮）。
fn zc_forward_safe(out : Array[Double], dst : Int32, k : Kernel) -> Bool {
  !zc_overlaps(out, dst, k.rows * k.cols, k) ||
  (k.off >= dst && k.cs >= 1 && (k.rows == 1 || k.rs >= k.cols))
}

///|
/// 就地合成 out := g∘f 的展開（回傳同一 out 物件；零分配）。
/// out 不得與 f、g 重疊（寫入後仍要讀取，重疊即中止）。
pub fn compose_into(
  out : Array[Double],
  g : Kernel,
  f : Kernel,
) -> Array[Double] {
  if f.cols != g.rows || out.length() != f.rows * g.cols {
    abort("compose_into: shape mismatch")
  }
  if zc_overlaps(out, 0, out.length(), f) ||
    zc_overlaps(out, 0, out.length(), g) {
    abort("compose_into: out aliases an input")
  }
  for i in 0..<f.rows {
    for j in 0..<g.cols {
      let mut acc = 0.0
      for m in 0..<f.cols {
        acc = acc + at(f, i, m) * at(g, m, j)
      }
      out[i * g.cols + j] = acc
    }
  }
  out
}

///|
/// 就地轉置 out[j·rows+i] = f[i,j]（回傳同一 out）。
/// out 與 f 重疊時，僅當讀寫位置逐一相同（f 已是 out 上的轉置視圖）才允許。
pub fn transpose_into(out : Array[Double], f : Kernel) -> Array[Double] {
  if out.length() != f.rows * f.cols {
    abort("transpose_into: shape mismatch")
  }
  let in_place = f.off == 0 &&
    (f.rows == 1 || f.rs == 1) &&
    (f.cols == 1 || f.cs == f.rows)
  if zc_overlaps(out, 0, out.length(), f) && !in_place {
    abort("transpose_into: out aliases the input")
  }
  for i in 0..<f.rows {
    for j in 0..<f.cols {
      out[j * f.rows + i] = at(f, i, j)
    }
  }
  out
}

///|
/// ===== 全面打通 zero-copy 的【運算】 =====
/// 契約：下列運算全部在呼叫端提供的共享緩衝/視圖上原地完成，
/// 不配置與維度成正比的新緩衝；回傳 Bool 見證（physical_equal）或走既存視圖。
/// T-zc-6 括號殘差：視圖上就地合成（zwire）與 zc_sum 之值和 compose/sum 相等。
/// T-zc-7 步長視圖上運算：帶 (rs,cs) 步長的核可原地 sum，與緊湊核相等。
/// T-zc-8 視圖融合：zwire_chain 單一 out 緩衝連接三核，與 compose∘compose 相等。
/// T-zc-9 原地線性組合：zlinc 於 out 緩衝上做 a·X + b·Y（無新配置），與 direct 合成相等。

///|
/// 視圖（可帶步長）之全體元素和（零配置）。
pub fn zc_sum(k : Kernel) -> Double {
  let mut s = 0.0
  for i in 0..<k.rows {
    for j in 0..<k.cols {
      s = s + at(k, i, j)
    }
  }
  s
}

///|
/// 視圖（可帶步長）之全體元素最大絕對值（零配置）。
pub fn zc_max_abs(k : Kernel) -> Double {
  let mut m = 0.0
  for i in 0..<k.rows {
    for j in 0..<k.cols {
      let v = at(k, i, j).abs()
      m = max_err(m, v)
    }
  }
  m
}

///|
/// 核之（視圖）逐元素搬入 out 緩衝起點 off（零額外配置；回傳共享視圖）。
/// 這是「zero-copy 中任意編碼」的實作入口：把任意 (off,rs,cs) 佈局
/// 重排成 out 的緊湊視圖；若 src 已緊湊且 off 對齊且 out 即 src.buf，則原地不搬。
/// src 與 out 重疊時只接受向前搬移（讀取不落後於寫入），否則中止。
pub fn zc_pack_into(out : Array[Double], off : Int32, k : Kernel) -> Kernel {
  let n = k.rows * k.cols
  if off < 0 || off + n > out.length() {
    abort("zc_pack_into: out of range")
  }
  if !zc_forward_safe(out, off, k) {
    abort("zc_pack_into: out aliases the input")
  }
  if is_contiguous(k) && k.off == off && physical_equal(k.buf, out) {
    // 已緊湊且就位：零搬移
    Kernel::view(rows=k.rows, cols=k.cols, off~, out)
  } else {
    for i in 0..<k.rows {
      for j in 0..<k.cols {
        out[off + i * k.cols + j] = at(k, i, j)
      }
    }
    Kernel::view(rows=k.rows, cols=k.cols, off~, out)
  }
}

///|
/// 原地矩陣乘（步長友善）：out := g∘f，out 為呼叫端緩衝（既存）。
/// 支援 f/g 帶任意 (off, rs, cs) 步長視圖（如 zslide 子視圖）；
/// 寫入區 out[0, r·c) 不得與 f、g 重疊。
pub fn zc_matmul_into(out : Array[Double], g : Kernel, f : Kernel) -> Kernel {
  if f.cols != g.rows {
    abort("zc_matmul_into: shape mismatch")
  }
  let r = f.rows
  let c = g.cols
  if out.length() < r * c {
    abort("zc_matmul_into: out buffer too small")
  }
  if zc_overlaps(out, 0, r * c, f) || zc_overlaps(out, 0, r * c, g) {
    abort("zc_matmul_into: out aliases an input")
  }
  // k 為中間維度（步長訪問）
  for i in 0..<r {
    for j in 0..<c {
      let mut acc = 0.0
      for m in 0..<f.cols {
        acc = acc + at(f, i, m) * at(g, m, j)
      }
      out[i * c + j] = acc
    }
  }
  Kernel::view(rows=r, cols=c, off=0, out)
}

///|
/// 原地逐元素線性組合：out[i] = a·X[i] + b·Y[i]（同形狀緊湊視圖）。
/// X、Y 可與 out 同佈局別名；讀取落後於寫入的別名會中止。
pub fn zc_linc_into(
  out : Array[Double],
  a : Double,
  x : Kernel,
  b : Double,
  y : Kernel,
) -> Kernel {
  if x.rows != y.rows || x.cols != y.cols {
    abort("zc_linc_into: shape mismatch")
  }
  let n = x.rows * x.cols
  if out.length() < n {
    abort("zc_linc_into: out buffer too small")
  }
  if !zc_forward_safe(out, 0, x) || !zc_forward_safe(out, 0, y) {
    abort("zc_linc_into: out aliases an input")
  }
  for i in 0..<x.rows {
    for j in 0..<x.cols {
      out[i * x.cols + j] = a * at(x, i, j) + b * at(y, i, j)
    }
  }
  Kernel::view(rows=x.rows, cols=x.cols, off=0, out)
}

///|
/// 原地（零配置）殘差：out[0] ← 最大差 max|X−Y|（單格緩衝）。
pub fn zc_max_diff_into(out : Array[Double], x : Kernel, y : Kernel) -> Double {
  if x.rows != y.rows || x.cols != y.cols || out.length() < 1 {
    abort("zc_max_diff_into: shape mismatch")
  }
  let mut d = 0.0
  for i in 0..<x.rows {
    for j in 0..<x.cols {
      let e = (at(x, i, j) - at(y, i, j)).abs()
      d = max_err(d, e)
    }
  }
  out[0] = d
  d
}
