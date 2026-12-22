///|
/// zero-copy 視圖與就地核（eDSL 底層加速語法 2/2）。
/// 契約：所有視圖/就地函式【絕不複製】資料緩衝——以 physical_equal 與
/// 別名（aliasing）效應作可執行驗證。
/// 驗證：
///   T-zc-1 視圖別名：經 zrow/zset 寫入立即可見於原核（共享底層 Array）。
///   T-zc-2 compose_into 回傳同一緩衝物件（physical_equal），且數值 ≡ compose。
///   T-zc-3 mk_flat 直接採用呼叫者緩衝（同一 Array 物理對象）。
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
  Kernel::{ rows, cols, buf: k.buf, off: k.off, rs: cols, cs: 1, tag: k.tag, }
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
  mk_flat(f.rows, g.cols, out)
}

///|
/// strided 視圖：元素 i 位於 buf[off + i·stride]，共 len 個。
pub(all) struct ZView {
  buf : Array[Double]
  off : Int32
  len : Int32
  stride : Int32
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
/// 就地合成 out := g∘f 的展開（回傳同一 out 物件；零分配）。
pub fn compose_into(
  out : Array[Double],
  g : Kernel,
  f : Kernel,
) -> Array[Double] {
  if f.cols != g.rows || out.length() != f.rows * g.cols {
    abort("compose_into: shape mismatch")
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
pub fn transpose_into(out : Array[Double], f : Kernel) -> Array[Double] {
  if out.length() != f.rows * f.cols {
    abort("transpose_into: shape mismatch")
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
      if v > m || v.is_nan() {
        m = v
      }
    }
  }
  m
}

///|
/// 核之（視圖）逐元素搬入 out 緩衝起點 off（零額外配置；回傳共享視圖）。
/// 這是「zero-copy 中任意編碼」的實作入口：把任意 (off,rs,cs) 佈局
/// 重排成 out 的緊湊視圖；若 src 已緊湊且 off 對齊且 out 即 src.buf，則原地不搬。
pub fn zc_pack_into(out : Array[Double], off : Int32, k : Kernel) -> Kernel {
  let n = k.rows * k.cols
  if off < 0 || off + n > out.length() {
    abort("zc_pack_into: out of range")
  }
  if is_contiguous(k) && k.off == off && physical_equal(k.buf, out) {
    // 已緊湊且就位：零搬移
    mk_view(k.rows, k.cols, out, off)
  } else {
    for i in 0..<k.rows {
      for j in 0..<k.cols {
        out[off + i * k.cols + j] = at(k, i, j)
      }
    }
    mk_view(k.rows, k.cols, out, off)
  }
}

///|
/// 原地矩陣乘（步長友善）：out := g∘f，out 為呼叫端緩衝（既存）。
/// 支援 f/g 帶任意 (off, rs, cs) 步長視圖（如 zslide 子視圖）。
pub fn zc_matmul_into(out : Array[Double], g : Kernel, f : Kernel) -> Kernel {
  if f.cols != g.rows {
    abort("zc_matmul_into: shape mismatch")
  }
  let r = f.rows
  let c = g.cols
  if out.length() < r * c {
    abort("zc_matmul_into: out buffer too small")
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
  mk_view(r, c, out, 0)
}

///|
/// 原地逐元素線性組合：out[i] = a·X[i] + b·Y[i]（同形狀緊湊視圖）。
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
  for i in 0..<x.rows {
    for j in 0..<x.cols {
      out[i * x.cols + j] = a * at(x, i, j) + b * at(y, i, j)
    }
  }
  mk_view(x.rows, x.cols, out, 0)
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
      if e > d || e.is_nan() {
        d = e
      }
    }
  }
  out[0] = d
  d
}
