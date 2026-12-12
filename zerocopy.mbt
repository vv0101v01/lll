///|
/// zero-copy 視圖與就地核（eDSL 底層加速語法 2/2）。
/// 契約：所有視圖/就地函式【絕不複製】資料緩衝——以 physical_equal 與
/// 別名（aliasing）效應作可執行驗證。
/// 驗證：
///   T-zc-1 視圖別名：經 zrow/zset 寫入立即可見於原核（共享底層 Array）。
///   T-zc-2 compose_into 回傳同一緩衝物件（physical_equal），且數值 ≡ compose。
///   T-zc-3 mk_flat 直接採用呼叫者緩衝（同一 Array 物理對象）。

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
  ZView::{ buf: k.buf, off: i * k.cols, len: k.cols, stride: 1, }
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
