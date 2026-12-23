///|
/// 條件化與解體（conditioning / disintegration）。
/// 給定 f: X → Y×Z（列編碼 col = y·|Z| + z）：
///   邊緣 g = π_Y ∘ f : X → Y；
///   條件核 h : X×Y → Z，h(x,y)(z) = f(x)(y,z) / g(x)(y)（g(x)(y)=0 處以均勻填補，屬零測集任意定義）。
/// 定理：
///   T-dis-1 重建：f = g(x)(y)·h(x,y)(z)（重建核 ≡ f，含零邊緣列之零測修正）。
///   T-dis-2 h 為列隨機核（條件化合法）。
///   T-dis-3 與貝氏公式一致：h 即後驗 P(z | x,y)。

///|
pub struct Disintegration {
  marginal : Kernel // X → Y
  given : Kernel // X×Y → Z
}

///|
/// 解體 f: X → Y×Z。z_size = |Z|（須整除 f.cols）。
pub fn disintegrate(f : Kernel, z_size : Int32) -> Disintegration {
  if z_size < 1 || f.cols % z_size != 0 {
    abort("disintegrate: |Z| must positively divide f.cols")
  }
  let y_size = f.cols / z_size
  let marg = Kernel(rows=f.rows, cols=y_size, fn(x, y) {
    let mut s = 0.0
    for zz in 0..<z_size {
      s = s + at(f, x, y * z_size + zz)
    }
    s
  })
  let given = Kernel(rows=f.rows * y_size, cols=z_size, fn(r, zz) {
    let x = r / y_size
    let y = r % y_size
    let m = at(marg, x, y)
    if m > 1.0e-12 {
      at(f, x, y * z_size + zz) / m
    } else {
      1.0 / z_size.to_double() // 零測集：均勻（任意但固定）約定
    }
  })
  Disintegration::{ marginal: marg, given, }
}

///|
/// 由 (邊緣, 條件) 重建聯合核：f'(x)(y,z) = g(x)(y)·h(x,y)(z)。
pub fn reconstruct(d : Disintegration, z_size : Int32) -> Kernel {
  let marg = d.marginal
  let given = d.given
  let y_size = marg.cols
  if given.rows != marg.rows * y_size || given.cols != z_size {
    abort("reconstruct: incompatible disintegration")
  }
  Kernel(rows=marg.rows, cols=y_size * z_size, fn(x, c) {
    let y = c / z_size
    let zz = c % z_size
    at(marg, x, y) * at(given, x * y_size + y, zz)
  })
}
