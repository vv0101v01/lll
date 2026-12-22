///|
/// 幾乎處等（equality almost everywhere）。
/// 給定先驗 μ: 1→X，f =_μ g ⇔ 對所有 μ(x) > 0 之 x，f(x) ≈ g(x)（逐列）。
/// 定理：
///   T-ae-1 =_μ 是等價關係（反身、對稱、傳遞性，於 ε 精度下）。
///   T-ae-2 f =_μ g ⟹ f_*μ = g_*μ（推前分佈相等——零測列不影響積分）。
///   T-ae-3 解體的零測約定差異只造成 a.e. 相等（與 conditional.mbt 交叉驗證）。
///   T-ae-4 確定態射之 copy 自然性恰於 μ--a.e. 有意義（接 law_copy_naturality）。

///|
/// a.e. 最大逐列差距（僅計 μ 支援上的列）；0 表示 a.e. 相等。
pub fn ae_gap(f : Kernel, g : Kernel, mu : Kernel) -> Double {
  if f.rows != g.rows || f.cols != g.cols || mu.rows != 1 || mu.cols != f.rows {
    abort("ae_gap: shape mismatch (mu : 1→X, f,g : X→Y)")
  }
  let mut d = 0.0
  for i in 0..<f.rows {
    if at(mu, 0, i) > 1.0e-12 {
      for j in 0..<f.cols {
        let e = (at(f, i, j) - at(g, i, j)).abs()
        if e > d || e.is_nan() {
          d = e
        }
      }
    }
  }
  d
}

///|
/// 幾乎處等判定。
pub fn ae_eq(f : Kernel, g : Kernel, mu : Kernel) -> Bool {
  ae_gap(f, g, mu) <= 1.0e-9
}
