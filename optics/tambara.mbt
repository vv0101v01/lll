///|
/// ---------------- 範疇2：坦巴拉模組（Tambara module） ----------------
/// 對固定物件 D，函子 P(X) = X⊗D 配自然同構（分配律）
///     iso_{X,Y} : P(X⊗Y) ≅ P(X)⊗Y，iso = id_X ⊗ swap(Y,D)。
/// 定理：
///   T2-tm-1 iso 與其逆皆為恆等（同構性）。
///   T2-tm-2 自然性：對 g : Y→Y′，方塊交換 P(id⊗g)∘iso = (id⊗g)∘iso。

///|
/// iso_{x,y} : x*y*d → x*d*y（= id_x ⊗ swap(y,d)）。
pub fn tambara_iso(d : Int32, x : Int32, y : Int32) -> @markov.Kernel {
  if d < 1 || x < 1 || y < 1 {
    abort("tambara_iso: sizes must be >= 1")
  }
  @markov.tensor(@markov.idn(x), @markov.swap(y, d))
}

///|
/// 逆：x*d*y → x*y*d（= id_x ⊗ swap(d,y)）。
pub fn tambara_inv(d : Int32, x : Int32, y : Int32) -> @markov.Kernel {
  if d < 1 || x < 1 || y < 1 {
    abort("tambara_inv: sizes must be >= 1")
  }
  @markov.tensor(@markov.idn(x), @markov.swap(d, y))
}

///|
/// 自然性方塊殘差（在 y 方向、任意 g : y→y′）：
/// iso_{x,y′}∘(id_{x*y} ⊗ g)∘? …：以
///   lhs = iso_{x,y′} ∘ tensor(tensor(idn x, g), idn d)   [P(id⊗g) 後接 iso]
///   rhs = tensor(tensor(idn x, idn d), g) ∘ iso_{x,y}    [iso 後接 id⊗g]
/// （兩路皆 x*y*d → x*d*y′。）
pub fn tambara_natural_residual(
  d : Int32,
  x : Int32,
  y : Int32,
  g : @markov.Kernel,
) -> Double {
  if g.rows != y {
    abort("tambara_natural_residual: g must have domain y")
  }
  let yp = g.cols
  let lhs = @markov.compose(
    tambara_iso(d, x, yp),
    @markov.tensor(@markov.tensor(@markov.idn(x), g), @markov.idn(d)),
  )
  let rhs = @markov.compose(
    @markov.tensor(@markov.tensor(@markov.idn(x), @markov.idn(d)), g),
    tambara_iso(d, x, y),
  )
  @markov.max_diff(lhs, rhs)
}
