///|
/// ---------------- 範疇2：參數化雙範疇與重參數化 2-態射 ----------------
/// 物件：整數（基底大小）與參數 P。
/// 1-態射：參數化態射 (P; f)：f : X×P → Y×P（參數逐點保留）。
/// 2-態射 v : (P,f) ⇒ (Q,g)（重參數化方塊 / dinaturality）：
///     (id_Y ⊗ v)∘f = g∘(id_X ⊗ v)，v : P→Q 確定。
/// 定理：
///   T2-pd-1 恆等 2-態射（id_P 對任意 f 是 2-態射）。
///   T2-pd-2 2-態射垂直合成封閉：v : f⇒g、w : g⇒h ⟹ w∘v : f⇒h（方塊黏合）。
///   T2-pd-3 見證性：非交換方塊被殘差檢出（隨機反例）。

///|
pub(all) struct Param1 {
  x : Int32 // |X|
  y : Int32 // |Y|
  p : Int32 // |P|
  f : @markov.Kernel // (x*p) → (y*p)
}

///|
pub fn mk_param1(x : Int32, y : Int32, p : Int32, f : @markov.Kernel) -> Param1 {
  if x < 1 || y < 1 || p < 1 || f.rows != x * p || f.cols != y * p {
    abort("mk_param1: f must be (x*p)→(y*p)")
  }
  Param1::{ x, y, p, f, }
}

///|
/// 恆等參數化態射：f = id_{X×P}（取 x = y）。
pub fn param1_id(x : Int32, p : Int32) -> Param1 {
  mk_param1(x, x, p, @markov.idn(x * p))
}

///|
/// 重參數化 2-態射判定：v : (P,f) ⇒ (Q,g)（dinaturality 方塊交換）。
pub fn repar2(v : @markov.Kernel, f : Param1, g : Param1) -> Bool {
  if !@markov.is_deterministic(v) ||
    v.rows != f.p ||
    v.cols != g.p ||
    f.x != g.x ||
    f.y != g.y {
    return false
  }
  // (id_Y ⊗ v)∘f 與 g∘(id_X ⊗ v)：皆 X×P → Y×Q
  let lhs = @markov.compose(@markov.tensor(@markov.idn(g.y), v), f.f)
  let rhs = @markov.compose(g.f, @markov.tensor(@markov.idn(f.x), v))
  @markov.max_diff(lhs, rhs) <= 1.0e-9
}

///|
/// 2-態射殘差（供報告/測試）。
pub fn repar2_residual(v : @markov.Kernel, f : Param1, g : Param1) -> Double {
  if v.rows != f.p || v.cols != g.p || f.x != g.x || f.y != g.y {
    abort("repar2_residual: shape mismatch")
  }
  let lhs = @markov.compose(@markov.tensor(@markov.idn(g.y), v), f.f)
  let rhs = @markov.compose(g.f, @markov.tensor(@markov.idn(f.x), v))
  @markov.max_diff(lhs, rhs)
}

///|
/// 由同構參數重參數化：給定 v : P→Q 同構，g := (id⊗v)∘f∘(id⊗v⁻¹)。
/// 則 v : f ⇒ g 必成立（方塊由共軛自動交換）。
pub fn repar1_via(v : @markov.Kernel, f : Param1) -> Param1 {
  if !@markov.is_stochastic_iso(v) || v.rows != f.p || v.cols != f.p {
    abort("repar1_via: v must be a permutation of P")
  }
  let vinv = @markov.dagger_iso(v)
  let g = @markov.compose(
    @markov.compose(@markov.tensor(@markov.idn(f.y), v), f.f),
    @markov.tensor(@markov.idn(f.x), vinv),
  )
  mk_param1(f.x, f.y, f.p, g)
}
