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
pub struct Param1 {
  x : Int32 // |X|
  y : Int32 // |Y|
  p : Int32 // |P|
  f : @markov.Kernel // (x*p) → (y*p)
}

///|
pub fn Param1::Param1(f : @markov.Kernel, p~ : Int32) -> Param1 {
  if p < 1 || f.rows % p != 0 || f.cols % p != 0 {
    abort("Param1: f must be X×P → Y×P")
  }
  { x: f.rows / p, y: f.cols / p, p, f, }
}

///|
/// 恆等參數化態射：f = id_{X×P}（取 x = y）。
pub fn param1_id(x : Int32, p : Int32) -> Param1 {
  Param1(@markov.idn(x * p), p~)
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
  repar2_residual(v, f, g) <= 1.0e-9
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
  Param1(g, p=f.p)
}
