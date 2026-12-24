///|
/// ---------------- 範疇2：參數化光學（parameterized optics） ----------------
/// get : S×P → A；put : S×P×A → S×P（參數隨 put 演化 = 記憶）。
/// 定理：
///   T2-po-1 三律（以 S×P 為狀態的透鏡律，含參數位）。
///   T2-po-2 重參數化保律：參數同構 u : P≅P′ 光學化後三律殘差不變。

///|
pub struct ParamLens {
  s : Int32
  a : Int32
  p : Int32
  get : @markov.Kernel // (s*p) → a
  put : @markov.Kernel // (s*p*a) → (s*p)
  res : Double
}

///|
pub fn ParamLens::ParamLens(
  p~ : Int32,
  get~ : @markov.Kernel,
  put~ : @markov.Kernel,
) -> ParamLens {
  let a = get.cols
  if p < 1 ||
    get.rows % p != 0 ||
    put.rows != get.rows * a ||
    put.cols != get.rows {
    abort("ParamLens: need get : S×P → A and put : S×P×A → S×P")
  }
  let l : ParamLens = { s: get.rows / p, a, p, get, put, res: 0.0, }
  { ..l, res: popt_law_max(l), }
}

///|
/// GetPut 殘差：‖put∘⟨id, get⟩ − id_{S×P}‖。
pub fn p_law_getput(l : ParamLens) -> Double {
  getput_residual(l.put, l.get, l.s * l.p)
}

///|
/// PutGet 殘差：‖get∘put − π_A‖。
pub fn p_law_putget(l : ParamLens) -> Double {
  putget_residual(l.put, l.get, l.s * l.p, l.a)
}

///|
/// PutPut 殘差：put(put(x, a₁), a₂) = put(x, a₂)（x = (s,p)）。
pub fn p_law_putput(l : ParamLens) -> Double {
  putput_residual(l.put, l.s * l.p, l.a)
}

///|
/// 三律殘差最大值（0 ⇔ 合法）。
pub fn popt_law_max(l : ParamLens) -> Double {
  max3(p_law_getput(l), p_law_putget(l), p_law_putput(l))
}
