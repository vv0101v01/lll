///|
/// ---------------- 範疇2：狀態索引範疇（光學纖維族） ----------------
/// FiberLens：索引 i 上的光學族 {L_i : S_i → A_i}（範疇1 Lens 為底）。
/// 定理：
///   T2-sx-1 逐點律：族殘差 = 各纖維殘差之最大值；合法族合成仍合法（逐點 lift）。
///   T2-sx-2 忘卻索引：纖維族逐點給出總空間透鏡的律（接 T2-gr-3）。

///|
pub struct FiberLens {
  s : Array[Int32]
  a : Array[Int32]
  ls : Array[@markov.Lens] // ls[i] : s[i] → a[i]
  res : Double
}

///|
pub fn FiberLens::FiberLens(ls : Array[@markov.Lens]) -> FiberLens {
  if ls.length() < 1 {
    abort("FiberLens: index set must be non-empty")
  }
  let fl : FiberLens = {
    s: ls.map(l => l.s),
    a: ls.map(l => l.a),
    ls,
    res: 0.0,
  }
  { ..fl, res: fiber_lens_residual(fl), }
}

///|
/// 族律殘差：max_i 三律殘差最大值（0 ⇔ 逐點合法）。
pub fn fiber_lens_residual(fl : FiberLens) -> Double {
  let mut m = 0.0
  for l in fl.ls {
    let r = lens_law_max(l)
    m = @markov.max_err(m, r)
  }
  m
}

///|
/// 逐點垂直合成（要求 a_i = s′_i，且 get 確定——由 comp_lens 保證）。
pub fn fiber_lens_comp(f : FiberLens, g : FiberLens) -> FiberLens {
  if f.ls.length() != g.ls.length() {
    abort("fiber_lens_comp: index sets must match")
  }
  let n = f.ls.length()
  let ls = Array::makei(n, fn(i) { comp_lens(f.ls[i], g.ls[i]) })
  let fl : FiberLens = { s: f.s, a: g.a, ls, res: 0.0, }
  { ..fl, res: fiber_lens_residual(fl), }
}
