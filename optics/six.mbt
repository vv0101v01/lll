///|
/// ---------------- 範疇2：狀態索引範疇（光學纖維族） ----------------
/// FiberLens：索引 i 上的光學族 {L_i : S_i → A_i}（範疇1 Lens 為底）。
/// 定理：
///   T2-sx-1 逐點律：族殘差 = 各纖維殘差之最大值；合法族合成仍合法（逐點 lift）。
///   T2-sx-2 忘卻索引：纖維族逐點給出總空間透鏡的律（接 T2-gr-3）。

///|
pub(all) struct FiberLens {
  s : Array[Int32]
  a : Array[Int32]
  ls : Array[@markov.Lens] // ls[i] : s[i] → a[i]
}

///|
pub fn mk_fiber_lens(
  s : Array[Int32],
  a : Array[Int32],
  ls : Array[@markov.Lens],
) -> FiberLens {
  if s.length() != a.length() || s.length() != ls.length() || s.length() < 1 {
    abort("mk_fiber_lens: index sets must match and be non-empty")
  }
  for i in 0..<s.length() {
    if ls[i].s != s[i] || ls[i].a != a[i] {
      abort("mk_fiber_lens: lens shape must match fiber sizes")
    }
  }
  FiberLens::{ s, a, ls, }
}

///|
/// 族律殘差：max_i 三律殘差最大值（0 ⇔ 逐點合法）。
pub fn fiber_lens_residual(fl : FiberLens) -> Double {
  let mut m = 0.0
  for l in fl.ls {
    let r = lens_law_max(l)
    if r > m || r.is_nan() {
      m = r
    }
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
  FiberLens::{ s: f.s, a: g.a, ls, }
}
