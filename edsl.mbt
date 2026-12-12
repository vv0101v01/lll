///|
/// ================================================================
/// eDSL —— 十四種語法
/// ---------------------------------------------------------------
/// 結構連接詞（∘、⊗、⟨·,·⟩、Δ、!、swap、α）為公理層生成元（markov.mbt）；
/// 本層新增 14 種語法：12 種表達高階複雜邏輯（見證、條件化、查詢、序……），
/// 2 種底層加速優化（圖重寫、zero-copy 視圖）。
///
/// # 12 種高階邏輯語法 → 語意模組 → 定理
///  1 dagger(f, μ)        貝氏反演 †            bayes.mbt     T-bayes-1..4
///  2 dis(f, |Z|)         條件化與解體           conditional   T-dis-1..3
///  3 ae(f, g, μ)         幾乎處等 =_μ           ae.mbt        T-ae-1..4
///  4 glue(...)           條件獨立黏合（預層）    presheaf.mbt  T-pf-2,3
///  5 query(dag,v,w,S)    因果馬可夫毯查詢        blanket.mbt   T-ca-1..3
///  6 order(e1, e2)       布萊克威爾序 ⪯         blackwell.mbt T-bl-1..4
///  7 indep(μ, ν)         柯爾莫哥洛夫乘積 ⊗     kproduct.mbt  T-kp-1..4
///  8 lift(f, ν_P)        參數化強制子 strength   param.mbt     T-par-1..4
///  9 fiberwise(F, G)     狀態索引逐纖維複合      indexed.mbt   T-idx-1
/// 10 lens(s,a,get,put)   貝氏透鏡 introduction   indexed.mbt   T-lens-1..3
/// 11 evolve(c,|Y|,n)     隨機煤炭數迭代          coalgebra.mbt T-co-1..3
/// 12 det(|Y|, table)     確定性態射（古典片斷）  det.mbt       T-det-1..4
///
/// # 2 種底層加速語法
/// 13 rewrite(expr)       圖重寫優化              rewrite.mbt   T-rw-1..3
/// 14 view(k, i)          zero-copy 行視圖        zerocopy.mbt  T-zc-1..3

///|
/// ---------- 1. 貝氏反演 † ----------
pub fn dagger(f : Kernel, mu : Kernel) -> Kernel {
  bayes(f, mu)
}

///|
/// ---------- 2. 條件化與解體 ----------
pub fn dis(f : Kernel, z_size : Int32) -> Disintegration {
  disintegrate(f, z_size)
}

///|
/// ---------- 3. 幾乎處等 ----------
pub fn ae(f : Kernel, g : Kernel, mu : Kernel) -> Bool {
  ae_eq(f, g, mu)
}

///|
/// ---------- 4. 條件獨立黏合 ----------
pub fn glue(
  mu_a : Kernel,
  mask_a : Int32,
  kb : Kernel,
  mask_b : Int32,
  kc : Kernel,
  mask_c : Int32,
) -> Kernel {
  ci_glue(mu_a, mask_a, kb, mask_b, kc, mask_c)
}

///|
/// ---------- 5. 因果查詢（d-分離） ----------
pub fn query(dag : Dag, v : Int32, w : Int32, s_mask : Int32) -> Bool {
  d_separate(dag, v, w, s_mask)
}

///|
/// ---------- 6. 布萊克威爾序（Some 皆殘差核驗） ----------
pub fn order(e1 : Kernel, e2 : Kernel) -> Kernel? {
  blackwell_le(e1, e2)
}

///|
/// ---------- 7. 柯爾莫哥洛夫乘積 ----------
pub fn indep(mu : Kernel, nu : Kernel) -> Kernel {
  kproduct(mu, nu)
}

///|
/// ---------- 8. 參數化強制子 ----------
pub fn lift(f : Kernel, nu_p : Dist) -> Kernel {
  strength(f, nu_p)
}

///|
/// ---------- 9. 狀態索引逐纖維複合 ----------
pub fn fiberwise(f : FiberMap, g : FiberMap) -> FiberMap {
  fiber_seq(f, g)
}

///|
/// ---------- 10. 貝氏透鏡 ----------
pub fn lens(s : Int32, a : Int32, get : Kernel, put : Kernel) -> Lens {
  mk_lens(s, a, get, put)
}

///|
/// ---------- 11. 隨機煤炭數迭代（n 步行為） ----------
pub fn evolve(c : Kernel, y_size : Int32, n : Int32) -> Kernel {
  behavior(c, y_size, n)
}

///|
/// ---------- 12. 確定性態射 ----------
pub fn det(y : Int32, table : Array[Int32]) -> Kernel {
  mk_det(y, table)
}

///|
/// ---------- 13. 圖重寫 ----------
pub fn rewrite(e : Expr) -> Expr {
  optimize(e)
}

///|
/// ---------- 14. zero-copy 視圖 ----------
pub fn view(k : Kernel, i : Int32) -> ZView {
  zrow(k, i)
}
