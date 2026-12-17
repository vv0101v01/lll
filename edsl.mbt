///|
/// ================================================================
/// eDSL —— 二十六種語法
/// ---------------------------------------------------------------
/// 結構連接詞（∘、⊗、⟨·,·⟩、Δ、!、swap、α）為公理層生成元（markov.mbt）；
/// 本層 26 種語法：20 種表達高階複雜邏輯（見證、條件化、查詢、序、ZDD、
/// c-component 分解、神經張量融合、幾何尾巴守恆……），6 種底層加速優化
/// （圖重寫、zero-copy 視圖、zero-copy 視圖重讀、zero-copy 共享捆綁、
/// 融合打包、tcore 不物化 FMA）。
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
/// 11 evolve(c,|Y|,n)     隨機餘代數迭代          coalgebra.mbt T-co-1..3
/// 12 det(|Y|, table)     確定性態射（古典片斷）  det.mbt       T-det-1..4
///
/// # 3 種高階（複雜結構：動態、遷移、反事實；第二輪擴充 eDSL +8+2 之 cat1 配額）
/// 15 reblanket(dag,add,u,w,v)  馬可夫毯動態重劃分  blanket.mbt   T-ca-4..6
/// 16 migrate(k,r0,c0,rows,cols) 零成本結構遷移態射 zerocopy.mbt T-zc-4
/// 17 twin(dag,cpds,s_mask,s_val) 干預截斷×反事實雙生圖 causal.mbt T-cf-1..4
///
/// # 4 種底層加速語法
/// 13 rewrite(expr)       圖重寫優化              rewrite.mbt   T-rw-1..3
/// 14 view(k, i)          zero-copy 行視圖        zerocopy.mbt  T-zc-1..3
/// 18 reinterpret(k,rows,cols) zero-copy 視圖重讀 zerocopy.mbt  T-zc-4
/// 19 zshare(env)         zero-copy 共享捆綁見證  iface.mbt     T-zc-5
///
/// # 2 種高階（第三輪：ZDD、c-component 分解；cat1 配額）
/// 20 zdd(n, masks)       零抑制二元決策圖建構    zdd.mbt       T-zdd-1..8
/// 21 cfactor(model)      c-component 分解殘差    ccfactor.mbt  T-cc-1..4
///
/// # 3 種（第四輪：神經張量融合層 NTF；cat1 為其核心張量歸屬，不另開範疇）
/// 22 e_ntf_fill(k,λ,ε,τ,δ)    自由能奇異值補全＋融合   ntf.mbt  T-ntf-1..5
/// 23 e_ntf_project(k, r)      正交投影儲存            ntf.mbt  T-ntf-3,4
/// 24 e_ntf_pack(k, q, bs)     分塊＋V128 融合打包（底層）ntf.mbt T-ntf-9
///
/// # 2 種（第七輪：幾何尾巴守恆、tcore 不物化）
/// 25 e_ntf_tail(k,…)          幾何尾巴 σ̂=cσ_rρ^j＋ρ 二分守恆  ntf_tail.mbt T-ntf-tail-1..4
/// 26 e_ntf_tcore(layer,x,y)   tcore 雙緩衝不物化 V128 FMA（底層）ntf_tcore.mbt T-ntf-tcore-1..4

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
/// ---------- 11. 隨機餘代數迭代（n 步行為） ----------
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

///|
/// ---------- 15. 馬可夫毯動態重劃分（增/刪邊 u→w 後 v 之新毯） ----------
pub fn reblanket(
  dag : Dag,
  add : Bool,
  u : Int32,
  w : Int32,
  v : Int32,
) -> Int32 {
  blanket(redivide_dag(dag, add, u, w), v)
}

///|
/// ---------- 16. 零成本結構遷移態射（共享緩衝之子視圖窗口） ----------
pub fn migrate(
  k : Kernel,
  r0 : Int32,
  c0 : Int32,
  rows : Int32,
  cols : Int32,
) -> Kernel {
  zslide(k, r0, c0, rows, cols)
}

///|
/// ---------- 17. 因果干預截斷與反事實孿生圖（雙生聯合） ----------
pub fn twin(
  dag : Dag,
  cpds : Array[Kernel],
  s_mask : Int32,
  s_val : Int32,
) -> Kernel {
  twin_joint(dag, cpds, s_mask, s_val)
}

///|
/// ---------- 18. zero-copy 視圖重讀（底層：reshape，零分配） ----------
pub fn reinterpret(k : Kernel, rows : Int32, cols : Int32) -> Kernel {
  zcast(k, rows, cols)
}

///|
/// ---------- 19. zero-copy 共享捆綁見證（底層：release→glue 同緩衝） ----------
pub fn zshare(env : Envelope) -> Bool {
  zshare_witness(env)
}

///|
/// ---------- 22. 自由能奇異值補全與融合（神經張量融合層） ----------
/// 自由能最小化自動補上奇異值（未觀測模態取容量先驗），再依 δ-截斷定
/// 恰當之張量網絡 bond 維度，產出可讀出之融合層句柄（T-ntf-1..5）。
pub fn e_ntf_fill(
  k : Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
  delta : Double,
) -> NtfLayer {
  ntf_fuse(k, lambda, eps, tau, delta)
}

///|
/// ---------- 23. 正交投影儲存（自由能學習後落到神經張量） ----------
/// 回傳 P = QᵀQ 之投影儲存張量（T-ntf-3：冪等、對稱、殘差正交；
/// rank(K) ≤ r 時無損，故 T-ntf-4 容量缺口歸零）。
pub fn e_ntf_project(k : Kernel, r : Int32) -> Kernel {
  let (store, _) = ntf_project_store(k, r)
  store
}

///|
/// ---------- 24. 融合打包（底層：Tile 分塊 + V128 f64x2 FMA） ----------
/// 回傳與 naive 投影之等值殘差（T-ntf-9；恆 < 1e-12）。
pub fn e_ntf_pack(k : Kernel, q : Kernel, bs : Int32) -> Double {
  block_project_residual(k, q, bs)
}

///|
/// ---------- 25. 幾何尾巴：σ̂_{r+j} = c·σ_r·ρ^j，ρ 由二分法守恆（高階） ----------
/// 回傳 (ρ, 下溢截斷長度 J, 守恆殘差)；守恆目標為被 δ-截斷切掉的觀測尾能量
/// Σ_{i≥r} σ_i²（T-ntf-tail-1..4）。
pub fn e_ntf_tail(
  k : Kernel,
  lambda : Double,
  eps : Double,
  tau : Double,
  delta : Double,
  c : Double,
  uf : Double,
) -> (Double, Int32, Double) {
  let sp = svd_small(k, 64)
  let sigma = ntf_spectrum_prime(sp, lambda, eps, tau)
  let r = bond_choose(sigma, delta)
  let cap = sigma.length() - r
  let tail = geo_tail_build(sigma, r, c, uf, 96, cap)
  let a = tail.c * tail.sigma_r
  (tail.rho, tail.j_max, geo_conservation_residual(a, tail.rho, tail.target))
}

///|
/// ---------- 26. tcore 打包不物化 FMA（底層：雙緩衝＋V128） ----------
/// 回傳 (不物化二次型與物化參考之等值殘差, 搬運流量比)。
/// 全程只讀打包因式緩衝，rows×cols 之張量從未物化（T-ntf-tcore-1..4）。
pub fn e_ntf_tcore(
  layer : NtfLayer,
  x : Array[Double],
  y : Array[Double],
) -> (Double, Double) {
  let t = tcore_pack(layer)
  (tcore_quad_residual(t, layer, x, y), tcore_traffic_ratio(t))
}

///|
/// eDSL 總數匯出（= 26 = 20 高階 + 6 底層）。
pub fn edsl_export() -> Int32 {
  26
}

///|
/// ---------- 20. 零抑制二元決策圖（ZDD） ----------
/// 由遮罩列表建集合族；回傳 (根節點 id, 族大小)。
pub fn zdd(n : Int32, masks : Array[Int32]) -> (Int32, Int32) {
  let z = zdd_new(n)
  let r = zdd_of_masks(z, masks)
  (r, zdd_count(z, r))
}

///|
/// ---------- 21. c-component 分解（Tian–Pearl c-factorization） ----------
/// 以觀測邊際與 c-因子乘積之最大差回傳。
pub fn cfactor(m : SmModel) -> Double {
  c_factorization_residual(m)
}
