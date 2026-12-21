///|
/// ================================================================
/// 範疇2 · 神經張量融合層 eDSL（自第四／七輪之 cat1 搬入）
/// ---------------------------------------------------------------
/// 神經張量網絡屬於範疇2：融合層 = 貝氏透鏡（get 讀出、put 寫回），
/// 其核心算子（自由能譜駐點、奇異值補全、正交投影儲存、幾何尾巴、
/// tcore 不物化 FMA）皆以透鏡的前向讀取與反向寫入表述。
///
/// # 5 種語法（22–26 原編號保留以便追溯）
/// 22 e_ntf_fill(k,λ,ε,τ,δ)    自由能奇異值補全＋融合   ntf.mbt        T-ntf-1..5
/// 23 e_ntf_project(k, r)      正交投影儲存              ntf.mbt        T-ntf-3,4
/// 24 e_ntf_pack(k, q, bs)     分塊＋V128 融合打包（底層）ntf.mbt        T-ntf-9
/// 25 e_ntf_tail(k,…)          幾何尾巴守恆              ntf_tail.mbt   T-ntf-tail-1..4
/// 26 e_ntf_tcore(layer,x,y)   tcore 不物化 FMA（底層）  ntf_tcore.mbt  T-ntf-tcore-1..4
///
/// 其中 #24、#26 為底層加速語法（與 root 之 rewrite/view 同屬底層配額）。

///|
/// ---------- 22. 自由能奇異值補全與融合（神經張量融合層） ----------
/// 自由能最小化自動補上奇異值（未觀測模態取容量先驗），再依 δ-截斷定
/// 恰當之張量網絡 bond 維度，產出可讀出之融合層句柄（T-ntf-1..5）。
pub fn e_ntf_fill(
  k : @markov.Kernel,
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
pub fn e_ntf_project(k : @markov.Kernel, r : Int32) -> @markov.Kernel {
  let (store, _) = ntf_project_store(k, r)
  store
}

///|
/// ---------- 24. 融合打包（底層：Tile 分塊 + V128 f64x2 FMA） ----------
/// 回傳與 naive 投影之等值殘差（T-ntf-9；恆 < 1e-12）。
pub fn e_ntf_pack(k : @markov.Kernel, q : @markov.Kernel, bs : Int32) -> Double {
  block_project_residual(k, q, bs)
}

///|
/// ---------- 25. 幾何尾巴：σ̂_{r+j} = c·σ_r·ρ^j，ρ 由二分法守恆（高階） ----------
/// 回傳 (ρ, 下溢截斷長度 J, 守恆殘差)；守恆目標為被 δ-截斷切掉的觀測尾能量
/// Σ_{i≥r} σ_i²（T-ntf-tail-1..4）。
pub fn e_ntf_tail(
  k : @markov.Kernel,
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
/// 範疇2 神經張量融合層 eDSL 計數（= 5：高階 3 + 底層 2）。
pub fn ntf_edsl_export() -> Int32 {
  5
}
