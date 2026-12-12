///|
/// ---------------- 範疇3：自由能原理與主動推論 eDSL（16 種） ----------------
/// 13 種高階（每結構一語法）+ 3 種底層優化（e_scratch / e_logtab / e_sypack，
/// 實作見 perf.mbt，語法名於 edsl3_export 匯出）。
/// 馬可夫範疇公理基底：同 cat1/cat2（局部可執行公理套件，不公設 copy 自然性）。
/// 定理 T3-DSL1：e_precision(σ²) ≡ 1/σ² 與底層公式一致（eDSL ⇔ 直算）。

///|
/// e_vfe —— 變分自由能 F = KL(q‖post) − ln ν（依賴 @markov.Kernel）。
pub fn e_vfe(v : VarFree, q : @markov.Kernel, yy : Int32) -> Double {
  vfe(v, q, yy)
}

///|
/// e_surprise —— 驚奇度 I(x) = −ln p(x)。
pub fn e_surprise(p : @markov.Kernel, x : Int32) -> Double {
  surprisal(p, x)
}

///|
/// e_complex —— 複雜度 C = KL(q‖μ)。
pub fn e_complex(v : VarFree, q : @markov.Kernel) -> Double {
  complexity(v, q)
}

///|
/// e_gfe —— 預期自由能 G(a)（期望變分自由能）。
pub fn e_gfe(b : Fep, a : Int32) -> Double {
  g_expect(b, a)
}

///|
/// e_value —— 認知價值 V_e（資訊增益）。
pub fn e_value(b : Fep, a : Int32) -> Double {
  epistemic_value(b, a)
}

///|
/// e_precision —— 精度加權預測誤差 SWE(Γ,e) = eᵀΓe。
pub fn e_precision(gamma : Array[Double], e : Array[Double]) -> Double {
  swe(gamma, e)
}

///|
/// e_fisher —— 自然梯度步 F⁻¹g（高斯族費雪）。
pub fn e_fisher(sig2 : Double, g : Array[Double]) -> Array[Double] {
  natural_step(fisher_gaussian(0.0, sig2), g)
}

///|
/// e_ness —— 熵產生率 EPR（非平衡穩態不可逆性）。
pub fn e_ness(pi : @markov.Kernel, p : @markov.Kernel) -> Double {
  entropy_production_rate(pi, p)
}

///|
/// e_fp —— 福克—普朗克平穩殘差。
pub fn e_fp(rho : Array[Double], k : Double, d : Double, h : Double) -> Double {
  fp_stationary_residual(rho, k, d, h)
}

///|
/// e_gencoord —— 廣義運動座標重構殘差（導數樣本 → f(t)）。
pub fn e_gencoord(coeffs : Array[Double], t : Double) -> Double {
  motion_reconstruct_residual(coeffs, t)
}

///|
/// e_sync —— 同步映射搜索（同步 = 置換共軛判定）。
pub fn e_sync(p : @markov.Kernel, q : @markov.Kernel) -> Array[Int32]? {
  find_sync(p, q)
}

///|
/// e_pc —— 預測編碼收斂殘差（PC 迭代 vs 閉式後驗）。
pub fn e_pc(p : PCParams, y : Double, steps : Int32, rate : Double) -> Double {
  pc_convergence_residual(p, y, steps, rate)
}

///|
/// e_bethe —— 貝特自由能精確性殘差 |F_Bethe + ln Z|。
pub fn e_bethe(c : BetheChain) -> Double {
  bethe_exactness_residual(c)
}

///|
/// e_scratch —— 就地預分配循環（底層優化 1：scratch 複用，零 per-step 分配）。
pub fn e_scratch(a : Double, x : Array[Double], y : Array[Double]) -> Unit {
  axpy_into(a, x, y)
}

///|
/// e_logtab —— 對數查表（底層優化 2：預計算網格 + 線性插值）。
pub fn e_logtab(t : LogTab, x : Double) -> Double {
  logtab_eval(t, x)
}

///|
/// e_sypack —— 對稱半存儲 matvec（底層優化 3：packed 上三角）。
pub fn e_sypack(
  packed : Array[Double],
  n : Int32,
  x : Array[Double],
) -> Array[Double] {
  sypack_matvec(packed, n, x)
}

///|
/// eDSL 總數匯出（= 16 = 13 高階 + 3 底層）。
pub fn edsl3_export() -> Int32 {
  16
}
