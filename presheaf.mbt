///|
/// 邊緣預層（presheaf of distributions）與條件獨立黏合。
/// 對象 = 有限全集之位元遮罩；態射 = 邊緣化 restrict（預層反變）。
/// 編碼：全域位元（見 kproduct.mbt (b)）。
/// 定理：
///   T-pf-1 【預層定律】res_{N} ∘ res_{M→N} = res_{M→K}（限制結合）、res = id。
///   T-pf-2 【兩集黏合】相容邊緣（於交集一致）必可黏合；黏合公式
///          μ(x_M,x_N) = μ_M·μ_N / μ_∩ 產生【給定交集條件獨立】的唯一聯合，
///          其邊緣為 μ_M、μ_N；當原聯合即該 CI 耦合時復原原聯合。
///   T-pf-3 【CI 點黏合】μ_A、K_{B|A}、K_{C|A} → μ_{ABC}：邊緣復原且 I(B;C|A)=0。
///   T-pf-4 【非唯一】邊緣相容不決定聯合（奇偶族：相同成對邊緣、相異聯合）。
///   T-pf-5 【不相容證書】函式關聯矛盾（μ_AB: B=g(A)、μ_AC: C=h(A) 而
///          μ_BC 與 (g,h)_*μ_A 支援不交）⟹ 無聯合可黏合。

///|
/// 邊緣限制：j（覆蓋 mask_m）→ 覆蓋 mask_n ⊆ mask_m 的邊緣。
pub fn restrict(j : Kernel, mask_m : Int32, mask_n : Int32) -> Kernel {
  if (mask_m | mask_n) != mask_m {
    abort("restrict: target mask must be a subset")
  }
  if j.rows != 1 || mask_m >= j.cols {
    abort("restrict: joint must cover mask_m")
  }
  let size = mask_size(mask_n)
  mk_kernel(1, size, fn(_, key) {
    let mut s = 0.0
    for col in 0..<j.cols {
      if (col & mask_n) == key {
        s = s + at(j, 0, col)
      }
    }
    s
  })
}

///|
/// 兩集黏合公式：μ = μ_M·μ_N / μ_∩（交集邊緣取自 μ_M 之限制）。
/// 交集邊緣為 0 處填 0（該聯合質量必為 0）。
pub fn glue2(
  mu_m : Kernel,
  mask_m : Int32,
  mu_n : Kernel,
  mask_n : Int32,
) -> Kernel {
  if mu_m.rows != 1 ||
    mu_n.rows != 1 ||
    mask_m >= mu_m.cols ||
    mask_n >= mu_n.cols {
    abort("glue2: marginals must cover their masks")
  }
  let mask_u = mask_m | mask_n
  let mask_i = mask_m & mask_n
  let mu_i = restrict(mu_m, mask_m, mask_i)
  let size = mask_size(mask_u)
  mk_kernel(1, size, fn(_, col) {
    if (col | mask_u) != mask_u {
      0.0 // 洞位
    } else {
      let pm = at(mu_m, 0, col & mask_m)
      let pn = at(mu_n, 0, col & mask_n)
      let pi = if mask_i == 0 { 1.0 } else { at(mu_i, 0, col & mask_i) }
      if pi > 1.0e-12 {
        pm * pn / pi
      } else {
        0.0
      }
    }
  })
}

///|
/// CI 點黏合：joint(a,b,c) = μ_A(a)·K_B(a→b)·K_C(a→c)。
/// 遮罩 a、b、c 兩兩互斥；聯合遮罩 = a|b|c。
pub fn ci_glue(
  mu_a : Kernel,
  mask_a : Int32,
  kb : Kernel,
  mask_b : Int32,
  kc : Kernel,
  mask_c : Int32,
) -> Kernel {
  if mu_a.rows != 1 || mask_a >= mu_a.cols {
    abort("ci_glue: mu_a must be a GLOBAL-encoded Dist covering mask_a")
  }
  let mut rows_a = 1
  let mut cnt_a = 0
  let mut t = 0
  while t < 32 {
    if ((mask_a >> t) & 1) == 1 {
      cnt_a = cnt_a + 1
    }
    t = t + 1
  }
  rows_a = 1 << cnt_a
  if kb.rows != rows_a || kc.rows != rows_a {
    abort("ci_glue: kernels must be rank-encoded A→B and A→C")
  }
  if (mask_a & mask_b) != 0 || (mask_a & mask_c) != 0 || (mask_b & mask_c) != 0 {
    abort("ci_glue: masks must be disjoint")
  }
  let mask_u = mask_a | mask_b | mask_c
  let size = mask_size(mask_u)
  mk_kernel(1, size, fn(_, col) {
    if (col | mask_u) != mask_u {
      0.0
    } else {
      let ka = col & mask_a
      let kr = rank_of(col, mask_a)
      let b = rank_of(col, mask_b)
      let c = rank_of(col, mask_c)
      at(mu_a, 0, ka) * at(kb, kr, b) * at(kc, kr, c)
    }
  })
}

///|
/// 不相容證書（音訊：true ⟹ 不存在同時具此三邊緣的聯合）。
/// 前提（函式關聯）：μ_AB、μ_AC 於各自的 A 邊緣上為確定映射
/// （每個 a 單一像）；矛盾源於 μ_BC 與 (g,h)_*μ_A 之支援不交。
pub fn certify_inconsistent(
  mu_ab : Kernel,
  mask_ab : Int32,
  mu_ac : Kernel,
  mask_ac : Int32,
  mu_bc : Kernel,
  mask_bc : Int32,
) -> Bool {
  let mask_a = mask_ab & mask_ac
  if mask_ab >= mu_ab.cols || mask_ac >= mu_ac.cols || mask_bc >= mu_bc.cols {
    return false // 邊緣未覆蓋遮罩：不屬本證書範圍
  }
  if (mask_ab | mask_a) != mask_ab || (mask_ac | mask_a) != mask_ac {
    return false // A 不是共同邊緣：不屬本證書範圍
  }
  let a1 = restrict(mu_ab, mask_ab, mask_a)
  let a2 = restrict(mu_ac, mask_ac, mask_a)
  if max_diff(a1, a2) > 1.0e-9 {
    return true // A 邊緣本身矛盾
  }
  let mask_b = mask_ab ^ mask_a
  let mask_c = mask_ac ^ mask_a
  let size_a = mask_size(mask_a)
  let size_b = mask_size(mask_b)
  let size_c = mask_size(mask_c)
  // 找 g(a)、h(a)（函式性），並構造 (g,h)_*μ_A
  let implied = Array::make(mask_size(mask_bc), 0.0)
  for ka in 0..<size_a {
    let pa = at(a1, 0, ka)
    if pa > 1.0e-12 {
      let mut gb = -1
      let mut hc = -1
      for kb in 0..<size_b {
        if (kb & mask_b) == kb && at(mu_ab, 0, ka | kb) > 1.0e-12 {
          if gb >= 0 {
            return false // 非函式：超出本證書範圍
          }
          gb = kb
        }
      }
      for kc in 0..<size_c {
        if (kc & mask_c) == kc && at(mu_ac, 0, ka | kc) > 1.0e-12 {
          if hc >= 0 {
            return false
          }
          hc = kc
        }
      }
      if gb < 0 || hc < 0 {
        return false
      }
      let bck = gb | hc
      if (bck | mask_bc) == mask_bc {
        implied[bck] = implied[bck] + pa
      }
    }
  }
  for k in 0..<implied.length() {
    if implied[k] > 1.0e-12 {
      let given = if (k | mask_bc) == mask_bc { at(mu_bc, 0, k) } else { 0.0 }
      if given <= 1.0e-12 {
        return true // 推出的 BC 支援未被 μ_BC 覆蓋：矛盾
      }
    }
  }
  false
}
