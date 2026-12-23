///|
/// 邊緣預層（presheaf of distributions）與條件獨立黏合。
/// 對象 = 有限變數集（位元遮罩僅作變數集選擇子）；態射 = 邊緣化 restrict（預層反變）。
/// 編碼：緊密 rank 打包（見 kproduct.mbt (b)；緩衝 = 2^{|m|}、無洞）。
/// 定理：
///   T-pf-1 【預層定律】res_{N} ∘ res_{M→N} = res_{M→K}（限制結合）、res = id。
///   T-pf-2 【兩集黏合】相容邊緣（於交集一致）必可黏合；黏合公式
///          μ(x_M,x_N) = μ_M·μ_N / μ_∩ 產生【給定交集條件獨立】的唯一聯合，
///          其邊緣為 μ_M、μ_N；當原聯合即該 CI 耦合時復原原聯合。
///   T-pf-3 【CI 點黏合】μ_A、K_{B|A}、K_{C|A} → μ_{ABC}：邊緣復原且 I(B;C|A)=0。
///   T-pf-4 【非唯一】邊緣相容不決定聯合（奇偶族：相同成對邊緣、相異聯合）。
/// 成對以上的相容性（語境性、最小衝突核）由 `sheaf/vorobev.mbt` 完整判定。

///|
/// 邊緣限制：j（緊密打包於 mask_m）→ 緊密打包於 mask_n ⊆ mask_m 的邊緣。
pub fn restrict(j : Kernel, mask_m : Int32, mask_n : Int32) -> Kernel {
  if (mask_m | mask_n) != mask_m {
    abort("restrict: target mask must be a subset")
  }
  if j.rows != 1 || mask_size(mask_m) != j.cols {
    abort("restrict: joint must be rank-packed over mask_m")
  }
  let size = mask_size(mask_n)
  let out = Array::make(size, 0.0)
  for col in 0..<j.cols {
    let key = rank_of(expand_key(col, mask_m) & mask_n, mask_n)
    out[key] = out[key] + at(j, 0, col)
  }
  Kernel::flat(rows=1, cols=size, out)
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
    mask_size(mask_m) != mu_m.cols ||
    mask_size(mask_n) != mu_n.cols {
    abort("glue2: marginals must be rank-packed over their masks")
  }
  let mask_u = mask_m | mask_n
  let mask_i = mask_m & mask_n
  let mu_i = restrict(mu_m, mask_m, mask_i)
  let size = mask_size(mask_u)
  Kernel(rows=1, cols=size, fn(_, col) {
    let key = expand_key(col, mask_u)
    let pm = at(mu_m, 0, rank_of(key & mask_m, mask_m))
    let pn = at(mu_n, 0, rank_of(key & mask_n, mask_n))
    let pi = if mask_i == 0 {
      1.0
    } else {
      at(mu_i, 0, rank_of(key & mask_i, mask_i))
    }
    if pi > 1.0e-12 {
      pm * pn / pi
    } else {
      0.0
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
  if mu_a.rows != 1 || mask_size(mask_a) != mu_a.cols {
    abort("ci_glue: mu_a must be a rank-packed Dist over mask_a")
  }
  let rows_a = mask_size(mask_a)
  if kb.rows != rows_a ||
    kc.rows != rows_a ||
    kb.cols != mask_size(mask_b) ||
    kc.cols != mask_size(mask_c) {
    abort("ci_glue: kernels must be rank-encoded A→B and A→C")
  }
  if (mask_a & mask_b) != 0 || (mask_a & mask_c) != 0 || (mask_b & mask_c) != 0 {
    abort("ci_glue: masks must be disjoint")
  }
  let mask_u = mask_a | mask_b | mask_c
  let size = mask_size(mask_u)
  Kernel(rows=1, cols=size, fn(_, col) {
    let key = expand_key(col, mask_u)
    let ka = rank_of(key & mask_a, mask_a)
    let b = rank_of(key & mask_b, mask_b)
    let c = rank_of(key & mask_c, mask_c)
    at(mu_a, 0, ka) * at(kb, ka, b) * at(kc, ka, c)
  })
}
