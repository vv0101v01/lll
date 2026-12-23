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
///   T-pf-5 【不相容證書】函式關聯矛盾（μ_AB: B=g(A)、μ_AC: C=h(A) 而
///          μ_BC 與 (g,h)_*μ_A 支援不交）⟹ 無聯合可黏合。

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

///|
/// 不相容證書（音訊：true ⟹ 不存在同時具此三邊緣的聯合）。
/// 前提（函式關聯）：μ_AB、μ_AC 於各自的 A 邊緣上為確定映射
/// （每個 a 單一像）；矛盾源於 μ_BC 與 (g,h)_*μ_A 之支援不交。
/// 比較在 S = mask_bc ∩ (A∪B∪C) 上進行：mask_bc 之其餘變數先邊緣化。
pub fn certify_inconsistent(
  mu_ab : Kernel,
  mask_ab : Int32,
  mu_ac : Kernel,
  mask_ac : Int32,
  mu_bc : Kernel,
  mask_bc : Int32,
) -> Bool {
  let mask_a = mask_ab & mask_ac
  if mask_size(mask_ab) != mu_ab.cols ||
    mask_size(mask_ac) != mu_ac.cols ||
    mask_size(mask_bc) != mu_bc.cols {
    return false // 邊緣未緊密打包於其遮罩：不屬本證書範圍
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
  // 找 g(a)、h(a)（函式性），並構造 (g,h)_*μ_A 於 S 上之邊緣
  let mask_s = mask_bc & (mask_ab | mask_ac)
  let implied = Array::make(mask_size(mask_s), 0.0)
  for ka in 0..<size_a {
    let pa = at(a1, 0, ka)
    if pa > 1.0e-12 {
      let ga = expand_key(ka, mask_a)
      let mut gb = -1
      let mut hc = -1
      for kb in 0..<size_b {
        let key_b = expand_key(kb, mask_b)
        if at(mu_ab, 0, rank_of(ga | key_b, mask_ab)) > 1.0e-12 {
          if gb >= 0 {
            return false // 非函式：超出本證書範圍
          }
          gb = key_b
        }
      }
      for kc in 0..<size_c {
        let key_c = expand_key(kc, mask_c)
        if at(mu_ac, 0, rank_of(ga | key_c, mask_ac)) > 1.0e-12 {
          if hc >= 0 {
            return false
          }
          hc = key_c
        }
      }
      if gb < 0 || hc < 0 {
        return false
      }
      let si = rank_of((ga | gb | hc) & mask_s, mask_s)
      implied[si] = implied[si] + pa
    }
  }
  let have = restrict(mu_bc, mask_bc, mask_s)
  for k in 0..<implied.length() {
    if implied[k] > 1.0e-12 && at(have, 0, k) <= 1.0e-12 {
      return true // 推出的 BC 支援未被 μ_BC 覆蓋：矛盾
    }
  }
  false
}

///|
/// ===== 三空間特化（普適定理置換：T-pf-1..5 → 正交／對偶／商） =====
///   [正交空間] T-pf-6 `pf_orth_check`：邊緣約束之仿射投影 Π_M、Π_N
///     （補纖維均攤修正）為正交投影——對稱、冪等；glue2 為共同不動點。
///   [對偶空間] T-pf-7 `pf_dual_check`：限制–擴張配對
///     ⟨res_{M→N} j, g⟩ = ⟨j, E g⟩，三遮罩鏈上反序復原（反同態面）
///     與限制結合（functorial 錨）。
///   [商空間]   T-pf-8 `pf_quot_check`：黏合良定於邊緣商——同兩邊緣之
///     聯合給同一 glue2；glue2 為 CI 截面之回縮（冪等）；商纖維非單點
///     （奇偶兩聯合同邊緣而相異，黏合只取其一）。

///|
/// 邊緣約束仿射投影：j（全域 2^n rank 表）→ 滿 marg = target 之最近點
/// （補纖維均攤修正；`sub` 為變數遮罩，`target` 依 rank 編碼）。範疇4 的 IPFP 共用。
pub fn marg_project(
  j : Array[Double],
  sub : Int32,
  n : Int32,
  target : Array[Double],
) -> Array[Double] {
  let total = 1 << n
  let ssz = mask_size(sub)
  let marg = Array::make(ssz, 0.0)
  for t in 0..<total {
    let k = rank_of(t & sub, sub)
    marg[k] = marg[k] + j[t]
  }
  let fiber = total / ssz
  Array::makei(total, fn(t) {
    let k = rank_of(t & sub, sub)
    j[t] + (target[k] - marg[k]) / fiber.to_double()
  })
}

///|
/// 擴張：子遮罩表 → 全域表（沿缺席變數廣播）。
fn pf_broadcast(x : Array[Double], sub : Int32, full : Int32) -> Array[Double] {
  let total = mask_size(full)
  Array::makei(total, fn(t) { x[rank_of(expand_key(t, full) & sub, sub)] })
}

///|
/// T-pf-6 正交特化：投影對稱冪等 + glue2 共同不動點。
pub fn pf_orth_check() -> Bool {
  let mask_m = 0b011
  let mask_n = 0b110
  let mu_m = Kernel::flat(rows=1, cols=4, [0.25, 0.25, 0.25, 0.25])
  let mu_n = Kernel::flat(rows=1, cols=4, [0.25, 0.25, 0.25, 0.25])
  let g = glue2(mu_m, mask_m, mu_n, mask_n)
  let gt = Array::makei(8, fn(t) { at(g, 0, t) })
  let a = Array::makei(8, fn(t) { (t * 5 % 7).to_double() * 0.3 - 0.9 })
  let mut ok = true
  for sub in [mask_m, mask_n] {
    let target = if sub == mask_m {
      Array::makei(4, fn(k) { at(mu_m, 0, k) })
    } else {
      Array::makei(4, fn(k) { at(mu_n, 0, k) })
    }
    // 冪等 + 可行性（邊緣 = target）
    let pa = marg_project(a, sub, 3, target)
    let ppa = marg_project(pa, sub, 3, target)
    for t in 0..<8 {
      if (pa[t] - ppa[t]).abs() > 1.0e-12 || pa[t].is_nan() {
        ok = false
      }
    }
    let outside = 0b111 ^ sub
    let ssz = mask_size(sub)
    let marg = Array::make(ssz, 0.0)
    for t in 0..<8 {
      marg[rank_of(t & sub, sub)] = marg[rank_of(t & sub, sub)] + pa[t]
    }
    for k in 0..<ssz {
      if !((marg[k] - target[k]).abs() <= 1.0e-12) {
        ok = false
      }
    }
    // 變分正交：殘差 r = a − Πa 在纖維差方向為零（⊥ 切空間）
    for t in 0..<8 {
      let r0 = a[t] - pa[t]
      let r1 = a[t ^ outside] - pa[t ^ outside]
      if !((r0 - r1).abs() <= 1.0e-10) {
        ok = false
      }
    }
    // glue2 為共同不動點
    let pg = marg_project(gt, sub, 3, target)
    for t in 0..<8 {
      if !((pg[t] - gt[t]).abs() <= 1.0e-12) {
        ok = false
      }
    }
  }
  ok
}

///|
/// T-pf-7 對偶特化：限制–擴張配對與鏈反序。
pub fn pf_dual_check() -> Bool {
  let mask_k = 0b001
  let mask_n = 0b011
  let mask_m = 0b111
  let j = Kernel::flat(rows=1, cols=8, [
    0.05, 0.1, 0.15, 0.12, 0.18, 0.14, 0.16, 0.10,
  ])
  let g = Array::makei(4, fn(t) { (t * 5 % 6).to_double() * 0.4 - 0.9 })
  let h = Array::makei(2, fn(t) { (t * 7 % 5).to_double() * 0.5 - 0.8 })
  let mut ok = true
  // ⟨res j, g⟩ = ⟨j, E g⟩
  let rj = restrict(j, mask_m, mask_n)
  let eg = pf_broadcast(g, mask_n, mask_m)
  let mut lhs1 = 0.0
  for t in 0..<4 {
    lhs1 = lhs1 + at(rj, 0, t) * g[t]
  }
  let mut rhs1 = 0.0
  for t in 0..<8 {
    rhs1 = rhs1 + at(j, 0, t) * eg[t]
  }
  if !((lhs1 - rhs1).abs() <= 1.0e-12) {
    ok = false
  }
  // 三遮罩鏈：⟨res_{M→K} j, h⟩ = ⟨res_{M→N} j, E_{N←K} h⟩ = ⟨j, E_{M←K} h⟩
  let rk = restrict(j, mask_m, mask_k)
  let eh = pf_broadcast(h, mask_k, mask_n)
  let eeh = pf_broadcast(eh, mask_n, mask_m)
  let mut lhs2 = 0.0
  for t in 0..<2 {
    lhs2 = lhs2 + at(rk, 0, t) * h[t]
  }
  let mut mid = 0.0
  for t in 0..<4 {
    mid = mid + at(rj, 0, t) * eh[t]
  }
  let mut rhs2 = 0.0
  for t in 0..<8 {
    rhs2 = rhs2 + at(j, 0, t) * eeh[t]
  }
  if !((lhs2 - mid).abs() <= 1.0e-12) || !((lhs2 - rhs2).abs() <= 1.0e-12) {
    ok = false
  }
  // 限制結合（functorial 錨）
  let r2 = restrict(rj, mask_n, mask_k)
  if !(max_diff(r2, rk) <= 1.0e-12) {
    ok = false
  }
  ok
}

///|
/// T-pf-8 商特化：邊緣商良定 + CI 回縮 + 非單點纖維。
pub fn pf_quot_check() -> Bool {
  let mask_m = 0b011
  let mask_n = 0b110
  let mu_m = Kernel::flat(rows=1, cols=4, [0.25, 0.25, 0.25, 0.25])
  let mu_n = Kernel::flat(rows=1, cols=4, [0.25, 0.25, 0.25, 0.25])
  let j_ci = glue2(mu_m, mask_m, mu_n, mask_n)
  // 奇偶族：j± = norm(j_CI·(1 ± λχ))，χ = (−1)^{popcount}——同兩邊緣
  let lam = 0.4
  let chi = fn(t : Int32) -> Double {
    if t.popcnt() % 2 == 0 {
      1.0
    } else {
      -1.0
    }
  }
  let mk_parity = fn(sgn : Double) -> Kernel {
    let raw = Array::makei(8, fn(t) {
      at(j_ci, 0, t) * (1.0 + sgn * lam * chi(t))
    })
    let mut z = 0.0
    for v in raw {
      z = z + v
    }
    Kernel::flat(rows=1, cols=8, Array::makei(8, fn(t) { raw[t] / z }))
  }
  let j_plus = mk_parity(1.0)
  let j_minus = mk_parity(-1.0)
  let mut ok = true
  // (a) 邊緣保持：兩者之 M、N 邊緣 = μ
  if !(max_diff(restrict(j_plus, 0b111, mask_m), mu_m) <= 1.0e-12) {
    ok = false
  }
  if !(max_diff(restrict(j_plus, 0b111, mask_n), mu_n) <= 1.0e-12) {
    ok = false
  }
  if !(max_diff(restrict(j_minus, 0b111, mask_m), mu_m) <= 1.0e-12) {
    ok = false
  }
  if !(max_diff(restrict(j_minus, 0b111, mask_n), mu_n) <= 1.0e-12) {
    ok = false
  }
  // (a2) 商良定：同兩邊緣 → 同 glue2（j+ 與 j− 之邊緣餵入同結果）
  let g1 = glue2(
    restrict(j_plus, 0b111, mask_m),
    mask_m,
    restrict(j_plus, 0b111, mask_n),
    mask_n,
  )
  let g2 = glue2(
    restrict(j_minus, 0b111, mask_m),
    mask_m,
    restrict(j_minus, 0b111, mask_n),
    mask_n,
  )
  if !(max_diff(g1, g2) <= 1.0e-12) {
    ok = false
  }
  // (b) 回縮：glue2 作用於自身邊緣復原自身
  let back = glue2(
    restrict(j_ci, 0b111, mask_m),
    mask_m,
    restrict(j_ci, 0b111, mask_n),
    mask_n,
  )
  if !(max_diff(back, j_ci) <= 1.0e-12) {
    ok = false
  }
  // (c) 纖維非單點：奇偶兩聯合同邊緣而相異；黏合只取其一
  if !(max_diff(j_plus, j_minus) > 1.0e-6) {
    ok = false
  }
  if !(max_diff(j_ci, j_plus) > 1.0e-6) {
    ok = false
  }
  ok
}
