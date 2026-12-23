///|
/// 柯爾莫哥洛夫乘積與資訊論（Kolmogorov product measure）。
/// 編碼統一（已廢除全域位元遮罩）：
///   (a) 主序乘積編碼（kproduct/marginal/mutual_info）：col = x·|Y| + y。
///   (b) 緊密 rank 打包（cond_mi/collect_marg 與 presheaf/blanket）：
///       變數集 m 之邊緣表索引 = rank_of(key, m)（升序變數序、無洞、
///       大小 = 2^{|m|} = mask_size(m)）；滿變數宇宙之聯合其
///       打包索引即位元序 col = Σ a_v·2^v（主序乘積 [2]^n）。
/// 定理：
///   T-kp-1 乘積邊緣：π_X(μ⊗ν) = μ、π_Y(μ⊗ν) = ν。
///   T-kp-2 KL 可加性：KL(μ⊗ν ‖ ρ⊗σ) = KL(μ‖ρ) + KL(ν‖σ)。
///   T-kp-3 鏈式法則：KL(p ‖ μ⊗ν) = KL(p_X ‖ μ) + KL(p ‖ p_X⊗ν)。
///   T-kp-4 獨立刻畫：I(X;Y) = 0 ⟺ p 為乘積測度。
///   T-kp-5 條件獨立刻畫：I(A;B|C) = 0 ⟺ A ⊥ B | C（遮罩版）。

///|
/// 獨立乘積 μ⊗ν: 1→X×Y（主序編碼 col = x·|Y| + y）。
pub fn kproduct(mu : Kernel, nu : Kernel) -> Kernel {
  if mu.rows != 1 || nu.rows != 1 {
    abort("kproduct: both inputs must be Dist")
  }
  Kernel(rows=1, cols=mu.cols * nu.cols, fn(_, c) {
    at(mu, 0, c / nu.cols) * at(nu, 0, c % nu.cols)
  })
}

///|
/// 邊緣化 j : 1→X×Y（x_size = |X|），which=0 取 X、which=1 取 Y。
pub fn marginal(j : Kernel, x_size : Int32, which : Int32) -> Kernel {
  if j.rows != 1 || x_size < 1 || j.cols % x_size != 0 {
    abort("marginal: shape mismatch")
  }
  let y_size = j.cols / x_size
  if which == 0 {
    Kernel(rows=1, cols=x_size, fn(_, a) {
      let mut s = 0.0
      for b in 0..<y_size {
        s = s + at(j, 0, a * y_size + b)
      }
      s
    })
  } else if which == 1 {
    Kernel(rows=1, cols=y_size, fn(_, b) {
      let mut s = 0.0
      for a in 0..<x_size {
        s = s + at(j, 0, a * y_size + b)
      }
      s
    })
  } else {
    abort("marginal: which must be 0 or 1")
  }
}

///|
/// KL 散度（0·log 0 = 0；p>0 而 q=0 時為 +∞）。
pub fn kl(p : Kernel, q : Kernel) -> Double {
  if p.rows != 1 || q.rows != 1 || p.cols != q.cols {
    abort("kl: shape mismatch")
  }
  let mut acc = 0.0
  for i in 0..<p.cols {
    let pi = at(p, 0, i)
    let qi = at(q, 0, i)
    if pi > 0.0 || pi.is_nan() {
      if qi <= 0.0 {
        return @double.infinity
      }
      acc = acc + pi * @math.ln(pi / qi)
    }
  }
  acc
}

///|
/// 熵 H(p) = −Σ p log p（自然對數；單位為奈特）。
pub fn entropy(p : Kernel) -> Double {
  if p.rows != 1 {
    abort("entropy: Dist required")
  }
  let mut acc = 0.0
  for i in 0..<p.cols {
    let pi = at(p, 0, i)
    if pi > 0.0 || pi.is_nan() {
      acc = acc - pi * @math.ln(pi)
    }
  }
  acc
}

///|
/// 互信息 I(X;Y) = KL(p ‖ p_X ⊗ p_Y)（j : 1→X×Y，x_size = |X|）。
pub fn mutual_info(j : Kernel, x_size : Int32) -> Double {
  let mx = marginal(j, x_size, 0)
  let my = marginal(j, x_size, 1)
  kl(j, kproduct(mx, my))
}

///|
/// 遮罩 m 的位元列表（升序）。
pub fn mask_bits(m : Int32) -> Array[Int32] {
  let out = Array::make(0, 0)
  let mut b = 0
  while b < 32 {
    if ((m >> b) & 1) == 1 {
      out.push(b)
    }
    b = b + 1
  }
  out
}

///|
/// 將遮罩 key（全局位元）轉為遮罩內 rank 打包索引
/// （供核/CPD 之 rank 編碼：rows/cols = 2^{|mask|}）。
pub fn rank_of(key : Int32, mask : Int32) -> Int32 {
  let mut r = 0
  let mut acc = 0
  let mut b = 0
  while b < 32 {
    if ((mask >> b) & 1) == 1 {
      if ((key >> b) & 1) == 1 {
        acc = acc + (1 << r)
      }
      r = r + 1
    }
    b = b + 1
  }
  acc
}

///|
/// 變數集遮罩 m 之緊密表大小：2^{|m|}（rank 打包；非全域位元編碼）。
pub fn mask_size(m : Int32) -> Int32 {
  if m < 0 {
    abort("mask_size: negative mask")
  }
  let k = m.popcnt()
  if k > 30 {
    abort("mask_size: too many variables")
  }
  1 << k
}

///|
/// 打包索引 t → 變數集遮罩 key（rank_of 之逆；升序變數序）。
pub fn expand_key(t : Int32, mask : Int32) -> Int32 {
  let mut key = 0
  let mut r = 0
  let mut b = 0
  while b < 32 {
    if ((mask >> b) & 1) == 1 {
      if ((t >> r) & 1) == 1 {
        key = key | (1 << b)
      }
      r = r + 1
    }
    b = b + 1
  }
  key
}

///|
/// 收集變數集 m 下的邊緣分佈（緊密 rank 打包：索引 = rank_of(col & m, m)）。
/// 要求 j 為 (低階變數宇宙) 主序乘積聯合：j.cols = 2^k、變數 = 位元 0..k−1。
pub fn collect_marg(j : Kernel, m : Int32) -> Array[Double] {
  if j.rows != 1 || m >= j.cols {
    abort("collect_marg: joint must cover the mask")
  }
  let out = Array::make(mask_size(m), 0.0)
  for col in 0..<j.cols {
    let key = rank_of(col & m, m)
    out[key] = out[key] + at(j, 0, col)
  }
  out
}

///|
/// 條件互信息 I(A;B|C)（遮罩互斥；j 須為覆蓋 union 之全域位元編碼聯合）。
pub fn cond_mi(
  j : Kernel,
  set_a : Int32,
  set_b : Int32,
  set_c : Int32,
) -> Double {
  if (set_a & set_b) != 0 || (set_a & set_c) != 0 || (set_b & set_c) != 0 {
    abort("cond_mi: masks must be disjoint")
  }
  if j.rows != 1 || (set_a | set_b | set_c) >= j.cols {
    abort("cond_mi: joint must cover the masks")
  }
  let mut p2 = 1
  while p2 < j.cols {
    p2 = p2 * 2
  }
  if p2 != j.cols {
    abort("cond_mi: cols must be a power of two")
  }
  let union = set_a | set_b | set_c
  let m_ac = set_a | set_c
  let m_bc = set_b | set_c
  let abc = collect_marg(j, union)
  let ac = collect_marg(j, m_ac)
  let bc = collect_marg(j, m_bc)
  let c_only = collect_marg(j, set_c)
  let mut acc = 0.0
  for idx in 0..<abc.length() {
    let pabc = abc[idx]
    if pabc > 0.0 || pabc.is_nan() {
      let key = expand_key(idx, union)
      let pac = tab_at(ac, rank_of(key & m_ac, m_ac))
      let pbc = tab_at(bc, rank_of(key & m_bc, m_bc))
      let pc = tab_at(c_only, rank_of(key & set_c, set_c))
      if pac <= 0.0 || pbc <= 0.0 || pc <= 0.0 {
        return @double.infinity
      }
      acc = acc + pabc * @math.ln(pabc * pc / (pac * pbc))
    }
  }
  acc
}

///|
fn tab_at(tab : Array[Double], key : Int32) -> Double {
  if key < 0 || key >= tab.length() {
    0.0
  } else {
    tab[key]
  }
}

///|
/// ===== 三空間特化（普適定理置換：T-kp-2..5 → 正交／對偶／商） =====
///   [正交空間] T-kp-6 `kp_orth_check`：乘積族的 I-投影——
///     KL(p‖μ⊗ν) = I(X;Y) + KL(p_X‖μ) + KL(p_Y‖ν)（正交分解恆等），
///     q* = p_X⊗p_Y 達到下界 I（I-投影極小）。
///   [對偶空間] T-kp-7 `kp_dual_check`：雙消去序鏈式望遠鏡同值
///     （X-先與 Y-先皆 = KL(p‖μ⊗ν)）＋ 條件互信息的期望配對形式
///     I(A;B|C) = E_A[KL(p_{BC|A}‖ p_{B|A}⊗p_{C|A})]。
///   [商空間]   T-kp-8 `kp_quot_check`：邊緣化（商映射）的 KL 縮性
///     DPI雙向成立；等號 ⟺ 乘積測度（商後相等 ⇔ 原為乘積）。

///|
/// T-kp-6 正交特化：I-投影分解 + 極小。
pub fn kp_orth_check() -> Bool {
  let p = Kernel::dist(6, fn(k) { [0.1, 0.2, 0.15, 0.25, 0.1, 0.2][k] })
  let mu = Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
  let nu = Kernel::dist(3, fn(y) { [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0][y] })
  let px = marginal(p, 2, 0)
  let py = marginal(p, 2, 1)
  let mut ok = true
  // 分解恆等（掃描多組 μ、ν）
  for mu2 in [mu, Kernel::dist(2, fn(x) { [0.6, 0.4][x] })] {
    for nu2 in [nu, Kernel::dist(3, fn(y) { [0.2, 0.5, 0.3][y] })] {
      let lhs = kl(p, kproduct(mu2, nu2))
      let rhs = mutual_info(p, 2) + kl(px, mu2) + kl(py, nu2)
      if (lhs - rhs).abs() > 1.0e-12 || lhs.is_nan() {
        ok = false
      }
    }
  }
  // q* = p_X⊗p_Y 達下界 I；且不大於任意 μ⊗ν
  let qstar = kproduct(px, py)
  let i0 = mutual_info(p, 2)
  if !((kl(p, qstar) - i0).abs() <= 1.0e-12) {
    ok = false
  }
  if !(kl(p, kproduct(mu, nu)) >= kl(p, qstar) - 1.0e-12) {
    ok = false
  }
  ok
}

///|
/// T-kp-7 對偶特化：雙鏈式望遠鏡 + 條件互信息配對。
pub fn kp_dual_check() -> Bool {
  let p = Kernel::dist(6, fn(k) { [0.1, 0.2, 0.15, 0.25, 0.1, 0.2][k] })
  let mu = Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
  let nu = Kernel::dist(3, fn(y) { [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0][y] })
  let px = marginal(p, 2, 0)
  let py = marginal(p, 2, 1)
  let total = kl(p, kproduct(mu, nu))
  // X-先：KL(p‖μ⊗ν) = KL(p_X‖μ) + KL(p‖p_X⊗ν)
  let path_x = kl(px, mu) + kl(p, kproduct(px, nu))
  // Y-先：KL(p‖μ⊗ν) = KL(p_Y‖ν) + KL(p‖μ⊗p_Y)
  let path_y = kl(py, nu) + kl(p, kproduct(mu, py))
  let mut ok = true
  if !((path_x - total).abs() <= 1.0e-12) {
    ok = false
  }
  if !((path_y - total).abs() <= 1.0e-12) {
    ok = false
  }
  if !((path_x - path_y).abs() <= 1.0e-12) {
    ok = false
  }
  // 條件互信息配對：I(A;B|C) = E_A KL(p_{BC|A}‖ p_{B|A}⊗p_{C|A})
  let mu_a = Kernel::dist(2, fn(a) { [0.4, 0.6][a] })
  let kb = Kernel(rows=2, cols=2, fn(a, b) { if a == b { 0.8 } else { 0.2 } })
  let kc = Kernel(rows=2, cols=2, fn(a, c) { if a == c { 0.7 } else { 0.3 } })
  // 星形 CI：j(a,b,c) = μ_A(a)·K_B(a→b)·K_C(a→c)
  let j = ci_glue(mu_a, 0b001, kb, 0b010, kc, 0b100)
  // 手算 E_A KL（主序：col = a + 2b + 4c；p(bc|a) = j(a,b,c)/p_A(a)）
  let mut pair = 0.0
  for a in 0..<2 {
    let pa = at(mu_a, 0, a)
    let mut zbc = 0.0
    for b in 0..<2 {
      for c in 0..<2 {
        zbc = zbc + at(j, 0, a + 2 * b + 4 * c)
      }
    }
    let pb = [0.0, 0.0]
    let pc = [0.0, 0.0]
    for b in 0..<2 {
      pb[b] = (at(j, 0, a + 2 * b) + at(j, 0, a + 2 * b + 4)) / zbc
    }
    for c in 0..<2 {
      pc[c] = (at(j, 0, a + 4 * c) + at(j, 0, a + 2 + 4 * c)) / zbc
    }
    let mut kl_a = 0.0
    for b in 0..<2 {
      for c in 0..<2 {
        let v = at(j, 0, a + 2 * b + 4 * c) / zbc
        if v > 0.0 {
          kl_a = kl_a + v * @math.ln(v / (pb[b] * pc[c]))
        }
      }
    }
    pair = pair + pa * kl_a
  }
  // cond_mi(x,y,z) = I(x;y|z)：配對面取 I(B;C|A)（= 手算 E_A KL）
  let cmi_bc = cond_mi(j, 0b010, 0b100, 0b001)
  if !((pair - cmi_bc).abs() <= 1.0e-12) || !(cmi_bc <= 1.0e-9) {
    ok = false
  }
  // 嚴格見證：星形 CI 下 I(A;B|C) > 0（A→B 之資訊在給定 C 後仍在）
  let cmi_ac = cond_mi(j, 0b001, 0b010, 0b100)
  if !(cmi_ac > 1.0e-6) {
    ok = false
  }
  ok
}

///|
/// T-kp-8 商特化：DPI 縮性 + 等號 ⟺ 乘積。
pub fn kp_quot_check() -> Bool {
  let mu = Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
  let nu = Kernel::dist(3, fn(y) { [0.2, 0.5, 0.3][y] })
  // 相依聯合（對角集中；2×3）
  let dep = Kernel::dist(6, fn(k) { [0.45, 0.05, 0.05, 0.05, 0.4, 0.0][k] })
  let mut ok = true
  for p in [dep, Kernel::dist(6, fn(k) { [0.1, 0.2, 0.15, 0.25, 0.1, 0.2][k] })] {
    let px = marginal(p, 2, 0)
    let py = marginal(p, 2, 1)
    let total = kl(p, kproduct(mu, nu))
    // DPI 雙向：商（邊緣）後散度不增
    if !(kl(px, mu) <= total + 1.0e-12) {
      ok = false
    }
    if !(kl(py, nu) <= total + 1.0e-12) {
      ok = false
    }
  }
  // 等號：p 為乘積 ⟺ 商後相等（兩側皆 0）
  let prod = kproduct(mu, nu)
  let px = marginal(prod, 2, 0)
  let py = marginal(prod, 2, 1)
  let total0 = kl(prod, kproduct(mu, nu))
  if !((kl(py, nu) - total0).abs() <= 1.0e-12) {
    ok = false
  }
  if !((kl(px, mu) - total0).abs() <= 1.0e-12) {
    ok = false
  }
  // 非乘積：嚴格缺口見證（total − 商項 > 0）
  let dep2 = Kernel::dist(6, fn(k) { if k == 0 || k == 4 { 0.5 } else { 0.0 } })
  let gap = kl(dep2, kproduct(mu, nu)) - kl(marginal(dep2, 2, 1), nu)
  if !(gap > 1.0e-6) {
    ok = false
  }
  ok
}
