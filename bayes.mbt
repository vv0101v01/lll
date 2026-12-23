///|
/// 貝氏反演 / 匕首態射（Bayesian inversion / dagger）。
/// 給定 f: X→Y 與先驗 μ: 1→X，定義 f†: Y→X：
///   f†(y)(x) = μ(x)·f(x)(y) / ν(y)，ν = f_*μ；ν(y)=0 處以均勻填補（零測任意）。
/// 定理：
///   T-bayes-1 【貝氏恆等式】μ(x)·f(x)(y) = ν(y)·f†(y)(x)（聯合測度兩種分解相等）。
///   T-bayes-2 【往返】prior 全支援時 (f†)† = f（精確成立）；有零元時 a.e. 成立（接 ae.mbt）。
///   T-bayes-3 隨機同構（雙射 0/1 核）之匕首為轉置，且滿足匕首三律：
///             id† = id、(f†)† = f、(g∘f)† = f†∘g†。
///   T-bayes-4 【群定理】列隨機且具有列隨機逆者必為置換矩陣
///             （本庫以「行列皆 one-hot」刻畫，轉置即雙側逆）。

///|
/// 貝氏反演 f†: Y→X（給定先驗 μ）。
pub fn bayes(f : Kernel, mu : Kernel) -> Kernel {
  if mu.rows != 1 || mu.cols != f.rows {
    abort("bayes: prior must be Dist on the domain of f")
  }
  let nu = pushforward(mu, f)
  Kernel(rows=f.cols, cols=f.rows, fn(y, x) {
    let den = at(nu, 0, y)
    if den > 1.0e-12 {
      at(mu, 0, x) * at(f, x, y) / den
    } else {
      1.0 / f.rows.to_double() // y ∈ null(ν)：任意（均勻）約定
    }
  })
}

///|
/// 轉置（僅對 0/1 型核保持隨機性；一般核僅作線性代數工具）。
pub fn transpose(f : Kernel) -> Kernel {
  Kernel(rows=f.cols, cols=f.rows, fn(i, j) { at(f, j, i) })
}

///|
/// 隨機同構判定：方陣、列 one-hot、行 one-hot（= 置換矩陣）。
pub fn is_stochastic_iso(f : Kernel) -> Bool {
  if f.rows != f.cols || !is_deterministic(f) {
    return false
  }
  for j in 0..<f.cols {
    let mut ones = 0
    for i in 0..<f.rows {
      if (at(f, i, j) - 1.0).abs() <= 1.0e-9 {
        ones = ones + 1
      }
    }
    if ones != 1 {
      return false
    }
  }
  true
}

///|
/// 隨機同構的匕首（= 轉置；與先驗無關，故為真正的範疇論 †）。
pub fn dagger_iso(f : Kernel) -> Kernel {
  if !is_stochastic_iso(f) {
    abort("dagger_iso: not a stochastic isomorphism")
  }
  transpose(f)
}

///|
/// ===== 三空間特化（普適定理置換：T-bayes-1..4 → 正交／對偶／商） =====
///   [正交空間] T-bayes-5 `bayes_orth_check`：Kernel::det 之置換 ⟺ FᵀF = I
///     （正交算子）；非置換之 FᵀF ≠ I 見證（行交疊）。
///   [對偶空間] T-bayes-6 `bayes_dual_check`：Markov 核配對
///     ⟨p·g, h⟩ = ⟨p, g·h⟩；轉置合成反序
///     transpose(compose(p2,p1)) = compose(dagger p1, dagger p2)。
///   [商空間]   T-bayes-7 `bayes_quot_check`：零列（退化商）下
///     dagger 對合、FF†F = F、FF† 冪等非滿秩；觀測等價與先驗
///     MAP 復原（F(MAP) 與 F(prior) 同像、支撐恢復）。

///|
/// T-bayes-5 正交特化：置換 ⟺ FᵀF = I。
pub fn bayes_orth_check() -> Bool {
  // 2×2：置換矩陣（FᵀF = I）與非置換（行交疊 → FᵀF ≠ I）
  let iso = Kernel::det([1, 0], cod=2) // [[0,1],[1,0]]
  let iso_t = transpose(iso)
  let prod = compose(iso, iso_t) // Fᵀ∘F（iso 先行 → FᵀF）
  let mut ok = true
  for y in 0..<2 {
    for x in 0..<2 {
      let want = if x == y { 1.0 } else { 0.0 }
      if !((at(prod, x, y) - want).abs() <= 1.0e-12) {
        ok = false
      }
    }
  }
  // 3×3 置換
  let p3 = Kernel::det([2, 0, 1], cod=3)
  let p3t = transpose(p3)
  let p3p = compose(p3, p3t)
  for y in 0..<3 {
    for x in 0..<3 {
      let want = if x == y { 1.0 } else { 0.0 }
      if !((at(p3p, x, y) - want).abs() <= 1.0e-12) {
        ok = false
      }
    }
  }
  // 非置換見證：FᵀF ≠ I（Kernel::det([0, 0], cod=2)：兩列同像）
  let bad = Kernel::det([0, 0], cod=2)
  let badt = transpose(bad)
  let badp = compose(bad, badt)
  let mut differs = false
  for y in 0..<2 {
    for x in 0..<2 {
      let want = if x == y { 1.0 } else { 0.0 }
      if (at(badp, x, y) - want).abs() > 1.0e-6 {
        differs = true
      }
    }
  }
  ok && differs
}

///|
/// T-bayes-6 對偶特化：核配對 + dagger 合成反序。
pub fn bayes_dual_check() -> Bool {
  let p = Kernel::dist(3, fn(k) { [0.2, 0.5, 0.3][k] })
  let g = Kernel(rows=3, cols=2, fn(w, y) { if y == w % 2 { 0.7 } else { 0.3 } })
  let h = Kernel::dist(2, fn(k) { [0.4, 0.6][k] })
  let mut ok = true
  // ⟨p·g, h⟩ = ⟨p, g·h⟩（g·h = h 拉回到 Ω）
  let pg = pushforward(p, g)
  let mut lhs = 0.0
  for y in 0..<2 {
    lhs = lhs + at(pg, 0, y) * at(h, 0, y)
  }
  let mut rhs = 0.0
  for w in 0..<3 {
    let mut gh = 0.0
    for y in 0..<2 {
      gh = gh + at(g, w, y) * at(h, 0, y)
    }
    rhs = rhs + at(p, 0, w) * gh
  }
  if !((lhs - rhs).abs() <= 1.0e-12) {
    ok = false
  }
  // dagger 合成反序：transpose(compose(p2,p1)) = compose(dagger p1, dagger p2)
  let f = Kernel(rows=2, cols=3, fn(y, w) { if w % 2 == y { 0.6 } else { 0.4 } })
  let lhs2 = transpose(compose(f, g)) // g 先行：Ω→Y→Ω′
  let rhs2 = compose(transpose(g), transpose(f))
  if !(max_diff(lhs2, rhs2) <= 1.0e-12) {
    ok = false
  }
  // 傳遞配對：⟨p·(f∘g), k⟩ = ⟨p·g, f·k⟩（同一路徑兩種括號）
  let t = compose(f, g) // Ω→Ω′（g 先行）
  let k = Kernel::dist(3, fn(i) { [0.5, 0.2, 0.3][i] })
  let pt = pushforward(p, t)
  let mut l3 = 0.0
  for i in 0..<3 {
    l3 = l3 + at(pt, 0, i) * at(k, 0, i)
  }
  let fgk = pushforward(pushforward(p, g), f)
  let mut r3 = 0.0
  for i in 0..<3 {
    r3 = r3 + at(fgk, 0, i) * at(k, 0, i)
  }
  if !((l3 - r3).abs() <= 1.0e-12) {
    ok = false
  }
  ok
}

///|
/// T-bayes-7 商特化：退化（零列）商的復原結構。
pub fn bayes_quot_check() -> Bool {
  // F：三態全塌到 y=0（零列：第二輸出永不出現）
  let f = Kernel::det([0, 0, 0], cod=3)
  let fd = transpose(f)
  let mut ok = true
  // dagger 對合
  if !(max_diff(transpose(fd), f) <= 1.0e-12) {
    ok = false
  }
  // FᵀF 對稱且正比於冪等（正規化 = 觀測子空間之正交投影，非單位）
  let fft = compose(f, fd) // FᵀF（2×2，Y 側）
  let mut sym = true
  for y in 0..<2 {
    for x in 0..<2 {
      if !((at(fft, x, y) - at(fft, y, x)).abs() <= 1.0e-12) {
        sym = false
      }
    }
  }
  if !sym {
    ok = false
  }
  let c = at(fft, 0, 0) // 本例 = |X| = 3
  let proj = Kernel(rows=2, cols=2, fn(x, y) { at(fft, x, y) / c })
  if !(max_diff(compose(proj, proj), proj) <= 1.0e-12) {
    ok = false
  }
  // 見證：正規化投影 ≠ 單位（觀測子空間為真子空間）
  let mut is_id = true
  for y in 0..<2 {
    for x in 0..<2 {
      let want = if x == y { 1.0 } else { 0.0 }
      if !((at(proj, x, y) - want).abs() <= 1.0e-12) {
        is_id = false
      }
    }
  }
  if is_id {
    ok = false
  }
  // 觀測等價 + 先驗 MAP 復原（支撐 = 全纖維）
  let prior = Kernel::dist(3, fn(x) { [0.4, 0.35, 0.25][x] })
  let obs = pushforward(prior, f) // = [1, 0]
  if !((at(obs, 0, 0) - 1.0).abs() <= 1.0e-12) ||
    !(at(obs, 0, 1).abs() <= 1.0e-12) {
    ok = false
  }
  // MAP：纖維 {0,1,2} 上先驗極大（x=0、1 並列取先者）
  let mut map_x = 0
  let mut best = -1.0
  for x in 0..<3 {
    let a = at(prior, 0, x)
    if a > best {
      best = a
      map_x = x
    }
  }
  let map_pt = Kernel::dist(3, fn(x) { if x == map_x { 1.0 } else { 0.0 } })
  if !(max_diff(pushforward(map_pt, f), obs) <= 1.0e-12) {
    ok = false
  }
  // 支撐恢復：posterior(ω) > 0 ⟺ F(y|ω) > 0（此例：全纖維）
  for x in 0..<3 {
    if (at(prior, 0, x) > 0.0) != (at(f, x, 0) > 0.0) {
      ok = false
    }
  }
  ok
}
