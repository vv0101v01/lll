///|
/// ---------------- 範疇5：有界損失商圖壓縮（粗粒化 / coarse-graining） ----------------
/// 馬可夫鏈商圖：分割 π : X → C（類別映射）；商核 Ḡ(c,c') = 類 c 之平均行
/// 對 c' 之質量：Ḡ(c,c') = (1/|c|)·Σ_{x∈c} Σ_{y∈c'} K(x,y)。
/// 粗粒化損失（lumpability 缺陷）：
///     r(K, π) = max_{x} max_{c'} | Σ_{y∈c'} K(x,y) − Ḡ(π(x), c') |
/// 強可集中（strong lumpability）⟺ r = 0 ⟺ π 為鏈同態（與轉移交換）。
/// 定理：
///   T5-qc-1 【壓縮見證】商維度 |C| ≤ |X|；常數鏈（均勻）壓縮零損失。
///   T5-qc-2 【有界損失】對任意初始分佈 μ：‖π_*(K·μ) − Ḡ·π_*(μ)‖₁ ≤ r。
///   T5-qc-3 【同態精確】r = 0 ⟹ 一切 t ≥ 1：π_*(Kᵗ) = Ḡᵗ（可執行歸納）。
///   T5-qc-4 【函子性有界】‖π_*(K₂K₁) − Ḡ₂Ḡ₁‖ ≤ r₁ + r₂（兩鏈缺陷之和）。

///|
/// 分割（粗粒化映射）：class_of[x] ∈ [0, n_classes)。
pub(all) struct Partition {
  n : Int32
  n_classes : Int32
  class_of : Array[Int32]
}

///|
/// 建分割：覆蓋全體且類別編號合法（允許空類，但商維度按 n_classes 計）。
pub fn mk_partition(
  n : Int32,
  n_classes : Int32,
  class_of : Array[Int32],
) -> Partition {
  if n < 1 || n_classes < 1 || class_of.length() != n {
    abort("mk_partition: shape mismatch")
  }
  for x in 0..<n {
    if class_of[x] < 0 || class_of[x] >= n_classes {
      abort("mk_partition: class id out of range")
    }
  }
  Partition::{ n, n_classes, class_of, }
}

///|
/// 類大小（|c|）。
pub fn class_size(part : Partition, c : Int32) -> Int32 {
  let mut s = 0
  for x in 0..<part.n {
    if part.class_of[x] == c {
      s = s + 1
    }
  }
  s
}

///|
/// 類邊緣質量：m(x, c') = Σ_{y ∈ c'} K(x, y)。
pub fn class_mass(
  k : @markov.Kernel,
  part : Partition,
  x : Int32,
  c : Int32,
) -> Double {
  let mut s = 0.0
  for y in 0..<k.cols {
    if part.class_of[y] == c {
      s = s + @markov.at(k, x, y)
    }
  }
  s
}

///|
/// 商核 Ḡ：C × C，Ḡ(c,c') = (1/|c|)Σ_{x∈c} m(x,c')。
pub fn coarsen_kernel(k : @markov.Kernel, part : Partition) -> @markov.Kernel {
  if k.rows != part.n || k.cols != part.n {
    abort("coarsen_kernel: kernel must be square on the partitioned set")
  }
  @markov.mk_kernel(part.n_classes, part.n_classes, fn(c, c2) {
    let sz = class_size(part, c)
    if sz == 0 {
      0.0
    } else {
      let mut s = 0.0
      for x in 0..<part.n {
        if part.class_of[x] == c {
          s = s + class_mass(k, part, x, c2)
        }
      }
      s / sz.to_double()
    }
  })
}

///|
/// T5-qc-1/2 粗粒化缺陷 r(K, π)。
pub fn coarsening_residual(k : @markov.Kernel, part : Partition) -> Double {
  let g = coarsen_kernel(k, part)
  let mut mx = 0.0
  for x in 0..<part.n {
    let c = part.class_of[x]
    for c2 in 0..<part.n_classes {
      let d = (class_mass(k, part, x, c2) - @markov.at(g, c, c2)).abs()
      if d > mx || d.is_nan() {
        mx = d
      }
    }
  }
  mx
}

///|
/// 推前：π_*(μ) 於類空間（μ: 1×X → 1×C）。
pub fn push_partition(mu : @markov.Kernel, part : Partition) -> @markov.Kernel {
  if mu.rows != 1 || mu.cols != part.n {
    abort("push_partition: Dist on the partitioned set required")
  }
  @markov.mk_kernel(1, part.n_classes, fn(_, c) {
    let mut s = 0.0
    for x in 0..<part.n {
      if part.class_of[x] == c {
        s = s + @markov.at(mu, 0, x)
      }
    }
    s
  })
}

///|
/// T5-qc-2 L¹ 界：‖π_*(K·μ) − Ḡ·π_*(μ)‖₁（需 ≤ r）。
pub fn bounded_loss_l1(
  k : @markov.Kernel,
  part : Partition,
  mu : @markov.Kernel,
) -> Double {
  let lhs = push_partition(@markov.pushforward(mu, k), part)
  let g = coarsen_kernel(k, part)
  let rhs = @markov.pushforward(push_partition(mu, part), g)
  let mut s = 0.0
  for c in 0..<part.n_classes {
    s = s + (@markov.at(lhs, 0, c) - @markov.at(rhs, 0, c)).abs()
  }
  s
}

///|
/// T5-qc-3 同態精確：r = 0 時 π_*(Kᵗ) = Ḡᵗ（以矩陣比較；t = 1..horizon）。
pub fn homomorphism_residual(
  k : @markov.Kernel,
  part : Partition,
  t : Int32,
) -> Double {
  if !(coarsening_residual(k, part) <= 1.0e-12) {
    return 1.0e300 // 非同態：定理不適用
  }
  let g = coarsen_kernel(k, part)
  // 時間 t 合成核：π_*(Kᵗ) 之行 (c, c') = (1/|c|) Σ_{x∈c} Σ_{y∈c'} (Kᵗ)(x,y)
  let mut kt = @markov.idn(part.n)
  let mut gt = @markov.idn(part.n_classes)
  let mut ii = 0
  let mut mx = 0.0
  while ii < t {
    kt = @markov.compose(k, kt)
    gt = @markov.compose(g, gt)
    let proj = @markov.mk_kernel(part.n_classes, part.n_classes, fn(c, c2) {
      let sz = class_size(part, c)
      if sz == 0 {
        0.0
      } else {
        let mut s = 0.0
        for x in 0..<part.n {
          if part.class_of[x] == c {
            let mut row = 0.0
            for y in 0..<part.n {
              if part.class_of[y] == c2 {
                row = row + @markov.at(kt, x, y)
              }
            }
            s = s + row
          }
        }
        s / sz.to_double()
      }
    })
    let d = @markov.max_diff(proj, gt)
    if d > mx || d.is_nan() {
      mx = d
    }
    ii = ii + 1
  }
  mx
}

///|
/// T5-qc-4 函子性有界：‖π_*(K₂K₁) − Ḡ₂Ḡ₁‖_max 之 L¹ 行和界；
/// 比較：LHS = 複合核之商投影，RHS = 商核之積（L¹ 誤差）。
pub fn coarsen_functor_l1(
  k1 : @markov.Kernel,
  k2 : @markov.Kernel,
  part : Partition,
) -> Double {
  let comp = @markov.compose(k2, k1)
  let proj = @markov.mk_kernel(part.n_classes, part.n_classes, fn(c, c2) {
    let sz = class_size(part, c)
    if sz == 0 {
      0.0
    } else {
      let mut s = 0.0
      for x in 0..<part.n {
        if part.class_of[x] == c {
          let mut row = 0.0
          for y in 0..<part.n {
            if part.class_of[y] == c2 {
              row = row + @markov.at(comp, x, y)
            }
          }
          s = s + row
        }
      }
      s / sz.to_double()
    }
  })
  let g1 = coarsen_kernel(k1, part)
  let g2 = coarsen_kernel(k2, part)
  let gg = @markov.compose(g2, g1)
  // 以最大 L¹ 行差度量
  let mut mx = 0.0
  for c in 0..<part.n_classes {
    let mut s = 0.0
    for c2 in 0..<part.n_classes {
      s = s + (@markov.at(proj, c, c2) - @markov.at(gg, c, c2)).abs()
    }
    if s > mx || s.is_nan() {
      mx = s
    }
  }
  mx
}

///|
/// ===== 三空間特化（普適定理置換：T5-qc-1..4 → 正交／對偶／商） =====
///（夾具：強可集中 4 態鏈——與 coarsen_test 之 lumpable_chain 同構；
///  lib 模組不可引用測試檔，故此處私有複製）

///|
/// 私有夾具：對稱可集中鏈 + 2 類分割。
fn qc_fixture() -> (@markov.Kernel, Partition) {
  let k = @markov.mk_kernel(4, 4, fn(i, j) {
    let ri = if i < 2 { 0 } else { 1 }
    let cj = if j < 2 { 0 } else { 1 }
    let rj = j % 2
    if ri == 0 {
      if cj == 0 {
        if rj == 0 {
          0.6
        } else {
          0.2
        }
      } else {
        0.1
      }
    } else if cj == 0 {
      0.15
    } else if rj == 0 {
      0.4
    } else {
      0.3
    }
  })
  let part = mk_partition(4, 2, [0, 0, 1, 1])
  (k, part)
}

///   [正交空間] T5-qc-5 `qc_orth_check`：類均勻抬升 U 與 π_* 之複合
///     Π = U∘π_* 為可集中測度子空間上的正交投影（對稱、冪等；
///     可集中 μ 為不動點）。
///   [對偶空間] T5-qc-6 `qc_dual_check`：配對 ⟨π_*μ, w⟩ = ⟨μ, w∘class⟩；
///     可集中鏈之交換圖精確（L¹ = 0、同態殘差 = 0）；一般鏈之
///     嚴格見證（L¹ > 0 且 ≤ r）。
///   [商空間]   T5-qc-7 `qc_quot_check`：商映射為良定同態 iff 鏈尊重
///     分割——可集中鏈對全體 μ 精確（L¹ = 0）；一般鏈存在 μ 使
///     L¹ > 1e-6（交換方形失效見證）。

///|
/// 類均勻抬升：類質量 → 類內均勻測度。
fn class_lift(part : Partition, pi : Array[Double]) -> Array[Double] {
  Array::makei(part.n, fn(x) {
    let c = part.class_of[x]
    pi[c] / class_size(part, c).to_double()
  })
}

///|
/// T5-qc-5 正交特化：Π = U∘π_* 正交投影。
pub fn qc_orth_check() -> Bool {
  let (k, part) = qc_fixture()
  let mut ok = true
  // 夾具：可集中測度與一般測度
  let mu_lump = @markov.mk_dist(4, fn(x) { [0.3, 0.3, 0.2, 0.2][x] })
  let mu_gen = @markov.mk_dist(4, fn(x) { [0.1, 0.35, 0.45, 0.1][x] })
  let nu = @markov.mk_dist(4, fn(x) { [0.2, 0.2, 0.3, 0.3][x] })
  let _ = k
  for mu in [mu_lump, mu_gen] {
    // Π μ = U(π_* μ)
    let pi = push_partition(mu, part)
    let pi_vec = Array::makei(part.n_classes, fn(c) { @markov.at(pi, 0, c) })
    let upi = class_lift(part, pi_vec)
    // 冪等：Π(Πμ) = Πμ
    let pi2 = @markov.mk_dist(part.n, fn(x) { upi[x] })
    let pi2v = push_partition(pi2, part)
    let pi2v_arr = Array::makei(part.n_classes, fn(c) { @markov.at(pi2v, 0, c) })
    let upi2 = class_lift(part, pi2v_arr)
    for x in 0..<part.n {
      if (upi2[x] - upi[x]).abs() > 1.0e-12 {
        ok = false
      }
    }
    // 對稱：⟨Πμ, ν⟩ = ⟨μ, Πν⟩
    let pnu = push_partition(nu, part)
    let pnu_arr = Array::makei(part.n_classes, fn(c) { @markov.at(pnu, 0, c) })
    let upn = class_lift(part, pnu_arr)
    let mut lhs = 0.0
    let mut rhs = 0.0
    for x in 0..<part.n {
      lhs = lhs + upi[x] * @markov.at(nu, 0, x)
      rhs = rhs + @markov.at(mu, 0, x) * upn[x]
    }
    if (lhs - rhs).abs() > 1.0e-12 {
      ok = false
    }
  }
  // 可集中 μ 為不動點：Πμ = μ
  let pi_l = push_partition(mu_lump, part)
  let pi_l_arr = Array::makei(part.n_classes, fn(c) { @markov.at(pi_l, 0, c) })
  let fixed = class_lift(part, pi_l_arr)
  for x in 0..<part.n {
    if (fixed[x] - @markov.at(mu_lump, 0, x)).abs() > 1.0e-12 {
      ok = false
    }
  }
  ok
}

///|
/// T5-qc-6 對偶特化：配對 + 交換圖精確 + 嚴格見證。
pub fn qc_dual_check() -> Bool {
  let (k, part) = qc_fixture()
  let mu = @markov.mk_dist(4, fn(x) { [0.1, 0.2, 0.3, 0.4][x] })
  let w = [0.5, -1.5, 2.0, 0.25]
  let mut ok = true
  // 配對：⟨π_*μ, w∘class⟩ = ⟨μ, w∘class⟩（π_* 共變配對）
  let pi = push_partition(mu, part)
  let mut lhs = 0.0
  for c in 0..<part.n_classes {
    lhs = lhs + @markov.at(pi, 0, c) * w[c]
  }
  let mut rhs = 0.0
  for x in 0..<part.n {
    rhs = rhs + @markov.at(mu, 0, x) * w[part.class_of[x]]
  }
  if (lhs - rhs).abs() > 1.0e-12 {
    ok = false
  }
  // 可集中鏈：交換圖精確（對任意 μ：L¹ = 0；t = 1,2 同態殘差 = 0）
  if bounded_loss_l1(k, part, mu) > 1.0e-12 {
    ok = false
  }
  if homomorphism_residual(k, part, 1) > 1.0e-12 {
    ok = false
  }
  if homomorphism_residual(k, part, 2) > 1.0e-12 {
    ok = false
  }
  // 一般鏈：嚴格失效見證（L¹ > 0 且仍 ≤ r）
  let rk = @markov.random_kernel(4, 4, 91)
  let l1 = bounded_loss_l1(rk, part, mu)
  let r = coarsening_residual(rk, part)
  if l1 <= 1.0e-6 {
    ok = false
  }
  if l1 > r + 1.0e-9 {
    ok = false
  }
  ok
}

///|
/// T5-qc-7 商特化：商映射同態之分割尊重條件。
pub fn qc_quot_check() -> Bool {
  let (k, part) = qc_fixture()
  let mus = [
    @markov.mk_dist(4, fn(x) { [0.1, 0.2, 0.3, 0.4][x] }),
    @markov.mk_dist(4, fn(x) { [0.3, 0.3, 0.2, 0.2][x] }),
    @markov.mk_dist(4, fn(x) { [0.25, 0.25, 0.25, 0.25][x] }),
  ]
  let mut ok = true
  // 可集中鏈：商映射對全體 μ 為精確同態（L¹ = 0）
  for mu in mus {
    if bounded_loss_l1(k, part, mu) > 1.0e-12 {
      ok = false
    }
  }
  // 一般鏈：存在 μ 使交換方形失效（L¹ > 1e-6）
  let rk = @markov.random_kernel(4, 4, 91)
  let mut witness = false
  for mu in mus {
    if bounded_loss_l1(rk, part, mu) > 1.0e-6 {
      witness = true
    }
  }
  if !witness {
    ok = false
  }
  // 商空間自身：π_* 後質量守恆（Σ π_*μ = 1，商測度合法）
  let mu0 = mus[0]
  let pi0 = push_partition(mu0, part)
  let mut s = 0.0
  for c in 0..<part.n_classes {
    s = s + @markov.at(pi0, 0, c)
  }
  if (s - 1.0).abs() > 1.0e-12 {
    ok = false
  }
  ok
}
