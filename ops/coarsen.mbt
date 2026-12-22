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
