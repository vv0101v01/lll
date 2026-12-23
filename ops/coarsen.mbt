///|
/// ---------------- 範疇5.13：有界損失商圖粗粒化與可聚併性細化（Coarsen）----------------
/// 實作結構（商空間算子代數 P, U, Π = P·U, Ḡ = U·K·P）：
///   對有限狀態分割 π : {0..n−1} → {0..k−1}（每類非空）：
///     - `partition_proj(π)` = P（n×k 確定性推前核：`P[x, π(x)] = 1`）
///     - `partition_lift(π)` = U（k×n 類均勻抬升核：`U[c, x] = 1/|c|` 若 `π(x)=c`）
///     - `partition_projector(π)` = Π = P·U（n×n 永遠對稱冪等正交投影：`Π²=Π, Πᵀ=Π`，
///       即使各類大小不等亦然！且 `U·P = I_k`）
///     - 商核 `Ḡ = coarsen_kernel(K, π) = U·K·P`
///   **修正之關鍵定理（從算子代數精確推導）**：
///     粗粒化缺陷必須取列 L¹ 算子範數：
///       `r₁(K, π) = ‖K·P − P·Ḡ‖_{∞→1} = max_x Σ_{c'} |m(x, c') − Ḡ(π(x), c')|`
///     由此立即精確推得（對**任意**分佈 μ、**任意**核 K₁, K₂ 無例外）：
///       1) **T5-qc-2 緊確有界損失**：`sup_{μ ∈ Δ(X)} ‖π_*(K·μ) − Ḡ·π_*(μ)‖₁ = r₁(K, π)`
///          （在 Dirac 分佈 `μ = δ_{x*}` 取到等號！舊版 L∞ 定義於 Dirac 上違背此定理）；
///       2) **T5-qc-4 粗粒化次加函子性**：
///          `U(K₁K₂)P − Ḡ₁Ḡ₂ = U K₁ (K₂P − P Ḡ₂) + U (K₁P − P Ḡ₁) Ḡ₂`
///          `⟹ ‖U(K₁K₂)P − Ḡ₁Ḡ₂‖_{row-L1} ≤ r₁(K₁, π) + r₁(K₂, π)`！
///   **衍生演算法**：
///     - `lumpability_refine(k, part, tol)`：隨機馬可夫鏈之分割細化演算法——
///       反覆切分列類轉移輪廓 L¹ 差異超過 `tol` 之等價類，收斂為最粗 `tol`-可聚併細化
///       （確定性鏈 `tol = 0` 即退化為 `bisim.mbt` 最大雙模擬！）。
///
/// 定理：
///   T5-qc-1 精確強可聚併性：r₁(K, π) = 0 ⟺ K·P = P·Ḡ。
///   T5-qc-2 有界損失（緊確）：∀μ, ‖π_*(K·μ) − Ḡ·π_*(μ)‖₁ ≤ r₁(K, π)。
///   T5-qc-3 精確粗粒化同態：r₁ = 0 ⟹ π_*(K^t) = Ḡ^t。
///   T5-qc-4 粗粒化函子缺陷次加性：‖coarsen(K₁K₂) − Ḡ₁Ḡ₂‖_{row-L1} ≤ r₁(K₁) + r₁(K₂)。
///   T5-qc-5/6/7 三空間特化：`qc_orth_check`、`qc_dual_check`、`qc_quot_check`。

///|
#derive(Eq, Debug)
pub struct Partition {
  n : Int32
  n_classes : Int32
  class_of : Array[Int32]
}

///|
/// 建構並校驗非空分割 π : {0..n-1} → {0..n_classes-1}（每類至少一個元素）。
pub fn Partition::Partition(class_of : Array[Int32]) -> Partition {
  let n = class_of.length()
  let n_classes = class_of.fold(init=0, (m, c) => if c >= m { c + 1 } else { m })
  guard n >= 1 && n_classes <= n && class_of.all(c => c >= 0) else {
    abort("Partition: class_of must map 0..n into 0..k with k <= n")
  }
  let seen = Array::make(n_classes, false)
  for c in class_of {
    seen[c] = true
  }
  guard seen.all(s => s) else { abort("Partition: empty class") }
  { n, n_classes, class_of: class_of.copy(), }
}

///|
/// 由任意標籤誘導的分割：同標籤同類，類號依標籤由小到大重編。
/// 分箱與聚類常留下沒有成員的標籤，由此建構即自動略去，「每類非空」不受影響。
pub fn Partition::of_labels(labels : Array[Int32]) -> Partition {
  let names = labels.copy()
  names.sort()
  names.dedup()
  Partition(labels.map(l => names.search(l).unwrap()))
}

///|
/// 類 c 的大小 |π⁻¹(c)|。
pub fn class_size(part : Partition, c : Int32) -> Int32 {
  guard c >= 0 && c < part.n_classes else {
    abort("class_size: class out of range")
  }
  let mut cnt = 0
  for i in 0..<part.n {
    if part.class_of[i] == c {
      cnt = cnt + 1
    }
  }
  cnt
}

///|
/// 確定性推前算子 P（n × k）：`P[x, π(x)] = 1`，即 `π_*(μ) = μ · P`。
pub fn partition_proj(part : Partition) -> @markov.Kernel {
  @markov.Kernel(rows=part.n, cols=part.n_classes, fn(x, c) {
    if part.class_of[x] == c {
      1.0
    } else {
      0.0
    }
  })
}

///|
/// 類均勻抬升算子 U（k × n）：`U[c, x] = 1/|c|` 若 `π(x) = c`，滿足 `U · P = I_k`。
pub fn partition_lift(part : Partition) -> @markov.Kernel {
  let sizes = [ for c in 0..<part.n_classes => class_size(part, c).to_double() ]
  @markov.Kernel(rows=part.n_classes, cols=part.n, fn(c, x) {
    if part.class_of[x] == c {
      1.0 / sizes[c]
    } else {
      0.0
    }
  })
}

///|
/// 類平均正交投影算子 Π = P · U（n × n）：對**任意**分割皆滿足 `Π² = Π` 且 `Πᵀ = Π`！
pub fn partition_projector(part : Partition) -> @markov.Kernel {
  @markov.matmul(partition_proj(part), partition_lift(part))
}

///|
/// 分佈沿分割推前 π_*(μ)（1 × n_classes）。
pub fn push_partition(mu : @markov.Kernel, part : Partition) -> @markov.Kernel {
  guard mu.rows == 1 && mu.cols == part.n else {
    abort("push_partition: shape mismatch")
  }
  let out = Array::make(part.n_classes, 0.0)
  for x in 0..<part.n {
    let c = part.class_of[x]
    out[c] = out[c] + @markov.at(mu, 0, x)
  }
  @markov.Kernel::flat(rows=1, cols=part.n_classes, out)
}

///|
/// 單狀態 x 轉移至目標類 c' 之聚合機率 m(x, c') = (K·P)[x, c'] = Σ_{y ∈ c'} K(x, y)。
pub fn class_mass(
  k : @markov.Kernel,
  part : Partition,
  x : Int32,
  c_to : Int32,
) -> Double {
  guard k.rows == part.n && k.cols == part.n else {
    abort("class_mass: kernel shape != partition.n")
  }
  guard x >= 0 && x < part.n && c_to >= 0 && c_to < part.n_classes else {
    abort("class_mass: index out of range")
  }
  let mut s = 0.0
  for y in 0..<part.n {
    if part.class_of[y] == c_to {
      s = s + @markov.at(k, x, y)
    }
  }
  s
}

///|
/// 商核 Ḡ = U · K · P（k × k）：`Ḡ(c, c') = (1/|c|) Σ_{x ∈ c} Σ_{y ∈ c'} K(x, y)`。
pub fn coarsen_kernel(k : @markov.Kernel, part : Partition) -> @markov.Kernel {
  guard k.rows == part.n && k.cols == part.n else {
    abort("coarsen_kernel: shape mismatch")
  }
  let nc = part.n_classes
  let sizes = [ for c in 0..<nc => class_size(part, c).to_double() ]
  let buf = Array::make(nc * nc, 0.0)
  for x in 0..<part.n {
    let cx = part.class_of[x]
    for y in 0..<part.n {
      let cy = part.class_of[y]
      buf[cx * nc + cy] = buf[cx * nc + cy] + @markov.at(k, x, y)
    }
  }
  for c in 0..<nc {
    let inv = 1.0 / sizes[c]
    for c2 in 0..<nc {
      buf[c * nc + c2] = buf[c * nc + c2] * inv
    }
  }
  @markov.Kernel::flat(rows=nc, cols=nc, buf)
}

///|
/// 內部輔助：給定已算得商核 `gbar` 之列 L¹ 算子缺陷 `‖K·P − P·Ḡ‖_{∞→1}`（避免重複計算 `coarsen_kernel`）。
fn coarsening_residual_with(
  k : @markov.Kernel,
  part : Partition,
  gbar : @markov.Kernel,
) -> Double {
  let nc = part.n_classes
  let mut r = 0.0
  for x in 0..<part.n {
    let cx = part.class_of[x]
    let mrow = Array::make(nc, 0.0)
    for y in 0..<part.n {
      let cy = part.class_of[y]
      mrow[cy] = mrow[cy] + @markov.at(k, x, y)
    }
    let mut row_l1 = 0.0
    for c2 in 0..<nc {
      row_l1 = row_l1 + (mrow[c2] - @markov.at(gbar, cx, c2)).abs()
    }
    r = max_err(r, row_l1)
  }
  r
}

///|
/// T5-qc-1 粗粒化列 L¹ 算子缺陷 r₁(K, π) = ‖K·P − P·Ḡ‖_{∞→1}：
///   `r₁(K, π) = max_{x} Σ_{c'} |m(x, c') − Ḡ(π(x), c')|`。
/// 等於 `sup_{μ ∈ Δ(X)} ‖π_*(K·μ) − Ḡ·π_*(μ)‖₁`（在 Dirac μ = δ_x 取緊確等號），
/// 且精確保證 T5-qc-2（L¹ ≤ r₁）與 T5-qc-4（次加性 ≤ r₁(A) + r₁(B)）。
pub fn coarsening_residual(k : @markov.Kernel, part : Partition) -> Double {
  guard k.rows == part.n && k.cols == part.n else {
    abort("coarsening_residual: shape mismatch")
  }
  coarsening_residual_with(k, part, coarsen_kernel(k, part))
}

///|
/// T5-qc-2 有界損失 L¹ 誤差：`‖π_*(μ·K) − π_*(μ)·Ḡ‖₁`（恆 ≤ `coarsening_residual(k, part)`）。
pub fn bounded_loss_l1(
  k : @markov.Kernel,
  part : Partition,
  mu : @markov.Kernel,
) -> Double {
  guard k.rows == part.n &&
    k.cols == part.n &&
    mu.rows == 1 &&
    mu.cols == part.n else {
    abort("bounded_loss_l1: shape mismatch")
  }
  let gbar = coarsen_kernel(k, part)
  let lhs = push_partition(@markov.pushforward(mu, k), part)
  let rhs = @markov.pushforward(push_partition(mu, part), gbar)
  let mut l1 = 0.0
  for c in 0..<part.n_classes {
    l1 = l1 + (@markov.at(lhs, 0, c) - @markov.at(rhs, 0, c)).abs()
  }
  l1
}

///|
/// T5-qc-3 精確粗粒化同態殘差：r₁ = 0 時比較 `coarsen(K^t, π)` 與 `Ḡ^t`（僅計算一次 `coarsen_kernel`）。
pub fn homomorphism_residual(
  k : @markov.Kernel,
  part : Partition,
  t : Int32,
) -> Double {
  guard t >= 1 else { abort("homomorphism_residual: t must be >= 1") }
  let gbar = coarsen_kernel(k, part)
  if !(coarsening_residual_with(k, part, gbar) <= 1.0e-12) {
    return 1.0e300
  }
  let kt = kernel_pow(k, t)
  let gt = kernel_pow(gbar, t)
  let lhs = coarsen_kernel(kt, part)
  @markov.max_diff(lhs, gt)
}

///|
/// T5-qc-4 粗粒化函子性列 L¹ 殘差：`‖coarsen(K₁·K₂, π) − Ḡ₁·Ḡ₂‖_{row-L1}`
/// （重用 `coarsen_kernel`，嚴格滿足 `≤ r₁(K₁, π) + r₁(K₂, π)`）。
pub fn coarsen_functor_l1(
  k1 : @markov.Kernel,
  k2 : @markov.Kernel,
  part : Partition,
) -> Double {
  guard k1.rows == part.n &&
    k1.cols == part.n &&
    k2.rows == part.n &&
    k2.cols == part.n else {
    abort("coarsen_functor_l1: shape mismatch")
  }
  let comp = @markov.compose(k2, k1)
  let g_comp = coarsen_kernel(comp, part)
  let g1 = coarsen_kernel(k1, part)
  let g2 = coarsen_kernel(k2, part)
  let g12 = @markov.compose(g2, g1)
  let nc = part.n_classes
  let mut mx = 0.0
  for c in 0..<nc {
    let mut s = 0.0
    for c2 in 0..<nc {
      s = s + (@markov.at(g_comp, c, c2) - @markov.at(g12, c, c2)).abs()
    }
    mx = max_err(mx, s)
  }
  mx
}

///|
/// 衍生演算法：隨機馬可夫鏈 `tol`-可聚併分割細化（`lumpability_refine`）。
/// 自初始分割 `part` 出發，以代表元半徑 `tol / 2` 分群（由三角不等式保證同類直徑 ≤ `tol`，
/// 進而每一狀態至類平均之 L¹ 距離 ≤ `tol`）；若某輪未分裂但缺陷仍 `> tol + 1e-12`，
/// 則防禦性剝離偏離類平均最大之單一細態，至多 n 輪**嚴格保證**收斂至
/// `coarsening_residual(k, out) <= tol + 1e-12`（確定性核取 `tol = 0` 即最大雙模擬）。
pub fn lumpability_refine(
  k : @markov.Kernel,
  part : Partition,
  tol : Double,
) -> Partition {
  guard k.rows == part.n && k.cols == part.n && !tol.is_nan() && tol >= 0.0 else {
    abort("lumpability_refine: invalid arguments")
  }
  let n = part.n
  let half_tol = tol * 0.5
  let mut cur = part
  for _iter in 0..<n {
    let gbar = coarsen_kernel(k, cur)
    if coarsening_residual_with(k, cur, gbar) <= tol + 1.0e-12 {
      return cur
    }
    let nc = cur.n_classes
    // 計算每個狀態對現有類的轉移輪廓 m(x, ·)
    let prof = [
      for x in 0..<n => {
        let row = Array::make(nc, 0.0)
        for y in 0..<n {
          let cy = cur.class_of[y]
          row[cy] = row[cy] + @markov.at(k, x, y)
        }
        row
      }
    ]
    let next_cls = Array::make(n, -1)
    let mut next_k = 0
    for c in 0..<nc {
      let reps : Array[Int32] = []
      let rep_ids : Array[Int32] = []
      for x in 0..<n {
        if cur.class_of[x] == c {
          let mut matched = -1
          for r_idx in 0..<reps.length() {
            let rx = reps[r_idx]
            let mut l1 = 0.0
            for c2 in 0..<nc {
              l1 = l1 + (prof[x][c2] - prof[rx][c2]).abs()
            }
            if l1 <= half_tol + 1.0e-12 {
              matched = rep_ids[r_idx]
              break
            }
          }
          if matched < 0 {
            matched = next_k
            reps.push(x)
            rep_ids.push(matched)
            next_k = next_k + 1
          }
          next_cls[x] = matched
        }
      }
    }
    if next_k == cur.n_classes {
      // 防禦性後備：仍有超標缺陷時，剝離離其類平均 L¹ 最遠之細態成獨立類
      let mut worst_x = -1
      let mut worst_l1 = -1.0
      for x in 0..<n {
        let cx = cur.class_of[x]
        let mut l1 = 0.0
        for c2 in 0..<nc {
          l1 = l1 + (prof[x][c2] - @markov.at(gbar, cx, c2)).abs()
        }
        if l1 > worst_l1 {
          worst_l1 = l1
          worst_x = x
        }
      }
      if worst_x < 0 {
        return cur
      }
      next_cls[worst_x] = next_k
      next_k = next_k + 1
    }
    cur = Partition(next_cls)
  }
  cur
}

///|
/// ---------------- 三空間特化（T5-qc-5 / 6 / 7）----------------
/// [正交空間] T5-qc-5：驗證對任意（含不等類長）分割，
///   U·P = I_k、Π = P·U 對稱冪等（Π²=Π, Πᵀ=Π）、且 `coarsen_kernel(K, π) == U·K·P`。
pub fn qc_orth_check() -> Bool {
  // 同時檢驗等長分割 [0,0,1,1] 與不等長分割 [0,0,0,1]
  let p_eq = Partition([0, 0, 1, 1])
  let p_uneq = Partition([0, 0, 0, 1])
  let k = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    if i < 2 {
      if j < 2 {
        0.35
      } else {
        0.15
      }
    } else if j < 2 {
      0.2
    } else {
      0.3
    }
  })
  for part in [p_eq, p_uneq] {
    let pm = partition_proj(part)
    let um = partition_lift(part)
    let proj = partition_projector(part)
    let up_err = @markov.max_diff(
      @markov.matmul(um, pm),
      @markov.idn(part.n_classes),
    )
    let idem_err = @markov.max_diff(@markov.matmul(proj, proj), proj)
    let sym_err = @markov.max_diff(@markov.transpose(proj), proj)
    let ukp = @markov.matmul(@markov.matmul(um, k), pm)
    let g_err = @markov.max_diff(coarsen_kernel(k, part), ukp)
    if up_err > 1.0e-12 ||
      idem_err > 1.0e-12 ||
      sym_err > 1.0e-12 ||
      g_err > 1.0e-12 {
      return false
    }
  }
  true
}

///|
/// [對偶空間] T5-qc-6：配對 ⟨π_*μ, w⟩ = ⟨μ, P·w⟩；且對所有 Dirac δ_x 滿足 L¹ ≤ r₁ 且緊確！
pub fn qc_dual_check() -> Bool {
  let part = Partition([0, 0, 1, 1])
  let mu = @markov.Kernel::flat(rows=1, cols=4, [0.1, 0.3, 0.2, 0.4])
  let w = [1.7, -0.8]
  let pm = push_partition(mu, part)
  let mut lhs = 0.0
  for c in 0..<2 {
    lhs = lhs + @markov.at(pm, 0, c) * w[c]
  }
  let mut rhs = 0.0
  for x in 0..<4 {
    rhs = rhs + @markov.at(mu, 0, x) * w[part.class_of[x]]
  }
  if (lhs - rhs).abs() > 1.0e-12 {
    return false
  }
  // 精確可聚併鏈：L¹ = 0
  let k = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    if i < 2 {
      if j < 2 {
        0.35
      } else {
        0.15
      }
    } else if j < 2 {
      0.2
    } else {
      0.3
    }
  })
  if bounded_loss_l1(k, part, mu) > 1.0e-12 {
    return false
  }
  // 不可聚併鏈：對所有 Dirac 分佈 δ_x 檢驗 L¹ ≤ r₁，且最大者緊確等於 r₁
  let rk = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    if i == 0 {
      if j < 2 {
        0.45
      } else {
        0.05
      }
    } else if i == 1 {
      if j < 2 {
        0.05
      } else {
        0.45
      }
    } else if j < 2 {
      0.15
    } else {
      0.35
    }
  })
  let r = coarsening_residual(rk, part)
  let mut max_dirac = 0.0
  for x in 0..<4 {
    let l1 = bounded_loss_l1(rk, part, @markov.dirac(4, x))
    if l1 > r + 1.0e-12 {
      return false
    }
    if l1 > max_dirac {
      max_dirac = l1
    }
  }
  (max_dirac - r).abs() <= 1.0e-12
}

///|
/// [商空間] T5-qc-7：可聚併鏈於全單純形頂點（Dirac）零誤差；不可聚併鏈經 `lumpability_refine`
/// 細化後可達零損失商核。
pub fn qc_quot_check() -> Bool {
  let part = Partition([0, 0, 1, 1])
  let k = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    if i < 2 {
      if j < 2 {
        0.35
      } else {
        0.15
      }
    } else if j < 2 {
      0.2
    } else {
      0.3
    }
  })
  for s in 0..<4 {
    if bounded_loss_l1(k, part, @markov.dirac(4, s)) > 1.0e-12 {
      return false
    }
  }
  let rk = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    if i == 0 {
      if j < 2 {
        0.45
      } else {
        0.05
      }
    } else if i == 1 {
      if j < 2 {
        0.05
      } else {
        0.45
      }
    } else if j < 2 {
      0.15
    } else {
      0.35
    }
  })
  let mut saw_fail = false
  for s in 0..<4 {
    if bounded_loss_l1(rk, part, @markov.dirac(4, s)) > 1.0e-6 {
      saw_fail = true
    }
  }
  // 細化演算法收斂至零缺陷商分割（3 類：{0}, {1}, {2,3}）
  let refined = lumpability_refine(rk, part, 0.0)
  saw_fail &&
  coarsening_residual(rk, refined) <= 1.0e-12 &&
  refined.n_classes == 3
}
