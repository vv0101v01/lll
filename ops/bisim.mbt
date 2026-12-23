///|
/// ---------------- 範疇5.10：有限狀態雙模擬與商系統（Bisim）----------------
/// 實作結構：
///   - 確定性有限觀測系統 `(f : S → S, obs : S → O)` 之最大雙模擬不動點 `greatest_bisim`
///     （含完整邊界校驗 `0 ≤ f[i] < n`）；
///   - **與 `coarsen.mbt` 數學統一**：
///     將確定性系統映為確定性馬可夫核 `K_f = det_system_kernel(f, n)`，
///     並將最大雙模擬等價類轉為正準連續 `Partition`（`bisim_to_partition`）；
///     **定理（雙模擬 ⟺ 精確強可聚併性）**：`coarsening_residual(K_f, π) == 0`，
///     且 `coarsen_kernel(K_f, π)` 精確等於商轉移映射 `g`（半共軛 `h ∘ f = g ∘ h`）！
///   - **範疇2 橋接** `bisim_dynlens_bridge_residual`：
///     對應 `@optics.DynLens`（`obs` 與確定更新 `put(s, _) = f(s)`），驗證 `@optics.dyn_bisim`
///     與 `bisim_self` 之等價關係相容且深度 k 軌跡殘差 `dyn_trace_residual == 0`！
///
/// 定理：
///   T5-bisim-1 自雙模擬 R 為等價關係（自反、對稱、傳遞）。
///   T5-bisim-2 商系統半共軛：h(f(i)) = g(h(i)) 且 g 良定。
///   T5-bisim-3 雙模擬 ⟺ 精確強可聚併性：`coarsening_residual(K_f, bisim_to_partition) == 0`。
///   T5-bisim-4 範疇2↔5 橋接：`@optics.dyn_bisim` 與 `bisim_self` 軌跡不變量一致。

///|
/// 驗證確定性轉移陣列之長度與值域 `0 ≤ f[i] < n`。
fn validate_det_system(f : Array[Int32], obs : Array[Int32], n : Int32) -> Unit {
  guard n >= 1 && f.length() == n && obs.length() == n else {
    abort("bisim: shape mismatch (need n >= 1 and f/obs length == n)")
  }
  for i in 0..<n {
    guard f[i] >= 0 && f[i] < n else {
      abort("bisim: transition f[i] out of range")
    }
  }
}

///|
/// 兩有限觀測系統 `(f, obs, n)` 與 `(fp, obsp, np)` 之最大雙模擬（n×np 布林矩陣）。
pub fn greatest_bisim(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
  fp : Array[Int32],
  obsp : Array[Int32],
  np : Int32,
) -> Array[Bool] {
  validate_det_system(f, obs, n)
  validate_det_system(fp, obsp, np)
  let r = [ for t in 0..<(n * np) => obs[t / np] == obsp[t % np] ]
  let mut changed = true
  while changed {
    changed = false
    for i in 0..<n {
      for j in 0..<np {
        if r[i * np + j] && !r[f[i] * np + fp[j]] {
          r[i * np + j] = false
          changed = true
        }
      }
    }
  }
  r
}

///|
/// 自雙模擬 R ⊆ S × S。
pub fn bisim_self(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Array[Bool] {
  greatest_bisim(f, obs, n, f, obs, n)
}

///|
/// T5-bisim-1 自雙模擬等價關係違規計數（自反 + 對稱 + 傳遞；0.0 = 精確等價關係）。
pub fn bisim_equivalence_residual(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Double {
  let r = bisim_self(f, obs, n)
  let mut bad = 0
  for i in 0..<n {
    if !r[i * n + i] {
      bad = bad + 1
    }
    for j in 0..<n {
      if r[i * n + j] != r[j * n + i] {
        bad = bad + 1
      }
      if r[i * n + j] {
        for k in 0..<n {
          if r[j * n + k] && !r[i * n + k] {
            bad = bad + 1
          }
        }
      }
    }
  }
  bad.to_double()
}

///|
/// 由等價關係矩陣 r（n×n）給出各元素所屬等價類代表元（最小索引）。
pub fn bisim_classes(r : Array[Bool], n : Int32) -> Array[Int32] {
  guard n >= 1 && r.length() == n * n else {
    abort("bisim_classes: shape mismatch")
  }
  [
    for i in 0..<n => {
      let mut rep = i
      for j in 0..<i {
        if r[i * n + j] {
          rep = j
          break
        }
      }
      rep
    }
  ]
}

///|
/// 將確定性轉移 `f : {0..n-1} → {0..n-1}` 嵌入為範疇1 確定性馬可夫核 `K_f`。
pub fn det_system_kernel(f : Array[Int32], n : Int32) -> @markov.Kernel {
  guard n >= 1 && f.length() == n else {
    abort("det_system_kernel: shape mismatch")
  }
  for i in 0..<n {
    guard f[i] >= 0 && f[i] < n else {
      abort("det_system_kernel: f[i] out of range")
    }
  }
  @markov.Kernel(rows=n, cols=n, fn(i, j) { if j == f[i] { 1.0 } else { 0.0 } })
}

///|
/// 將最大自雙模擬等價類轉為正準連續類編號 `Partition`（0..k-1）。
pub fn bisim_to_partition(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Partition {
  let r = bisim_self(f, obs, n)
  let reps = bisim_classes(r, n)
  let rep_to_cls = Array::make(n, -1)
  let mut k = 0
  let class_of = Array::make(n, 0)
  for i in 0..<n {
    let rep = reps[i]
    if rep_to_cls[rep] < 0 {
      rep_to_cls[rep] = k
      k = k + 1
    }
    class_of[i] = rep_to_cls[rep]
  }
  Partition(class_of)
}

///|
/// T5-bisim-2 商系統半共軛殘差：若兩狀態屬同一雙模擬類，其後繼必屬同一類（違規數）。
pub fn quotient_semiconjugacy_residual(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Double {
  let part = bisim_to_partition(f, obs, n)
  let mut bad = 0
  for i in 0..<n {
    for j in 0..<n {
      if part.class_of[i] == part.class_of[j] &&
        part.class_of[f[i]] != part.class_of[f[j]] {
        bad = bad + 1
      }
    }
  }
  bad.to_double()
}

///|
/// T5-bisim-3 雙模擬 ⟺ 精確強可聚併性橋接殘差：
/// 對任意有限確定系統 (f, obs)，其最大雙模擬分割 `π = bisim_to_partition(f, obs, n)`
/// 對確定性核 `K_f` 滿足 `coarsening_residual(K_f, π) == 0`，且商核 `Ḡ = coarsen_kernel(K_f, π)`
/// 為確定性商轉移核 `g(π(i)) = π(f(i))`（預先 O(n) 建代表元索引，避免 O(k²·n) 重複掃描）！
pub fn bisim_lumpability_bridge_residual(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Double {
  let kf = det_system_kernel(f, n)
  let part = bisim_to_partition(f, obs, n)
  let gbar = coarsen_kernel(kf, part)
  let r_lump = coarsening_residual_with(kf, part, gbar)
  // 預先 O(n) 建立每類代表元，再 O(k²) 建構確定性商核 g(c) = class_of[f[rep[c]]]
  let k = part.n_classes
  let rep_of = Array::make(k, -1)
  for i in 0..<n {
    let c = part.class_of[i]
    if rep_of[c] < 0 {
      rep_of[c] = i
    }
  }
  let g_det = @markov.Kernel(rows=k, cols=k, fn(c, c2) {
    if part.class_of[f[rep_of[c]]] == c2 {
      1.0
    } else {
      0.0
    }
  })
  max_err(r_lump, @markov.max_diff(gbar, g_det))
}

///|
/// T5-bisim-4 範疇2↔5 橋接殘差：
/// 構造與 `(f, obs)` 對應之確定性 `@optics.DynLens`（`o(i)=obs_idx(i)`, `put(i, _)=f(i)`, `step=K_f`），
/// 驗證 `@optics.dyn_bisim(d, d)` 必為 `bisim_self(f, obs, n)` 之子關係且深度 2 軌跡殘差 = 0。
pub fn bisim_dynlens_bridge_residual(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Double {
  validate_det_system(f, obs, n)
  // 將任意整數 obs 值壓縮為連續 0..m-1
  let uniq : Array[Int32] = []
  let obs_idx = Array::make(n, 0)
  for i in 0..<n {
    let v = obs[i]
    let mut found = -1
    for j in 0..<uniq.length() {
      if uniq[j] == v {
        found = j
        break
      }
    }
    if found < 0 {
      found = uniq.length()
      uniq.push(v)
    }
    obs_idx[i] = found
  }
  let m = uniq.length()
  let o_k = @markov.Kernel(rows=n, cols=m, fn(s, y) {
    if y == obs_idx[s] {
      1.0
    } else {
      0.0
    }
  })
  let put_k = @markov.Kernel(rows=n * m, cols=n, fn(r, next_s) {
    let s = r / m
    if next_s == f[s] {
      1.0
    } else {
      0.0
    }
  })
  let step_k = det_system_kernel(f, n)
  let dl = @optics.DynLens(get=o_k, put=put_k, step=step_k)
  let db = @optics.dyn_bisim(dl, dl)
  let bs = bisim_self(f, obs, n)
  let mut bad = 0.0
  for i in 0..<n {
    for j in 0..<n {
      if db[i * n + j] == 1 && !bs[i * n + j] {
        bad = bad + 1.0
      }
    }
  }
  let tr_e = @optics.dyn_trace_residual(dl, dl, 2)
  max_err(bad, tr_e)
}
