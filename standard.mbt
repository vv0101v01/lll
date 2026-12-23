///|
/// 標準馬可夫範疇實例（FinStoch）與線路圖（wiring diagram）求值。
/// 定理：
///   T-std-1 【公理總檢】axiom_report()：(A1)–(A4) 全殘差 ≤ 1e-9；
///          (A5) 複製自然性對隨機態射【必不成立】（正殘差）而對確定態射成立
///          ——此即「馬可夫範疇不可宣告 copy 自然性」之可計算證據。
///   T-std-2 線路圖求值 = 層核之∘ 合成，故與層分割/括號化無關（(A1) 推論）。
///   T-std-3 確定盒 + 置換路由 ⇒ 整體確定（確定性子範疇對線路圖封閉）。

///|
/// 公理總檢報告（逐條 PASS/FAIL 字串）。
pub fn axiom_report() -> Array[String] {
  let out = Array::make(0, "")
  let f = random_kernel(2, 3, 1)
  let g = random_kernel(3, 2, 2)
  let h = random_kernel(2, 4, 3)
  let d = Kernel::det([0, 1, 1], cod=2)
  out.push(report("A1 id-left", law_id_left(f)))
  out.push(report("A1 id-right", law_id_right(f)))
  out.push(report("A1 assoc", law_assoc(f, g, h)))
  out.push(report("A2 swap-involution", law_swap_involute(2, 3)))
  out.push(report("A2 reassoc", law_reassoc(2, 3, 2)))
  out.push(report("A2 tensor-functorial", law_tensor_functorial(f, g, f, g)))
  out.push(report("A2 tensor-unit", law_tensor_unit(f)))
  out.push(report("A3 copy-coassoc", law_copy_coassoc(3)))
  out.push(report("A3 copy-counit", law_copy_counit(3)))
  out.push(report("A3 copy-swap", law_copy_swap(3)))
  out.push(report("A4 discard-unique", law_discard_unique(discard(3))))
  let nat = law_copy_naturality(f)
  out.push(
    if nat > 1.0e-9 {
      "A5 copy non-naturality (stochastic f): PASS"
    } else {
      "A5 copy non-naturality (stochastic f): FAIL"
    },
  )
  out.push(report("A5 copy naturality (det f)", law_copy_naturality(d)))
  out
}

///|
fn report(name : String, r : Double) -> String {
  if r <= 1.0e-9 {
    name + ": PASS"
  } else {
    name + ": FAIL(residual=\{r})"
  }
}

///|
pub struct Wiring {
  sizes : Array[Int32] // 每條線的狀態空間大小（線數固定）
  layers : Array[Array[Kernel]] // 每層各線自同態核 boxes[i] : sizes[i]→sizes[i]
  perms : Array[Array[Int32]] // 每層路由 perms[L][i] = 線 i 之輸出去向線
}

///|
/// 不變量：每層恰有一份路由；每條線的狀態空間非空；總狀態空間 ≤ 4096（稠密核上限）。
pub fn Wiring::Wiring(
  sizes~ : Array[Int32],
  layers~ : Array[Array[Kernel]],
  perms~ : Array[Array[Int32]],
) -> Wiring {
  if layers.length() != perms.length() {
    abort("Wiring: layers/perms length mismatch")
  }
  let mut total = 1
  for s in sizes {
    if s < 1 {
      abort("Wiring: sizes must be >= 1")
    }
    if total > 4096 / s {
      abort("Wiring: state space exceeds 4096 (dense kernel limit)")
    }
    total = total * s
  }
  { sizes, layers, perms, }
}

///|
/// 一層的整體核：G[in][out] = Π_i boxes[i](in_i → out_{perm[i]})。
/// 要求 sizes[perm[i]] = sizes[i]（路由保型）。
pub fn layer_kernel(
  sizes : Array[Int32],
  boxes : Array[Kernel],
  perm : Array[Int32],
) -> Kernel {
  let n = sizes.length()
  if n < 1 {
    abort("layer_kernel: empty layer")
  }
  if boxes.length() != n || perm.length() != n {
    abort("layer_kernel: layer shape mismatch")
  }
  let seen = Array::make(n, false)
  for i in 0..<n {
    if sizes[i] < 1 {
      abort("layer_kernel: sizes must be >= 1")
    }
    if boxes[i].rows != sizes[i] || boxes[i].cols != sizes[i] {
      abort("layer_kernel: boxes must be wire endomorphisms")
    }
    let t = perm[i]
    if t < 0 || t >= n || seen[t] || sizes[t] != sizes[i] {
      abort("layer_kernel: perm must be a size-preserving bijection")
    }
    seen[t] = true
  }
  // strides_before[i] = Π_{j<i} sizes[j]（線 0 為最高位）
  let sb = Array::make(n, 1)
  for i in 1..<n {
    sb[i] = sb[i - 1] * sizes[i - 1]
  }
  // 先檢查再乘：防 Int32 溢位繞回，並上限化稠密核狀態空間
  let mut total = 1
  for s in sizes {
    if total > 4096 / s {
      abort("layer_kernel: state space exceeds 4096 (dense kernel limit)")
    }
    total = total * s
  }
  Kernel(rows=total, cols=total, fn(row, col) {
    let mut p = 1.0
    for i in 0..<n {
      let inn = row / sb[i] % sizes[i]
      let out_pos = perm[i]
      let outv = col / sb[out_pos] % sizes[out_pos]
      p = p * at(boxes[i], inn, outv)
    }
    p
  })
}

///|
/// 線路圖求值：自左合成各層（cur ← G_L ∘ cur）。
pub fn eval_wiring(w : Wiring) -> Kernel {
  let mut cur = idn(w.sizes.fold(init=1, (a, s) => a * s))
  for li, boxes in w.layers {
    cur = compose(layer_kernel(w.sizes, boxes, w.perms[li]), cur)
  }
  cur
}
