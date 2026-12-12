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
  let d = mk_det(2, [0, 1, 1])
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
pub(all) struct Wiring {
  sizes : Array[Int32] // 每條線的狀態空間大小（線數固定）
  layers : Array[Array[Kernel]] // 每層各線自同態核 boxes[i] : sizes[i]→sizes[i]
  perms : Array[Array[Int32]] // 每層路由 perms[L][i] = 線 i 之輸出去向線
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
  mk_kernel(total, total, fn(row, col) {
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
  if w.layers.length() != w.perms.length() {
    abort("eval_wiring: layers/perms length mismatch")
  }
  // 與 layer_kernel 同步的防溢位狀態空間檢查（先算出 id 的尺寸）
  let mut total = 1
  for s in w.sizes {
    if s < 1 {
      abort("eval_wiring: sizes must be >= 1")
    }
    if total > 4096 / s {
      abort("eval_wiring: state space exceeds 4096 (dense kernel limit)")
    }
    total = total * s
  }
  let mut cur = idn(total)
  let mut li = 0
  while li < w.layers.length() {
    let g = layer_kernel(w.sizes, w.layers[li], w.perms[li])
    cur = compose(g, cur)
    li = li + 1
  }
  cur
}
