// 有界損失商圖壓縮（T5-qc-1..4）

///|
/// 對稱可集中鏈：4 態，2 類 {0,1}、{2,3}，組內相同轉移（強可集中）。
fn lumpable_chain() -> (@markov.Kernel, @ops.Partition) {
  // K = [[0.6,0.2 | 0.1,0.1],[0.6,0.2 | 0.1,0.1],[0.15,0.15|0.4,0.3],[0.15,0.15|0.4,0.3]]
  let k = @markov.Kernel(rows=4, cols=4, fn(i, j) {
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
  let part = @ops.Partition([0, 0, 1, 1])
  (k, part)
}

///|
test "T5-qc-1/2 商壓縮：缺陷 0 於可集中鏈、L¹ 界 ≤ r" {
  let (k, part) = lumpable_chain()
  close5(@ops.coarsening_residual(k, part), 0.0, 1.0e-12)
  // 壓縮維度 2 ≤ 4
  let g = @ops.coarsen_kernel(k, part)
  assert_eq(g.rows, 2)
  assert_true(@markov.is_stochastic(g), msg="商核列隨機")
  // L¹ 界 ≤ r = 0 ⟹ 精確相等
  let mu = @markov.Kernel::dist(4, fn(x) { [0.1, 0.2, 0.3, 0.4][x] })
  close5(@ops.bounded_loss_l1(k, part, mu), 0.0, 1.0e-12)
  // 非可集中例（一般隨機核）：r > 0 且 L¹ ≤ r
  let rk = @markov.random_kernel(4, 4, 91)
  let r = @ops.coarsening_residual(rk, part)
  assert_true(r > 1.0e-6, msg="隨機核非可集中")
  assert_true(@ops.bounded_loss_l1(rk, part, mu) <= r + 1.0e-9, msg="L¹ ≤ r")
}

///|
test "T5-qc-3 同態精確：r = 0 ⟹ π_*(Kᵗ) = Ḡᵗ（t=1..4）" {
  let (k, part) = lumpable_chain()
  close5(@ops.homomorphism_residual(k, part, 4), 0.0, 1.0e-10)
  // 非同態退避（巨大殘差）
  let rk = @markov.random_kernel(4, 4, 92)
  assert_true(
    @ops.homomorphism_residual(rk, part, 1) > 1.0e10,
    msg="非同態不適用",
  )
}

///|
test "T5-qc-4 函子性有界：複合鏈之粗粒化誤差 ≤ r₁ + r₂" {
  // 兩個可集中之同構分割鏈：複合仍可集中
  let (k1, part) = lumpable_chain()
  let k2 = @markov.Kernel(rows=4, cols=4, fn(i, j) {
    let ri = if i < 2 { 0 } else { 1 }
    let cj = if j < 2 { 0 } else { 1 }
    if ri == 0 {
      if cj == 0 {
        0.7
      } else {
        0.3
      }
    } else if cj == 0 {
      0.2
    } else {
      0.8
    }
  })
  let r1 = @ops.coarsening_residual(k1, part)
  let r2 = @ops.coarsening_residual(k2, part)
  let l1 = @ops.coarsen_functor_l1(k1, k2, part)
  assert_true(l1 <= r1 + r2 + 1.0e-9, msg="L¹ ≤ r1+r2")
  // 同態時嚴格為 0
  close5(l1, 0.0, 1.0e-10)
  // 隨機鏈族：界仍成立
  let a = @markov.random_kernel(4, 4, 93)
  let b = @markov.random_kernel(4, 4, 94)
  let l1b = @ops.coarsen_functor_l1(a, b, part)
  let ra = @ops.coarsening_residual(a, part)
  let rb = @ops.coarsening_residual(b, part)
  assert_true(l1b <= ra + rb + 1.0e-9, msg="一般情形界成立")
}

///|
test "T5-qc-5/6/7 三空間特化：類均勻投影、交換圖配對、商同態分割條件" {
  assert_true(@ops.qc_orth_check(), msg="qc_orth 正交")
  assert_true(@ops.qc_dual_check(), msg="qc_dual 對偶")
  assert_true(@ops.qc_quot_check(), msg="qc_quot 商")
}

///|
test "of_labels：空標籤略去、類號依標籤次序；已緊密時等於直接建構" {
  assert_eq(@ops.Partition::of_labels([7, 2, 7, 5]).class_of, [2, 0, 2, 1])
  assert_eq(@ops.Partition::of_labels([7, 2, 7, 5]).n_classes, 3)
  assert_eq(
    @ops.Partition::of_labels([0, 1, 1, 0]),
    @ops.Partition([0, 1, 1, 0]),
  )
}
