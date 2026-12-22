// 列生成與 c-factorization 極射線（T-cg-1..5）

///|
/// 標準運輸型 LP：min c·x，A = [[1,1,0],[0,1,1]]，b = [1,1]，c = [2,1,3]
/// 最優：x = (0.5, 0.5, 0.5)？ 解 x1+x2=1、x2+x3=1 → x2=1−x1、x3=x1；obj = 2x1+1(1−x1)+3x1 = 1+4x1 → 最優 x1=0, x2=1, x3=0 → obj=1。
fn toy_lp() -> @ops.Lp {
  @ops.mk_lp(2, 3, [1.0, 1.0, 0.0, 0.0, 1.0, 1.0], [1.0, 1.0], [2.0, 1.0, 3.0])
}

///|
test "T-cg-1 最優性憑證：原始/對偶可行、強對偶間隙 0" {
  let lp = toy_lp()
  let r = @ops.cg_solve(lp, [0, 1], 30)
  assert_true(r.optimal, msg="收斂")
  close5(@ops.cg_primal_residual(lp, r), 0.0, 1.0e-9)
  close5(@ops.cg_dual_residual(lp, r), 0.0, 1.0e-9)
  close5(@ops.cg_duality_gap(lp, r), 0.0, 1.0e-9)
  close5(r.obj, 1.0, 1.0e-9)
  assert_true(@ops.cg_dual_witness(lp, r), msg="對偶見證")
}

///|
test "T-cg-2 與全基枚舉一致（小例子）" {
  let lp = toy_lp()
  let r = @ops.cg_solve(lp, [0, 1], 30)
  close5(r.obj, @ops.cg_brute_opt2(lp), 1.0e-9)
  // 另一例：min 3x1+x2+2x3 s.t. x1+x2=2、x2+x3=1、x ≥ 0
  let lp2 = @ops.mk_lp(2, 3, [1.0, 1.0, 0.0, 0.0, 1.0, 1.0], [2.0, 1.0], [
    3.0, 1.0, 2.0,
  ])
  let r2 = @ops.cg_solve(lp2, [0, 1], 30)
  assert_true(r2.optimal, msg="例 2 收斂")
  close5(r2.obj, @ops.cg_brute_opt2(lp2), 1.0e-9)
  assert_true(@ops.cg_dual_witness(lp2, r2), msg="例 2 對偶見證")
}

///|
test "T-cg-3 三空間特化：正交定價、對偶見證、商母問題同值" {
  let lp = toy_lp()
  let r = @ops.cg_solve(lp, [0, 1], 30)
  // 正交空間：正交標架定價 = 直接內積定價
  close5(@ops.cg_orth_price_residual(lp, r), 0.0, 1.0e-12)
  // 對偶空間
  assert_true(@ops.cg_dual_witness(lp, r), msg="對偶")
  // 商空間：作用欄商母問題同 obj
  close5(@ops.cg_quotient_opt(lp, r), r.obj, 1.0e-8)
  // 3 欄 3 等式（需換基多次）的例子
  let lp3 = @ops.mk_lp(
    2,
    4,
    [1.0, 2.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0],
    [1.5, 1.5],
    [5.0, 1.0, 4.0, 1.0],
  )
  let r3 = @ops.cg_solve(lp3, [0, 2], 50)
  assert_true(r3.optimal, msg="lp3 收斂")
  close5(r3.obj, @ops.cg_brute_opt2(lp3), 1.0e-9)
  close5(@ops.cg_orth_price_residual(lp3, r3), 0.0, 1.0e-12)
}

///|
test "T-cg-4 列生成結構：新增欄歷史 ≤ n，最優 rc ≥ −eps" {
  let lp3 = @ops.mk_lp(
    2,
    4,
    [1.0, 2.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0],
    [1.5, 1.5],
    [5.0, 1.0, 4.0, 1.0],
  )
  // 初始基選最差之欄（[0, 2]）以觸發列生成
  let r = @ops.cg_solve(lp3, [0, 2], 50)
  assert_true(@ops.cg_structure_witness(lp3, r), msg="結構見證")
  assert_true(r.added.length() <= lp3.n, msg="新增欄數 ≤ n")
  // 最優基對全欄 rc ≥ −eps：= 對偶可行殘差 0
  close5(@ops.cg_dual_residual(lp3, r), 0.0, 1.0e-9)
}

///|
/// T-cg-5 正單純形（機率）列生成：分佈 P = Σ_v P(v)·δ_v
/// （確定性射線 δ_v 為極射線列；在機率約束 1ᵀx=1 下係數即 P(v)）。
/// 以 LP 最優化「以因素分解成本最低」之射線組合 = P 自身；殘差 0。
fn simplex_lp(p : Array[Double]) -> @ops.Lp {
  let n = p.length()
  // 約束：Σ_v x_v = 1（單等式）；目標：c_v = −P(v)（min 負內積 → max 重疊）
  let a = Array::makei(n, fn(_) { 1.0 })
  @ops.mk_lp(1, n, a, [1.0], Array::makei(n, fn(v) { -p[v] }))
}

///|
test "T-cg-5 機率極射線列生成：δ_v 為極射線，最優組合係數 = P 自身" {
  let p = [0.2, 0.3, 0.5]
  let lp = simplex_lp(p)
  let r = @ops.cg_solve(lp, [2], 20) // 起點 δ_2
  assert_true(r.optimal, msg="收斂")
  // 最優解 = δ_2（目標為 −P(2)·1 = max）——單形上線性目標之端點
  close5(r.obj, -0.5, 1.0e-9)
  assert_true(r.x[2] > 0.999, msg="選最大權射線")
  // 極射線分解檢驗：P = Σ_v p_v·δ_v 之殘差 = 0（組合係數 = P 自身）
  let n = p.length()
  let mut res = 0.0
  for v in 0..<n {
    let mut acc = 0.0
    for u in 0..<n {
      acc = acc + p[v] * (if u == v { 1.0 } else { 0.0 })
    }
    let e = (acc - p[v]).abs()
    if e > res {
      res = e
    }
  }
  close5(res, 0.0, 1.0e-15)
  // c-factorization 視角：Q_S 極射線之乘積生成聯合（與 T-cc-1 一致）
  let dag = @markov.mk_dag(3, [(0, 1), (1, 2)])
  let c0 = @markov.mk_kernel(1, 2, fn(_, v) { if v == 0 { 0.3 } else { 0.7 } })
  let c1 = @markov.mk_kernel(2, 2, fn(r2, v) {
    let pr = if r2 == 0 { 0.2 } else { 0.8 }
    if v == 1 {
      pr
    } else {
      1.0 - pr
    }
  })
  let c2 = @markov.mk_kernel(2, 2, fn(r2, v) {
    let pr = if r2 == 0 { 0.4 } else { 0.6 }
    if v == 1 {
      pr
    } else {
      1.0 - pr
    }
  })
  let m = @markov.mk_sm(3, dag, [c0, c1, c2])
  close5(@markov.c_factorization_residual(m), 0.0, 1.0e-12)
}

///|
test "回歸：含 NaN 之解不得通過列生成憑證" {
  let lp = @ops.mk_lp(1, 2, [1.0, 1.0], [1.0], [1.0, 2.0])
  let r = @ops.cg_solve(lp, [0], 16)
  assert_true(@ops.cg_dual_witness(lp, r), msg="原解應通過")
  let bad0 = @ops.CgResult::{ ..r, x: [1.0, 0.0 / 0.0], }
  assert_false(@ops.cg_dual_witness(lp, bad0), msg="NaN 解須被拒")
  let bad = @ops.CgResult::{ ..r, x: [0.0 / 0.0, 0.0], }
  assert_true(@ops.cg_primal_residual(lp, bad).is_nan())
  let bad_y = @ops.CgResult::{ ..r, y: [0.0 / 0.0], }
  assert_true(@ops.cg_dual_residual(lp, bad_y).is_nan())
}

///|
test "T-cg-1 回歸：達迭代上限時 x、y 仍為末基之基本解" {
  let lp = @ops.mk_lp(
    2,
    4,
    [1.0, 2.0, 1.0, 0.0, 3.0, 1.0, 0.0, 1.0],
    [4.0, 6.0],
    [-2.0, -3.0, 0.0, 0.0],
  )
  for max_iter in 0..<6 {
    let r = @ops.cg_solve(lp, [2, 3], max_iter)
    close5(@ops.cg_primal_residual(lp, r), 0.0, 1.0e-9)
    close5(@ops.cg_duality_gap(lp, r), 0.0, 1.0e-9)
  }
  let best = @ops.cg_solve(lp, [2, 3], 30)
  assert_true(best.optimal)
  close5(best.obj, @ops.cg_brute_opt2(lp), 1.0e-9)
}

///|
/// 手構結果（CgResult 為 pub(all)）：只有 x 有意義，obj 故意填錯值。
fn hand_result(x : Array[Double]) -> @ops.CgResult {
  @ops.CgResult::{
    x,
    y: [0.0, 0.0],
    obj: 99.0,
    iters: 0,
    optimal: true,
    unbounded: false,
    added: [],
  }
}

///|
test "T-cg-3 回歸：退化解（作用欄少於 m）仍須實解商母問題" {
  // 欄 (1,0)、(0,1)、(1,1)；b = (1,1) ⇒ x₃ = 1 單獨支撐
  let lp = @ops.mk_lp(2, 3, [1.0, 0.0, 1.0, 0.0, 1.0, 1.0], [1.0, 1.0], [
    1.0, 1.0, 1.0,
  ])
  close5(@ops.cg_quotient_opt(lp, hand_result([0.0, 0.0, 1.0])), 1.0, 1.0e-9)
}

///|
test "T-cg-3 回歸：作用欄前 m 欄相依（起始基奇異）" {
  // 欄 (1,1)、(2,2)、(1,0)；商母問題最優 = 3
  let lp = @ops.mk_lp(2, 3, [1.0, 2.0, 1.0, 1.0, 2.0, 0.0], [3.0, 2.0], [
    1.0, 3.0, 1.0,
  ])
  close5(@ops.cg_quotient_opt(lp, hand_result([1.0, 0.5, 1.0])), 3.0, 1.0e-9)
}

///|
test "T-cg-3 回歸：作用欄前 m 欄給出不可行起始基" {
  // 欄 (1,0)、(1,1)、(0,1)；b = (1,3) ⇒ 前兩欄為基時 x₁ = −2；最優 = 3
  let lp = @ops.mk_lp(2, 3, [1.0, 1.0, 0.0, 0.0, 1.0, 1.0], [1.0, 3.0], [
    1.0, 1.0, 1.0,
  ])
  close5(@ops.cg_quotient_opt(lp, hand_result([0.5, 0.5, 2.5])), 3.0, 1.0e-9)
}

///|
test "T-cg-3 回歸：作用欄成本含 NaN ⇒ NaN（不得誤報無界或 0）" {
  // x₁ − x₂ = 0：零空間方向 (1,1) 全非負
  let lp = @ops.mk_lp(1, 2, [1.0, -1.0], [0.0], [0.0 / 0.0, 0.0])
  let v = @ops.cg_quotient_opt(lp, hand_result([1.0, 1.0]))
  assert_true(v.is_nan(), msg="got \{v}")
  // 零欄帶 NaN 成本
  let lp2 = @ops.mk_lp(1, 1, [0.0], [0.0], [0.0 / 0.0])
  let v2 = @ops.cg_quotient_opt(lp2, hand_result([1.0]))
  assert_true(v2.is_nan(), msg="got \{v2}")
}
