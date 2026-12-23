///|
/// Category 5 除錯迴歸測試（紅→綠驗證）：
/// 1. `coarsening_residual` 必須為列 L¹ 缺陷 r₁，方對任意 Dirac 分佈滿足 T5-qc-2（L¹ ≤ r₁）。
/// 2. `trace_vanishing_residual` 須由真兩次 `partial_trace` 複合，不可偷清零非對角項。
/// 3. `intertwiner_*_residual` 須為連續定量殘差 ‖S·A − B·S‖，不可為離散 0/1。
/// 4. `matmul_tiled` 須支援 n % bs != 0 之一般尾塊。
/// 5. `cg_orth_price_residual` 須對實際最優基底矩陣 A_B 正交化（不可對單位矩陣 I_m 恆真驗收）。

///|
test "REG-1 coarsen: T5-qc-2 對 Dirac 分佈 L¹ ≤ r 緊確成立" {
  // 類 {0,1} 內 row0→類0=0.9, row1→類0=0.1，商核 Ḡ(0,·)=[0.5,0.5]
  // 舊 L∞ 殘差給 0.4，但對 δ₀ 之實際 L¹ 誤差為 |0.9-0.5|+|0.1-0.5| = 0.8 > 0.4！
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
  let part = @ops.Partition([0, 0, 1, 1])
  let r = @ops.coarsening_residual(rk, part)
  for x in 0..<4 {
    let d = @markov.dirac(4, x)
    let l1 = @ops.bounded_loss_l1(rk, part, d)
    assert_true(
      l1 <= r + 1.0e-12,
      msg="L¹(δ_x) ≤ r₁ must hold for every Dirac",
    )
  }
  // 緊確性：sup_x L¹(δ_x) = r₁ = 0.8
  assert_true((r - 0.8).abs() < 1.0e-12, msg="exact tight row-L¹ defect = 0.8")
}

///|
test "REG-2 dyncat: intertwiner 殘差須為連續矩陣範數（非離散 0/1）" {
  let a = [1.0, 0.0, 0.0, 2.0]
  let b = [1.0, 0.0, 0.0, 2.0]
  let c = [1.0, 0.0, 0.0, 2.0]
  // 微擾 s1：非對角 1e-3 → S·A - B·S 範數應為 1e-3 級，非跳變 1.0
  let s1 = [1.0, 1.0e-3, 0.0, 1.0]
  let s2 = [1.0, 0.0, 0.0, 1.0]
  let res = @ops.intertwiner_vertical_residual(s1, s2, a, b, c, 2)
  assert_true(res > 1.0e-4 && res < 1.0e-2, msg="continuous residual ~1e-3")
}

///|
test "REG-3 perf5: matmul_tiled 支援 n % bs != 0 一般方陣" {
  let n = 5
  let a = Array::makei(n * n, fn(idx) { ((idx * 3 + 1) % 7).to_double() * 0.25 })
  let b = Array::makei(n * n, fn(idx) { ((idx * 5 + 2) % 7).to_double() * 0.25 })
  let r = @edsl_low.tile_residual(a, b, n, 2)
  assert_true(r < 1.0e-12, msg="tiled 5x5 with bs=2 matches naive")
}

///|
test "REG-4 traced: trace_vanishing_residual 真兩次 partial_trace 複合" {
  // 稠密非對角矩陣 f : (2·2·2) → (2·2·2)
  let f = [ for t in 0..<64 => ((t * 11 + 5) % 13 - 6).to_double() * 0.2 ]
  let tr_y = @ops.partial_trace(f, 4, 4, 2)
  let nested = @ops.partial_trace(tr_y, 2, 2, 2)
  let direct = @ops.partial_trace(f, 2, 2, 4)
  for i in 0..<4 {
    assert_true((nested[i] - direct[i]).abs() < 1.0e-12, msg="nested = direct")
  }
  assert_true(
    @ops.trace_vanishing_residual(f, 2, 2, 2, 2) < 1.0e-12,
    msg="vanishing residual 0",
  )
}

///|
test "REG-5 colgen: cg_orth_price_residual 對真實斜交基底 A_B 正交化並拒絕秩虧 LP" {
  // 斜交非單位基底 LP：min 3x0 + 2x1 + 5x2 s.t. [2 1 1; 1 3 0] x = [4, 7]
  let lp = @ops.Lp(a=[2.0, 1.0, 1.0, 1.0, 3.0, 0.0], b=[4.0, 7.0], c=[
    3.0, 2.0, 5.0,
  ])
  let res = @ops.cg_solve(lp, [0, 1], 40)
  assert_true(res.optimal, msg="skew basis LP optimal")
  assert_true(
    @ops.cg_orth_price_residual(lp, res) < 1.0e-10,
    msg="real A_B orthonormal frame pricing matches direct",
  )
  assert_true(@ops.cg_structure_witness(lp, res), msg="structure witness")
  // 反例：秩虧 LP（第二列 = 2 × 第一列）不得被正交定價恆真放過！
  let bad_lp = @ops.Lp(a=[1.0, 2.0, 3.0, 2.0, 4.0, 6.0], b=[1.0, 2.0], c=[
    1.0, 1.0, 1.0,
  ])
  let fake_r = @ops.CgResult::{
    x: [1.0, 0.0, 0.0],
    y: [1.0, 0.0],
    obj: 1.0,
    iters: 1,
    optimal: true,
    unbounded: false,
    added: [],
  }
  assert_true(
    @ops.cg_orth_price_residual(bad_lp, fake_r) > 0.5,
    msg="rank-deficient LP rejected (not tautological I_m)",
  )
}

///|
test "REG-6 coarsen: lumpability_refine 對 tol > 0 須嚴格滿足 coarsening_residual ≤ tol" {
  // 類 0 = {0,1,2,3} 至兩類轉移輪廓：[0.5,0.5], [0.7,0.3], [0.7,0.3], [0.3,0.7]
  // 類平均 Ḡ(0,·) = [0.55, 0.45]，狀態 3 離平均 L¹ = 0.50 > tol = 0.40；
  // 舊貪婪演算法以半徑 tol 歸類全落入同類並提前退出，違反後置條件！
  let k5 = @markov.Kernel(rows=5, cols=5, fn(i, j) {
    let p0 = if i == 0 {
      0.5
    } else if i == 1 || i == 2 {
      0.7
    } else if i == 3 {
      0.3
    } else {
      0.2
    }
    if j < 4 {
      p0 * 0.25
    } else {
      1.0 - p0
    }
  })
  let p5 = @ops.Partition([0, 0, 0, 0, 1])
  let tol = 0.4
  let refined = @ops.lumpability_refine(k5, p5, tol)
  assert_true(
    @ops.coarsening_residual(k5, refined) <= tol + 1.0e-12,
    msg="lumpability_refine must satisfy residual <= tol",
  )
}

///|
test "REG-7 odsys: opensys_minimize 同時消除不可控與不可觀測狀態（完整 Kalman 極小實現）" {
  // 狀態 0 可控可觀測；狀態 1 不可控（B[1]=0、A 對角）但可觀測（C[1]=1）；
  // 狀態 2 不可觀測（C[2]=0）但可控（B[2]=2）→ 真正 Kalman 極小維度為 1（非 2）！
  let s = @ops.OpenSys(
    ns=3,
    ni=1,
    no=1,
    a=[0.5, 0.0, 0.0, 0.0, 0.9, 0.0, 0.0, 0.0, 0.7],
    b=[1.0, 0.0, 2.0],
    c=[1.0, 1.0, 0.0],
    d=[0.2],
  )
  let smin = @ops.opensys_minimize(s)
  assert_true(
    smin.ns == 1,
    msg="Kalman minimal dimension = 1 (removes uncontrollable + unobservable)",
  )
  let us = [[1.0], [-0.5], [0.8], [0.3], [-1.0]]
  let y1 = @ops.behavior(s, [0.0, 0.0, 0.0], us)
  let y2 = @ops.behavior(smin, [0.0], us)
  assert_true(
    @ops.stream_max_diff(y1, y2) < 1.0e-12,
    msg="exact I/O preservation",
  )
}

///|
test "panic REG-8 circuit: circuit_optimize 拒絕型別不合線路" {
  let bad : @ops.Circuit = @ops.CSeq(
    @ops.CWire(5),
    @ops.CBox(@ops.TypedOp(inn=2, out=2, [1.0, 0.0, 0.0, 1.0])),
  )
  let _ = @ops.circuit_optimize(bad)
}

///|
test "panic REG-9 circuit: circuit_compress_rank 拒絕型別不合線路" {
  let bad : @ops.Circuit = @ops.CSeq(
    @ops.CBox(@ops.TypedOp(inn=2, out=3, [1.0, 0.0, 0.0, 1.0, 1.0, 1.0])),
    @ops.CWire(2),
  )
  let _ = @ops.circuit_compress_rank(bad)
}
