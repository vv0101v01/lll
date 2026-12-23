///|
/// Category 5 結構重構、衍生演算法、三空間特化與跨範疇（Cat 1–4 ↔ Cat 5）橋接測試。

///|
test "T5-typed-3/4 Cat 1↔5 函子橋接、OperadMorphism trait、三空間與 Tile 複合" {
  let f = @markov.random_kernel(2, 3, 51)
  let g = @markov.random_kernel(3, 2, 52)
  close5(@ops.op_markov_functor_residual(f, g), 0.0, 1.0e-12)
  let op_f = @ops.op_from_markov(f)
  assert_true(
    @ops.is_col_stochastic_op(op_f),
    msg="transpose of Markov is col-stochastic",
  )
  close5(@markov.max_diff(@ops.op_to_markov(op_f), f), 0.0, 1.0e-12)
  // OperadMorphism trait（MoonBit 1.0 顯式 trait 呼叫）
  assert_true(@ops.OperadMorphism::dom(op_f) == 2, msg="trait dom")
  assert_true(@ops.OperadMorphism::cod(op_f) == 3, msg="trait cod")
  close5(
    @markov.max_diff(@ops.OperadMorphism::to_kernel(op_f), op_f.m),
    0.0,
    1.0e-12,
  )
  // 三空間特化（正交／對偶／商）
  assert_true(@ops.op_orth_check(), msg="TypedOp orth check")
  assert_true(@ops.op_dual_check(), msg="TypedOp dual check")
  assert_true(@ops.op_quot_check(), msg="TypedOp quot check")
  // 效能層 Tile 複合直接橋接 TypedOp 
  let op_g = @ops.op_from_markov(g)
  close5(
    @ops.op_max_diff(
      @ops.op_compose(op_g, op_f),
      @ops.op_compose_tiled(op_g, op_f, 2),
    ),
    0.0,
    1.0e-12,
  )
  // 伴隨與張量對照逐元素公式
  let adj = op_f.adjoint()
  assert_eq((adj.inn, adj.out), (op_f.out, op_f.inn))
  let ten = @ops.op_tensor(op_f, op_g)
  for i in 0..<op_f.out {
    for j in 0..<op_f.inn {
      let fij = @markov.at(op_f.m, i, j)
      close5(@markov.at(adj.m, j, i), fij, 1.0e-12)
      for p in 0..<op_g.out {
        for q in 0..<op_g.inn {
          close5(
            @markov.at(ten.m, i * op_g.out + p, j * op_g.inn + q),
            fij * @markov.at(op_g.m, p, q),
            1.0e-12,
          )
        }
      }
    }
  }
}

///|
test "T5-circuit-3/4/5 Circuit AST 代數優化器、第一同構低秩壓縮與 Cat 1 Expr 編譯" {
  let a = @ops.TypedOp(inn=2, out=2, [0.5, 1.0, -0.5, 2.0])
  let b = @ops.TypedOp(inn=2, out=2, [1.0, 0.25, 0.5, -1.0])
  // 含冗餘單位線、對合編織、可融合並聯串聯、與偏跡拉直之複雜線路
  let raw : @ops.Circuit = @ops.CSeq(
    @ops.CSeq(@ops.CWire(2), @ops.CBox(a)),
    @ops.CSeq(
      @ops.CTrace(2, @ops.CSwap(2, 2)),
      @ops.CSeq(@ops.CBox(b), @ops.CWire(2)),
    ),
  )
  let opt = @ops.circuit_optimize(raw)
  close5(
    @ops.op_max_diff(@ops.circuit_eval(raw), @ops.circuit_eval(opt)),
    0.0,
    1.0e-12,
  )
  assert_true(
    @ops.circuit_size(opt) < @ops.circuit_size(raw),
    msg="strict size reduction",
  )
  assert_true(@ops.circuit_size(opt) == 1, msg="collapses to single CBox")
  // 編織對合消除 + 並聯單位線融合
  let sw_cancel : @ops.Circuit = @ops.CSeq(
    @ops.CSwap(2, 3),
    @ops.CSeq(@ops.CSwap(3, 2), @ops.CPar(@ops.CWire(2), @ops.CWire(3))),
  )
  let sw_opt = @ops.circuit_optimize(sw_cancel)
  close5(
    @ops.op_max_diff(@ops.circuit_eval(sw_cancel), @ops.circuit_eval(sw_opt)),
    0.0,
    1.0e-12,
  )
  assert_true(
    @ops.circuit_size(sw_opt) == 1,
    msg="swap involution collapses to CWire(6)",
  )
  // 第一同構低秩瓶頸壓縮：6×6 秩 2 算子 FLOPs 自 36 降為 24，零語意誤差
  let u = [1.0, 0.0, 2.0, -1.0, 0.5, 1.0]
  let v = [0.0, 1.0, -1.0, 2.0, 1.0, -0.5]
  let low_rank = @ops.TypedOp(
    inn=6,
    out=6,
    [
      for t in 0..<36 => {
        (t / 6 + 1).to_double() * u[t % 6] +
        (t / 6 % 2 + 1).to_double() * v[t % 6]
      }
    ],
  )
  let c_dense : @ops.Circuit = @ops.CBox(low_rank)
  let c_comp = @ops.circuit_compress_rank(c_dense)
  close5(
    @ops.op_max_diff(@ops.circuit_eval(c_dense), @ops.circuit_eval(c_comp)),
    0.0,
    1.0e-10,
  )
  assert_true(
    @ops.circuit_flops(c_comp) < @ops.circuit_flops(c_dense),
    msg="FLOPs strictly reduced",
  )
  assert_true(@ops.circuit_flops(c_comp) == 24, msg="2*(6+6) = 24 < 36")
  // Cat 1 @edsl_low.Expr → Cat 5 Circuit 編譯橋接（含 EFork / EDup / EDisc / EPar）
  let k1 = @markov.random_kernel(2, 3, 61)
  let k2 = @markov.random_kernel(2, 2, 62)
  let k3 = @markov.random_kernel(3, 2, 63)
  let expr : @edsl_low.Expr = @edsl_low.EComp(
    @edsl_low.EFork(@edsl_low.EAtom(k1), @edsl_low.EAtom(k2)),
    @edsl_low.EPar(@edsl_low.EAtom(k3), @edsl_low.EDisc(2)),
  )
  close5(@ops.circuit_markov_bridge_residual(expr), 0.0, 1.0e-12)
}

///|
test "T5-trace-3b/5 一般線性反自然性、矩陣 Neumann 回饋跡與三空間" {
  // 非確定性一般線性算子 g : 3 → 2
  let f = @ops.TypedOp(
    inn=4,
    out=6,
    [
      for t in 0..<24 => ((t * 5 + 1) % 9 - 4).to_double() * 0.25
    ],
  )
  let g = @ops.TypedOp(inn=3, out=2, [0.5, -1.0, 0.25, 1.5, 0.0, -0.75])
  close5(@ops.trace_dinaturality_op(f, g, 2, 2, 2, 3), 0.0, 1.0e-12)
  // 三空間特化（正交／對偶／商，含矩陣 Neumann 回饋收斂）
  assert_true(@ops.trace_orth_check(), msg="trace orth check")
  assert_true(@ops.trace_dual_check(), msg="trace dual check")
  assert_true(@ops.trace_quot_check(), msg="trace quot check")
}

///|
test "T5-poly-3/4/5 Dirichlet 張量、PolyLens 範疇律、Yoneda 與 Cat 2 DynLens 橋接" {
  let p = @ops.Poly([2, 1])
  let q = @ops.Poly([3, 0])
  let r = @ops.Poly([1, 2])
  // Dirichlet 張量結合律與交換律
  assert_true(
    @ops.poly_equiv(
      @ops.poly_tensor(@ops.poly_tensor(p, q), r),
      @ops.poly_tensor(p, @ops.poly_tensor(q, r)),
    ),
    msg="poly_tensor associative",
  )
  assert_true(
    @ops.poly_equiv(@ops.poly_tensor(p, q), @ops.poly_tensor(q, p)),
    msg="poly_tensor commutative",
  )
  // PolyLens 結合律與 Yoneda 自然變換
  let p1 = @ops.Poly([3, 2])
  let p2 = @ops.Poly([2, 1, 2])
  let p3 = @ops.Poly([1, 2])
  let p4 = @ops.Poly([1])
  let f = @ops.PolyLens(src=p1, dst=p2, on_pos=[0, 2], on_dir=[[2, 0], [1, 0]])
  let g = @ops.PolyLens(src=p2, dst=p3, on_pos=[1, 0, 1], on_dir=[
    [1, 0],
    [0],
    [0, 1],
  ])
  let h = @ops.PolyLens(src=p3, dst=p4, on_pos=[0, 0], on_dir=[[0], [1]])
  close5(@ops.poly_lens_assoc_residual(f, g, h), 0.0, 1.0e-12)
  assert_true(
    @ops.poly_lens_compose(@ops.poly_lens_id(p1), f) == f,
    msg="left id",
  )
  assert_true(
    @ops.poly_lens_compose(f, @ops.poly_lens_id(p2)) == f,
    msg="right id",
  )
  close5(
    @ops.poly_lens_yoneda_residual(f, g, 0, [10.0, 20.0, 30.0]),
    0.0,
    1.0e-12,
  )
  close5(@ops.poly_lens_yoneda_residual(f, g, 1, [4.0, 9.0]), 0.0, 1.0e-12)
  // Cat 2 橋接：4 態雙位元暫存器 (s = 2*hi + lo) 觀測 lo、寫回改 lo 保留 hi → 滿足 Lens 三律
  let src = @ops.Poly([4, 4, 4, 4])
  let dst = @ops.Poly([2, 2])
  let reg_lens = @ops.PolyLens(src~, dst~, on_pos=[0, 1, 0, 1], on_dir=[
    [0, 1],
    [0, 1],
    [2, 3],
    [2, 3],
  ])
  close5(@ops.poly_to_dynlens_bridge_residual(reg_lens), 0.0, 1.0e-12)
}

///|
test "T5-odsys-3/4 與 T5-behav-4/5 並聯、閉迴路回饋、Kalman 極小商實現與 Cat 4 層黏合" {
  let s1 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.5], b=[1.0], c=[0.8], d=[0.1])
  let s2 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.3], b=[0.5], c=[1.2], d=[0.2])
  // 並聯張量單範疇行為函子性
  close5(
    @ops.behavior_parallel_residual(
      s1,
      s2,
      [0.4],
      [-0.2],
      [[1.0], [0.5], [-0.3]],
      [[0.2], [0.8], [0.1]],
    ),
    0.0,
    1.0e-12,
  )
  // 閉迴路回饋跡驗證：每步精確滿足 y_t = C·x_t + D·(u_t + y_t) 與 x_{t+1} = A·x_t + B·(u_t + y_t)
  let s_fb = @ops.opensys_feedback(s1)
  let us = [[1.0], [-0.5], [0.8], [0.2]]
  let y_cl = @ops.behavior(s_fb, [0.25], us)
  // 獨立逐步解閉迴路方程對照
  let mut x = 0.25
  for t in 0..<4 {
    let u = us[t][0]
    let y = (0.8 * x + 0.1 * u) / (1.0 - 0.1)
    assert_true(
      (y - y_cl[t][0]).abs() < 1.0e-12,
      msg="closed-loop step matches",
    )
    x = 0.5 * x + 1.0 * (u + y)
  }
  // 一般非對角可逆矩陣 P 共軛不變性
  let s2d = @ops.OpenSys(
    ns=2,
    ni=1,
    no=1,
    a=[0.6, 0.2, -0.1, 0.4],
    b=[1.0, 0.5],
    c=[0.7, -0.3],
    d=[0.1],
  )
  let p_non_diag = [2.0, 1.0, 0.5, 1.5]
  close5(
    @ops.behavior_general_conjugacy_residual(s2d, p_non_diag, [0.3, -0.7], us),
    0.0,
    1.0e-12,
  )
  // 三空間特化（正交投影／Kalman 對偶／自動極小狀態商實現）
  assert_true(@ops.odsys_orth_check(), msg="odsys orth check")
  assert_true(@ops.odsys_dual_check(), msg="odsys dual check")
  assert_true(@ops.odsys_quot_check(), msg="odsys quot check")
  // Cat 4 時間區間層黏合橋接
  close5(@ops.behavior_sheaf_glue_residual(s2d, [0.3, -0.7], us), 0.0, 1.0e-12)
}

///|
test "T5-flow-3/4 與 T5-sds-3/4 一般切叢、Cat 3 廣義運動／NESS 橋接與連續馬可夫生成元流" {
  // 一般 2D→2D 非線性切叢鏈式法則
  let f = @ops.tangent_linear_map([1.2, -0.4, 0.5, 0.8], 2)
  let g = @ops.tangent_quad_sin_map()
  close5(
    @ops.tangent_chain_residual(g, f, [0.7, -0.3], [1.0, -2.0]),
    0.0,
    1.0e-12,
  )
  // Cat 3 廣義運動橋接：expm(@fep.motion_shift(n), n, t)·v == @fep.motion_expmv_matrix(v, t, n)
  close5(
    @ops.tangent_motion_bridge_residual([1.0, 0.5, -0.25, 0.1], 0.4, 4),
    0.0,
    1.0e-12,
  )
  // Cat 3 NESS 平穩分佈橋接：dist_iterate == @fep.stationary(P)
  let p = @markov.Kernel::flat(rows=3, cols=3, [
    0.5, 0.3, 0.2, 0.2, 0.6, 0.2, 0.1, 0.4, 0.5,
  ])
  close5(@ops.sds_ness_bridge_residual(p, 80), 0.0, 1.0e-10)
  // 連續時間馬可夫生成元 Q → exp(tQ) 列隨機 + Chapman–Kolmogorov
  let q = [-0.6, 0.4, 0.2, 0.3, -0.5, 0.2, 0.1, 0.3, -0.4]
  close5(@ops.sds_generator_ck_residual(q, 3, 0.5, 0.7), 0.0, 1.0e-12)
  // 驗證連續生成元流之平穩分佈滿足 π·Q = 0 且 π·P_t = π
  let pt = @ops.markov_generator_flow(q, 3, 1.0)
  let pi = @fep.stationary(pt)
  close5(@fep.stationary_residual(pi, pt), 0.0, 1.0e-12)
}

///|
test "T5-dynorg-3 與 T5-dyncat-3 等距嵌入算子與 Cat 2/3 等變同步橋接" {
  // DynOrg → TypedOp 等距嵌入算子橋接
  close5(
    @ops.org_embedding_op_residual([0, 2, 1], 4, [3, 0, 2, 1], 5, [
      1.5, -2.0, 0.7,
    ]),
    0.0,
    1.0e-12,
  )
  // Cat 2 作用等變態射橋接（精確等變與非等變皆須逐位一致！）
  assert_true(
    @ops.is_intertwiner(
      [2.0, 1.0, 0.0, 2.0],
      [1.0, 1.0, 0.0, 1.0],
      [1.0, 1.0, 0.0, 1.0],
      2,
    ),
    msg="exact intertwiner",
  )
  assert_false(
    @ops.is_intertwiner(
      [1.0, 1.0e-3, 0.0, 1.0],
      [1.0, 0.0, 0.0, 2.0],
      [1.0, 0.0, 0.0, 2.0],
      2,
    ),
    msg="perturbed non-intertwiner",
  )
  let sigma = @markov.random_kernel(3, 3, 71)
  let tau = @markov.random_kernel(3, 3, 72)
  let f = @markov.random_kernel(3, 3, 73)
  close5(@ops.intertwiner_action_bridge_residual(sigma, tau, f), 0.0, 1.0e-12)
  // Cat 3 同步置換共軛橋接
  let h : Array[Int32] = [2, 0, 1]
  let q = @fep.conjugate(sigma, h)
  close5(@ops.intertwiner_sync_bridge_residual(h, sigma, q), 0.0, 1.0e-12)
  close5(@ops.intertwiner_sync_bridge_residual(h, sigma, tau), 0.0, 1.0e-12)
}

///|
test "T5-bisim-3/4 與 T5-qc-8 雙模擬⇔強可聚併性、Cat 2 DynLens 橋接與隨機分割細化" {
  let f : Array[Int32] = [1, 0, 3, 2, 1]
  let obs : Array[Int32] = [0, 0, 1, 1, 0]
  // 雙模擬 ⟺ 精確強可聚併性
  close5(@ops.bisim_lumpability_bridge_residual(f, obs, 5), 0.0, 1.0e-12)
  // Cat 2 @optics.DynLens 橋接
  close5(@ops.bisim_dynlens_bridge_residual(f, obs, 5), 0.0, 1.0e-12)
  // 隨機馬可夫鏈分割細化演算法：初始粗分割 r₁ = 0.8 → 細化為 3 類零損失商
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
  let coarse = @ops.Partition([0, 0, 1, 1])
  assert_true(
    @ops.coarsening_residual(rk, coarse) > 0.7,
    msg="initial defect > 0.7",
  )
  let refined = @ops.lumpability_refine(rk, coarse, 0.0)
  close5(@ops.coarsening_residual(rk, refined), 0.0, 1.0e-12)
  assert_true(
    refined.n_classes == 3,
    msg="refines to minimal 3-class lumpable quotient",
  )
}

///|
test "T5-trait-1 與 T5-behav-5b 泛型 OperadMorphism 與多通道時間區間層黏合" {
  // 泛型 operad_shape 同時驅動 TypedOp 與 Circuit 兩類 OperadMorphism
  let op = @ops.TypedOp(inn=3, out=2, [1.0, 0.5, -0.5, 0.0, 1.0, 2.0])
  let (d1, c1) = @ops.operad_shape(op)
  assert_true(d1 == 3 && c1 == 2, msg="TypedOp operad_shape")
  let cir = @ops.CPar(@ops.CBox(op), @ops.CWire(4))
  let (d2, c2) = @ops.operad_shape(cir)
  assert_true(d2 == 12 && c2 == 8, msg="Circuit operad_shape")
  // 多輸出通道（no = 2）系統在時間區間 [0,1] ∪ [1,3] 全通道黏合殘差 = 0
  let mimo = @ops.OpenSys(
    ns=2,
    ni=1,
    no=2,
    a=[0.6, 0.1, -0.2, 0.5],
    b=[1.0, -0.5],
    c=[1.0, 0.5, -0.3, 0.8],
    d=[0.2, -0.1],
  )
  let us = [[1.0], [-0.5], [0.7], [0.3]]
  close5(@ops.behavior_sheaf_glue_residual(mimo, [0.4, -0.2], us), 0.0, 1.0e-12)
}

///|
/// 優化／壓縮前後語意相同、形狀相同，且節點數不增。
fn check_optimize(c : @ops.Circuit) -> @ops.Circuit raise {
  let opt = @ops.circuit_optimize(c)
  assert_true(
    @ops.circuit_shape(opt) == @ops.circuit_shape(c),
    msg="優化保形狀",
  )
  close5(
    @ops.op_max_diff(@ops.circuit_eval(c), @ops.circuit_eval(opt)),
    0.0,
    1.0e-12,
  )
  assert_true(
    @ops.circuit_size(opt) <= @ops.circuit_size(c),
    msg="優化不增節點",
  )
  opt
}

///|
test "T5-circuit-3 逐條改寫規則：交換律融合、鏈頭融合、右結合、x = 1 偏跡" {
  let bx = fn(inn : Int32, out : Int32, s : Int32) -> @ops.Circuit {
    @ops.CBox(@ops.op_from_markov(@markov.random_kernel(inn, out, s)))
  }
  // (f₁⊗g₁);(f₂⊗g₂) → (f₁;f₂)⊗(g₁;g₂) → 兩個方塊各自折疊
  let par = @ops.CSeq(
    @ops.CPar(bx(2, 3, 801), bx(3, 2, 802)),
    @ops.CPar(bx(3, 2, 803), bx(2, 2, 804)),
  )
  assert_true(
    @ops.circuit_size(check_optimize(par)) == 3,
    msg="交換律融合",
  )
  // 分塊尺寸不合（3⊗2 對 2⊗3）不可融合，語意仍須保持
  let mis = @ops.CSeq(
    @ops.CPar(bx(2, 3, 805), bx(2, 2, 806)),
    @ops.CPar(bx(2, 2, 807), bx(3, 2, 808)),
  )
  assert_true(
    @ops.circuit_size(check_optimize(mis)) == @ops.circuit_size(mis),
    msg="分塊不合則不融合",
  )
  // 左結合鏈先右結合，再逐對折疊、編織對消；尾端張量擋住折疊，剩 □;(□⊗─)
  let chain = @ops.CSeq(
    @ops.CSeq(@ops.CSeq(bx(4, 4, 809), bx(4, 4, 810)), @ops.CSwap(2, 2)),
    @ops.CSeq(@ops.CSwap(2, 2), @ops.CPar(bx(2, 2, 811), @ops.CWire(2))),
  )
  assert_true(@ops.circuit_size(check_optimize(chain)) == 5, msg="鏈頭融合")
  // 偏跡：x = 1 直接拉直；一般 x 只改寫內部
  let tr1 = @ops.CTrace(1, @ops.CSeq(bx(3, 3, 812), @ops.CWire(3)))
  assert_true(@ops.circuit_size(check_optimize(tr1)) == 1, msg="x = 1 偏跡")
  let tr2 = @ops.CTrace(2, @ops.CSeq(bx(4, 4, 813), @ops.CWire(4)))
  assert_true(
    @ops.circuit_size(check_optimize(tr2)) == 2,
    msg="偏跡內部改寫",
  )
}

///|
test "T5-circuit-4 低秩壓縮遞迴進入串聯、並聯與偏跡" {
  // 秩 1 的 4×4 方塊：16 → 8
  let r1 : @ops.Circuit = @ops.CBox(
    @ops.TypedOp(
      inn=4,
      out=4,
      [
        for t in 0..<16 => (t / 4 + 1).to_double() * (t % 4 + 1).to_double()
      ],
    ),
  )
  let full : @ops.Circuit = @ops.CBox(@ops.op_id(2))
  let c = @ops.CTrace(
    2,
    @ops.CSeq(r1, @ops.CPar(full, @ops.CSeq(@ops.CWire(2), @ops.CSwap(1, 2)))),
  )
  let out = @ops.circuit_compress_rank(c)
  assert_true(
    @ops.circuit_shape(out) == @ops.circuit_shape(c),
    msg="壓縮保形狀",
  )
  close5(
    @ops.op_max_diff(@ops.circuit_eval(c), @ops.circuit_eval(out)),
    0.0,
    1.0e-10,
  )
  // 偏跡權重 2 ×（方塊省下的 8）
  assert_true(
    @ops.circuit_flops(c) - @ops.circuit_flops(out) == 16,
    msg="FLOPs 差額可算",
  )
}

///|
test "T5-odsys-4 無狀態與零觀測系統：脈衝響應、極小化、並聯" {
  // C = 0：狀態全不可觀測，極小實現應為無狀態直通
  let blind = @ops.OpenSys(
    ns=2,
    ni=1,
    no=1,
    a=[0.5, 0.1, 0.0, 0.3],
    b=[1.0, 2.0],
    c=[0.0, 0.0],
    d=[0.75],
  )
  let m = @ops.opensys_minimize(blind)
  assert_true(m.ns == 0, msg="零觀測 → 無狀態")
  let h0 = @ops.opensys_impulse(blind, 4)
  let h1 = @ops.opensys_impulse(m, 4)
  assert_true(h1.length() == 4, msg="horizon 項數")
  for k in 0..<4 {
    close5(@markov.max_diff(h0[k], h1[k]), 0.0, 1.0e-12)
  }
  assert_true(@ops.opensys_impulse(m, 1).length() == 1, msg="horizon = 1")
  // 無狀態系統再極小化為不動點
  assert_true(@ops.opensys_minimize(m).ns == 0, msg="極小化冪等")
}
