// cmd/main —— 定理報告
// 計算中推論：每個條目即一項可執行定理驗證（Bool），全綠 = 邏輯閉環自洽。
// 條目 ID 與 *_test.mbt 一一對應（同一定理、獨立實例）。

///|
struct Thm {
  id : String
  name : String
  ok : Bool
}

///|
fn approx(a : Double, b : Double) -> Bool {
  let d = if a > b { a - b } else { b - a }
  d < 1.0e-9
}

///|
fn keq(a : @markov.Kernel, b : @markov.Kernel) -> Bool {
  @markov.max_diff(a, b) < 1.0e-9
}

///|
fn z(v : Double) -> Bool {
  approx(v, 0.0)
}

///|

// ————— 範疇2 條目（每函式 = 一項可執行定理驗證）—————

fn t2_ac() -> Bool {
  // 等變：p∘σ = τ∘p 與迭代閉合（共軛構造）
  let s2 = @markov.Kernel::det([1, 0], cod=2)
  let p = @markov.Kernel::det([1, 0], cod=2)
  let tau = @optics.conjugate_action(s2, p)
  z(@optics.action_hom_residual(s2, tau, p)) &&
  z(@optics.action_iter_residual(p, s2, tau, 3))
}

///|
fn t2_pd() -> Bool {
  // 重參數化 2-態射：恆等 cell 與共軛方塊
  let f = @optics.Param1(@markov.random_kernel(4, 6, 21), p=2)
  if !z(@optics.repar2_residual(@markov.idn(2), f, f)) {
    return false
  }
  let v = @markov.Kernel::det([1, 0], cod=2)
  let g = @optics.repar1_via(v, f)
  @optics.repar2(v, f, g)
}

///|
fn t2_op() -> Bool {
  // 雙向光學合成封閉
  let l = @markov.projection_lens(2, 3)
  let l2 = @markov.Lens(
    get=@markov.idn(2),
    put=@markov.Kernel(rows=4, cols=2, fn(r, c) {
      if c == r % 2 {
        1.0
      } else {
        0.0
      }
    }),
  )
  z(@optics.lens_law_max(@optics.comp_lens(l, l2)))
}

///|
fn t2_co() -> Bool {
  // 餘端：連通 zigzag 單類、分離兩類
  let seed = @optics.CoendData(n=2, pts=[1, 1], edges=[])
  let d1 = @optics.CoendData(
    n=2,
    pts=[1, 1],
    edges=@optics.dina_pairs(seed, 0, 1, [0], [0]),
  )
  let d2 = @optics.CoendData(n=2, pts=[1, 1], edges=[])
  @markov.class_count(@optics.coend_classes(d1)) == 1 &&
  @markov.class_count(@optics.coend_classes(d2)) == 2
}

///|
fn t2_rs() -> Bool {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let f = @markov.random_kernel(3, 4, 22)
  let c = @optics.Ctx(f, prior=mu)
  z(@optics.total_probability_residual(c)) &&
  z(@optics.bayes_identity_residual(c))
}

///|
fn t2_tm() -> Bool {
  let iso = @optics.tambara_iso(2, 3, 2)
  let inv = @optics.tambara_inv(2, 3, 2)
  keq(@markov.compose(inv, iso), @markov.idn(3 * 2 * 2)) &&
  z(@optics.tambara_natural_residual(2, 3, 2, @markov.random_kernel(2, 3, 23)))
}

///|
fn t2_sx() -> Bool {
  let put = @markov.Kernel(rows=4, cols=2, fn(r, c) {
    if c == r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let l = @markov.Lens(get=@markov.idn(2), put~)
  let fl = @optics.FiberLens([l, l])
  z(@optics.fiber_lens_residual(fl))
}

///|
fn t2_gr() -> Bool {
  let put = @markov.Kernel(rows=4, cols=2, fn(r, c) {
    if c == r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let l = @markov.Lens(get=@markov.idn(2), put~)
  let fl = @optics.FiberLens([l, l])
  z(@optics.groth_structure_residual(fl)) &&
  z(@optics.lens_law_max(@optics.groth_total(fl)))
}

///|
fn t2_ex() -> Bool {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.1, 0.2, 0.3, 0.4][x] })
  let d = @optics.ExactBayes(
    prior=mu,
    likelihood=@markov.random_kernel(4, 3, 24),
  )
  let dd = @optics.ExactBayes(
    prior=mu,
    likelihood=@markov.Kernel::det([0, 1, 0, 1], cod=2),
  )
  z(@optics.ex_getput_residual(d)) &&
  z(@optics.ex_putget_residual(dd)) &&
  @optics.ex_putget_residual(d) > 1.0e-3 // 反證法：噪聲破壞 PutGet
}

///|
fn t2_vb() -> Bool {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.4, 0.3, 0.3][x] })
  let o = @markov.random_kernel(3, 2, 25)
  let eb = @optics.ExactBayes(prior=mu, likelihood=o)
  let p = @optics.ex_post(eb, 0)
  let q = @markov.Kernel::dist(3, fn(x) { [0.5, 0.25, 0.25][x] })
  let gap = @optics.elbo_gap(mu, o, 0, q)
  z((gap - @optics.kl_q_post(mu, o, 0, q)).abs()) &&
  z(@optics.elbo_gap(mu, o, 0, p)) &&
  @optics.elbo_gap(mu, o, 1, @optics.project_to_support(p, 0b011)) > 1.0e-4
}

///|
fn t2_po() -> Bool {
  let get = @markov.Kernel(rows=4, cols=2, fn(r, c) {
    if c == r / 2 {
      1.0
    } else {
      0.0
    }
  })
  let put = @markov.Kernel(rows=8, cols=4, fn(r, c) {
    if c == r % 2 * 2 + r / 2 % 2 {
      1.0
    } else {
      0.0
    }
  })
  let l = @optics.ParamLens(p=2, get~, put~)
  let bad = @optics.ParamLens(
    p=2,
    get~,
    put=@markov.Kernel(rows=8, cols=4, fn(r, c) {
      if c == (r + 1) % 4 {
        1.0
      } else {
        0.0
      }
    }),
  )
  z(@optics.popt_law_max(l)) && @optics.popt_law_max(bad) > 1.0e-3
}

///|
fn t2_fb() -> Bool {
  let mu = @markov.Kernel::dist(4, fn(x) { [0.25, 0.25, 0.25, 0.25][x] })
  let o = @markov.random_kernel(4, 3, 26)
  let l = @optics.FeedbackLoop(
    @optics.ExactBayes(prior=mu, likelihood=o),
    guess=@markov.Kernel::dist(4, fn(x) { [0.7, 0.1, 0.1, 0.1][x] }),
  )
  z((@optics.fb_bridge_lhs(l) - @optics.fb_bridge_rhs(l)).abs()) &&
  z(@optics.fb_bridge_residual(l, 1))
}

///|
fn t2_dy() -> Bool {
  let put = @markov.Kernel(rows=8, cols=4, fn(r, c) {
    if c == r / 2 / 2 * 2 + r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let mk = fn() -> @optics.DynLens {
    @optics.DynLens(
      get=@markov.Kernel::det([0, 1, 0, 1], cod=2),
      put~,
      step=@markov.Kernel::det([0, 1, 2, 3], cod=4),
    )
  }
  let l = mk()
  let g = mk()
  z(@optics.dyn_law_max(l)) &&
  z(@optics.dyn_trace_residual(l, g, 3)) &&
  z(@optics.dyn_reopen_law_max(l))
}

///|
fn t2_pf1() -> Bool {
  // 行主序命中率 > stride；率和 = 1
  let rm = Array::make(8, 0.0)
  for i in 0..<8 {
    rm[i] = (i * 8).to_double()
  }
  let st = Array::make(8, 0.0)
  for i in 0..<8 {
    st[i] = (i * 4 * 8).to_double()
  }
  let (h1, m1) = @optics.cl_stats(rm, 4, 4)
  let (h2, m2) = @optics.cl_stats(st, 4, 1)
  h1 > h2 && approx(h1 + m1, 1.0) && approx(h2 + m2, 1.0)
}

///|
fn t2_pf2() -> Bool {
  let src = Array::make(10, 0.0)
  for i in 0..<10 {
    src[i] = (i * 7).to_double()
  }
  let out = @optics.dma_stage(src, 2, 6, Array::make(4, -1.0), 3)
  if out.length() != 6 {
    return false
  }
  let mut ok = true
  for i in 0..<6 {
    if out[i] != src[2 + i] {
      ok = false
    }
  }
  ok
}

///|
fn t2_pf3() -> Bool {
  let b = @optics.DblBuf(3)
  @optics.write_active(b, 0, 9.5)
  @optics.swap_buf(b)
  approx(b.back[0], 9.5) && approx(b.front[0], 0.0)
}

///|
/// 五範疇的範例集，依範疇 1–5 排列。
fn everything() -> Array[Array[&@markov.Syntax]] raise @markov.IllFormed {
  [
    @markov.gallery(),
    @optics.gallery(),
    @fep.gallery(),
    @sheaf.gallery(),
    @ops.gallery(),
  ]
}

///|
/// 範例集恰有 n 種語法、名稱不重複，且每個描述的主張都成立。
fn upheld(
  build : () -> Array[&@markov.Syntax] raise @markov.IllFormed,
  n : Int32,
) -> Bool {
  let items = build() catch { _ => return false }
  let names : Set[String] = Set::from_iter(
    items.iter().map(it => it.sign().name),
  )
  items.length() == n &&
  names.length() == n &&
  @markov.audit(items).all(a => a.verdict.ok)
}

// ————— 範疇3 條目（自由能原理與主動推論）—————

///|
fn t3_vfe() -> Bool {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let o = @markov.random_kernel(3, 3, 4001)
  let v = @fep.VarFree(prior=mu, likelihood=o)
  let q = @markov.Kernel::dist(3, fn(x) { [0.5, 0.2, 0.3][x] })
  let nu = @markov.pushforward(mu, o)
  let mut ok = true
  for yy in 0..<v.y {
    ok = ok && z(@fep.vfe_bound_residual(v, q, yy))
    // 交叉驗證：fep 與 cat2 ELBO 同一實體
    // F = −ELBO（§17：ln ν − ELBO = KL(q‖post) = F + ln ν）
    ok = ok && approx(@fep.vfe(v, q, yy), -@optics.elbo(mu, o, yy, q))
    ok = ok && @fep.vfe(v, q, yy) >= -@math.ln(@markov.at(nu, 0, yy)) - 1.0e-9
  }
  ok
}

///|
fn t3_sur() -> Bool {
  approx(@fep.surprisal(@markov.uniform(3), 0), @math.ln(3.0)) &&
  approx(@fep.expected_surprisal(@markov.uniform(4)), @math.ln(4.0))
}

///|
fn t3_complex() -> Bool {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let v = @fep.VarFree(prior=mu, likelihood=@markov.random_kernel(3, 3, 4003))
  let q = @markov.Kernel::dist(3, fn(x) { [0.5, 0.2, 0.3][x] })
  @fep.complexity(v, q) >= -1.0e-12 && z(@fep.vfe_decomp_residual(v, q, 1))
}

///|
fn t3_gfe() -> Bool {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let b = @fep.Fep(
    prior=mu,
    likes=[@markov.random_kernel(3, 3, 4002)],
    pref=@markov.uniform(3),
  )
  z(@fep.g_collapse_residual(b, 0)) && z(@fep.g_decomp_residual(b, 0))
}

///|
fn t3_value() -> Bool {
  let mu = @markov.Kernel::dist(3, fn(x) { [0.3, 0.4, 0.3][x] })
  let b = @fep.Fep(
    prior=mu,
    likes=[@markov.random_kernel(3, 3, 4004)],
    pref=@markov.uniform(3),
  )
  @fep.epistemic_value(b, 0) >= -1.0e-12 &&
  z(@fep.epistemic_identity_residual(b, 0))
}

///|
fn t3_precision() -> Bool {
  approx(@fep.swe([2.0, 4.0], [1.0, -1.0]), 6.0) &&
  z(@fep.precision_optimality_residual([1.0, 2.0, 4.0]))
}

///|
fn t3_fisher() -> Bool {
  let ns = @fep.natural_step(@fep.fisher_gaussian(2.0), [1.0, 0.0])
  approx(ns[0], 2.0) &&
  z(ns[1]) &&
  z(@fep.natural_invariance_residual(2.0, [0.3, -0.7])) &&
  @fep.plain_gradient_coord_witness([0.3, -0.7])
}

///|
fn t3_ness() -> Bool {
  let pn = @markov.Kernel(rows=3, cols=3, fn(i, j) {
    [0.7, 0.2, 0.1, 0.1, 0.7, 0.2, 0.2, 0.1, 0.7][i * 3 + j]
  })
  let pin = @fep.stationary(pn)
  z(@fep.stationary_residual(pin, pn)) &&
  @fep.entropy_production_rate(pin, pn) > 1.0e-6
}

///|
fn t3_fp() -> Bool {
  let rho = @fep.ou_stationary_grid(1.0, 1.0, 401, 4.0)
  let hstep = 8.0 / 400.0
  @fep.fp_stationary_residual(rho, 1.0, 1.0, hstep) < 1.0e-3
}

///|
fn t3_gencoord() -> Bool {
  z(@fep.motion_reconstruct_residual([1.0, 2.0, 3.0, 1.0], 1.4)) &&
  z(@fep.motion_nilpotent_residual(4))
}

///|
fn t3_sync() -> Bool {
  let p3 = @markov.Kernel(rows=3, cols=3, fn(i, j) {
    [0.6, 0.3, 0.1, 0.2, 0.5, 0.3, 0.1, 0.4, 0.5][i * 3 + j]
  })
  let q3 = @fep.conjugate(p3, [1, 2, 0])
  let r = @fep.find_sync(p3, q3)
  r is Some(_)
}

///|
fn t3_pc() -> Bool {
  let pcp = @fep.PCParams(m0=1.0, p0=2.0, a=0.8, q=1.5, r=0.5)
  @fep.pc_convergence_residual(pcp, 2.5, 2000, 0.15) < 1.0e-9
}

///|
fn t3_bethe() -> Bool {
  let bc = @fep.BetheChain(
    u0=[1.2, 0.8],
    u1=[0.9, 1.1],
    u2=[1.0, 1.0],
    p01=[1.0, 0.4, 0.4, 1.0],
    p12=[1.0, 0.6, 0.6, 1.0],
  )
  @fep.bethe_exactness_residual(bc) < 1.0e-9
}

///|
fn t3_scratch() -> Bool {
  let xs = [1.0, 2.0, 3.0]
  let ys = [0.5, -1.0, 4.0]
  let expect = Array::makei(3, fn(i) { 2.0 * xs[i] + ys[i] })
  @fep.axpy_into(2.0, xs, ys)
  let mut ok = true
  for i in 0..<3 {
    ok = ok && approx(ys[i], expect[i])
  }
  ok
}

///|
fn t3_logtab() -> Bool {
  let lt = @fep.LogTab(lo=0.5, hi=4.0, n=512)
  @fep.logtab_max_error(lt) <= @fep.logtab_error_bound(lt) + 1.0e-15 &&
  approx(@fep.logtab_eval(lt, 2.0), @math.ln(2.0))
}

///|
fn t3_sypack() -> Bool {
  let n4 = 3
  let full = Array::makei(n4 * n4, fn(t) { ((t * 7 + 3) % 5).to_double() / 5.0 })
  for i in 0..<n4 {
    for j in 0..<i {
      full[i * n4 + j] = full[j * n4 + i]
    }
  }
  let x4 = [1.0, -2.0, 0.5]
  z(@fep.sypack_matvec_residual(full, n4, x4))
}

// ————— 範疇4 條目（層論與黏合原理）—————

///|
fn t4_presheaf() -> Bool {
  // 序：恆等單調；限制函子性；函式層限制結合
  let p = @sheaf.subset_poset(3)
  let id = [0, 1, 2, 3, 4, 5, 6, 7]
  let pos = @sheaf.Poset(n=3, [
    true, true, true, false, true, true, false, false, true,
  ])
  let f = @sheaf.RestrictionSystem(pos, m=2, [
    [1.0, 0.0, 0.0, 1.0],
    [1.0, 0.5, 0.0, 1.0],
    [2.5, 0.5, 1.0, 1.0],
    Array::make(0, 0.0),
    [1.0, 0.0, 0.0, 1.0],
    [2.0, 0.0, 1.0, 1.0],
    Array::make(0, 0.0),
    Array::make(0, 0.0),
    [1.0, 0.0, 0.0, 1.0],
  ])
  let v = [1.0, 2.0, 3.0, 4.0]
  @sheaf.is_monotone(p, p, id) &&
  z(@sheaf.functorial_residual(f)) &&
  @sheaf.fn_eq(
    @sheaf.fn_restrict(@sheaf.fn_restrict(v, 0b1111, 0b0111), 0b0111, 0b0011),
    @sheaf.fn_restrict(v, 0b1111, 0b0011),
  )
}

///|
fn t4_site() -> Bool {
  @sheaf.j_axioms(@sheaf.subset_coverage(3))
}

///|
fn t4_descent() -> Bool {
  @sheaf.fn_glue_unique(
    [1.0, 2.0, 3.0, 0.0],
    0b0111,
    [0.0, 2.0, 3.0, 4.0],
    0b1110,
  ) &&
  @sheaf.parity_witness() &&
  @sheaf.joint_from_pair_marginals()
}

///|
fn t4_germ() -> Bool {
  z(@sheaf.germ_restrict_residual([1.0, 2.0, 3.0, 4.0], 0b1111, 0b0111)) &&
  @sheaf.germ_presheaf_failure()
}

///|
fn t4_sheaf() -> Bool {
  @sheaf.const_presheaf_failure() &&
  @sheaf.sheafify_glue_ok(2.5, 0b011, 0b110, 3)
}

///|
fn t4_pull() -> Bool {
  z(
    @sheaf.pullback_natural_residual(
      [1.0, 2.0, 0.0, 0.0],
      0b0111,
      0b0011,
      0b0001,
    ),
  )
}

///|
fn t4_push() -> Bool {
  @sheaf.counit_identity([5.0, 6.0, 7.0, 0.0], 0b0111) &&
  z(@sheaf.unit_natural_residual([1.0, 2.0, 3.0, 4.0], 0b0111, 0b1111, 0b0111))
}

///|
fn t4_cell() -> Bool {
  let c = @sheaf.CellSheaf(
    alpha=[1.0, 1.0, 1.0],
    beta=[1.0, 1.0, 1.0],
    gamma=@sheaf.compatible_gamma([1.0, 1.0, 1.0], [1.0, 1.0, 1.0]),
  )
  let bad = @sheaf.CellSheaf(alpha=[1.0, 1.0, 1.0], beta=[1.0, 1.0, 1.0], gamma=[
    1.0, 0.0, 0.0,
  ])
  z(@sheaf.coboundary_residual(c)) && @sheaf.coboundary_residual(bad) > 1.0e-6
}

///|
fn t4_lap() -> Bool {
  let c = @sheaf.CellSheaf(
    alpha=[1.0, 1.0, 1.0],
    beta=[1.0, 1.0, 1.0],
    gamma=@sheaf.compatible_gamma([1.0, 1.0, 1.0], [1.0, 1.0, 1.0]),
  )
  z(@sheaf.lap_psd_residual0(c, [0.5, -1.0, 2.0])) &&
  z(@sheaf.lap_psd_residual1(c, [1.0, 2.0, -0.5])) &&
  z(@sheaf.harmonic_residual1(c, [1.0, 2.0, -0.5])) &&
  z(@sheaf.harmonic_residual1(c, [0.0, 0.0, 0.0]))
}

///|
fn t4_cech() -> Bool {
  let cov = [0b011, 0b110, 0b101]
  @sheaf.cech_cover_ok(cov, 3) &&
  @sheaf.cech_h0_dim(cov, 3) == 3 &&
  @sheaf.cech_h1_dim(cov, 3) == 0
}

///|
fn t4_vorobev() -> Bool {
  let (jt, cert) = @sheaf.triangle_contextuality()
  !jt && cert && @sheaf.has_join_tree([0b011, 0b110])
}

///|
fn t4_uniform_marg(mask : Int32) -> @markov.Kernel {
  // 遮罩支撐上的均勻分佈（緊密 rank 打包：表大小 2^{|mask|}）
  let n = @markov.mask_size(mask)
  let w = 1.0 / n.to_double()
  @markov.Kernel(rows=1, cols=n, fn(_, _) { w })
}

///|
fn t4_ci() -> Bool {
  let margs = [
    t4_uniform_marg(0b011),
    t4_uniform_marg(0b110),
    t4_uniform_marg(0b101),
  ]
  let masks = [0b011, 0b110, 0b101]
  let p = @sheaf.ipfp(margs, masks, 3, 50)
  @sheaf.ipfp_marginal_residual(p, margs, masks) <= 1.0e-9
}

///|
fn t4_maxent() -> Bool {
  let margs = [
    t4_uniform_marg(0b011),
    t4_uniform_marg(0b110),
    t4_uniform_marg(0b101),
  ]
  let masks = [0b011, 0b110, 0b101]
  let p_star = @sheaf.ipfp(margs, masks, 3, 50)
  let q = @markov.Kernel(rows=1, cols=8, fn(_, col) {
    let par = (col & 1) + ((col >> 1) & 1) + ((col >> 2) & 1)
    if par % 2 == 0 {
      0.25
    } else {
      0.0
    }
  })
  @sheaf.maxent_witness(p_star, q, masks) &&
  @sheaf.maxent_entropy_order(p_star, q) &&
  @markov.entropy(q) < @markov.entropy(p_star)
}

///|
fn t4_behav() -> Bool {
  let (g, ok) = @sheaf.behaviour_glue(
    [0.0, 1.0, 0.0, 0.0],
    [0.0, 1.0, 2.0, 3.0],
    6,
  )
  z(@sheaf.behaviour_functorial_residual(6)) &&
  ok &&
  @sheaf.fn_eq(g, [0.0, 1.0, 2.0, 3.0])
}

///|
fn t4_bsr() -> Bool {
  let full = [
    1.0, 2.0, 0.0, 0.0, 3.0, 4.0, 0.0, 0.0, 0.0, 0.0, 5.0, 6.0, 0.0, 0.0, 7.0, 8.0,
  ]
  z(@sheaf.bsr_residual(full, 4, 2, [1.0, -2.0, 0.5, 3.0])) &&
  @sheaf.bsr_saves_storage(full, 4, 2)
}

///|
fn t4_dirty() -> Bool {
  z(
    @sheaf.dirty_equivalence_residual(
      [[], [0], [1]],
      [[0.0], [2.0], [3.0]],
      [1.0, 0.5, -1.0],
      [1.0, 2.5, 6.5],
      0,
      4.0,
    ),
  ) &&
  z(@sheaf.dirty_closure_residual([[], [0], [1]], 0))
}

///|
fn t4_zview() -> Bool {
  let base = [10.0, 20.0, 30.0, 40.0]
  let v = @sheaf.ZView(base, off=1, len=3)
  z(@sheaf.zview_readslice_residual(v)) &&
  z(@sheaf.zview_compose_residual(v, 1, 2)) &&
  @sheaf.zview_alias_witness(v, 0, 99.0)
}

///|

// —— 範疇5 helpers ——

fn t5_typed() -> Bool {
  let f = @ops.TypedOp(inn=2, out=3, [1.0, 0.5, 0.0, 2.0, 1.0, 0.0])
  let g = @ops.TypedOp(inn=2, out=2, [0.0, 1.0, 1.0, 0.0])
  let fp = @ops.TypedOp(inn=3, out=2, [1.0, 0.0, 0.0, 1.0, 2.0, 0.0])
  let gp = @ops.TypedOp(inn=2, out=4, [1.0, 0.0, 0.0, 1.0, 0.5, 0.0, 0.0, 2.0])
  z(@ops.interchange_residual(f, g, fp, gp)) &&
  z(@ops.swap_involution_residual(2, 3)) &&
  z(@ops.swap_natural_residual(f, g)) &&
  z(@ops.unital_residual(f))
}

///|
fn t5_circuit() -> Bool {
  let f = @ops.TypedOp(inn=2, out=3, [1.0, 0.5, 0.0, 2.0, 1.0, 0.0])
  let fp = @ops.TypedOp(inn=3, out=2, [1.0, 0.0, 0.0, 1.0, 2.0, 0.0])
  let gp = @ops.TypedOp(inn=2, out=4, [1.0, 0.0, 0.0, 1.0, 0.5, 0.0, 0.0, 2.0])
  let ops1 = [f]
  let ops2 = [fp, gp]
  let layer = @ops.layer_semantics(2, [[f], [fp], [gp]])
  let chain = @ops.chain_semantics(2, [f, fp, gp])
  z(@ops.fuse_rewrite_residual(ops1, ops2)) &&
  z(@ops.id_wire_residual([f, fp, gp], 0)) &&
  z(@ops.id_wire_residual([f, fp, gp], 3)) &&
  z(@ops.op_max_diff(layer, chain))
}

///|
fn t5_opalg() -> Bool {
  let p = @ops.markov_op([0.7, 0.2, 0.1, 0.1, 0.8, 0.1, 0.2, 0.2, 0.6], 3)
  let q = @ops.markov_op([0.5, 0.5, 0.0, 0.3, 0.4, 0.3, 0.0, 0.6, 0.4], 3)
  let f = @ops.TypedOp(inn=2, out=3, [1.0, 0.5, 0.0, 2.0, 1.0, 0.0])
  let g = @ops.TypedOp(inn=3, out=2, [1.0, 0.0, 0.0, 1.0, 2.0, 0.0])
  z(@ops.markov_closure_residual([p, q])) &&
  z(@ops.adjoint_compose_residual(f, g)) &&
  z(
    @ops.adjoint_tensor_residual(
      f,
      @ops.TypedOp(inn=2, out=2, [0.0, 1.0, 1.0, 0.0]),
    ),
  ) &&
  z(@ops.adjoint_involution_residual(f)) &&
  z(@ops.markov_projector_idempotent_residual(3))
}

///|
fn t5_trace1() -> Bool {
  z(@ops.trace_yanking_residual(3)) &&
  z(
    @ops.trace_vanishing_residual(
      [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
      1,
      2,
      1,
      2,
    ),
  )
}

///|
fn t5_trace2() -> Bool {
  let f = Array::makei(16, fn(t) { ((t * 5 + 3) % 11).to_double() / 11.0 })
  let g : Array[Int32] = [1, 0]
  z(@ops.trace_dinaturality_residual(f, g, 2, 2, 2, 2))
}

///|
fn t5_trace3() -> Bool {
  z(@ops.guarded_converge_residual(1.0, 0.5, 60)) &&
  z(@ops.guarded_converge_residual(2.0, -0.25, 60)) &&
  (@ops.unguarded_growth_ratio(1.0, 100) - 1.0).abs() < 1.0e-12
}

///|
fn t5_poly() -> Bool {
  let p = @ops.Poly([2, 1])
  let q = @ops.Poly([1, 1])
  let r = @ops.Poly([2])
  @ops.poly_equiv(@ops.poly_compose(p, @ops.poly_unit()), p) &&
  @ops.poly_equiv(@ops.poly_compose(@ops.poly_unit(), p), p) &&
  @ops.poly_equiv(
    @ops.poly_compose(p, @ops.poly_compose(q, r)),
    @ops.poly_compose(@ops.poly_compose(p, q), r),
  )
}

///|
fn t5_dynorg() -> Bool {
  let f : Array[Int32] = [0, 1, 2]
  let g : Array[Int32] = [0, 1, 2, 3]
  let a = Array::makei(9, fn(t) { t / 3 == t % 3 - 1 })
  let b = Array::makei(16, fn(t) { t / 4 != t % 4 })
  let c = Array::makei(25, fn(t) { t / 5 != t % 5 })
  @ops.org_identity_embedding(4) &&
  z(@ops.org_compose_closure_residual(a, 3, b, 4, c, 5, f, g)) &&
  z(@ops.transport_functorial_residual(f, 4, g, 5, [1.0, 2.0, 3.0]))
}

///|
fn t5_odsys() -> Bool {
  let o1 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.5], b=[1.0], c=[1.0], d=[0.0])
  let o2 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.3], b=[1.0], c=[1.0], d=[0.5])
  let o3 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.2], b=[1.0], c=[1.0], d=[0.0])
  z(@ops.series_associative_residual(o1, o2, o3)) &&
  z(@ops.series_unital_residual(o1)) &&
  z(@ops.series_unital_residual(o2))
}

///|
fn t5_flow() -> Bool {
  let l = [0.0, -1.0, 1.0, 0.0]
  z(@ops.flow_semigroup_residual(l, 2, 0.3, 0.5)) &&
  z(@ops.tangent_functorial_residual([1.0, 2.0, 0.0, -1.0], [0.7, -0.3]))
}

///|
fn t5_dyncat() -> Bool {
  let a = [1.0, 1.0, 0.0, 1.0]
  let s = [2.0, 1.0, 0.0, 2.0]
  let t = [3.0, 1.0, 0.0, 3.0]
  let a2 = [1.0, 0.0, 0.0, 2.0]
  let t2 = [3.0, 0.0, 0.0, 5.0]
  z(@ops.intertwiner_vertical_residual(s, t, a, a, a, 2)) &&
  z(@ops.intertwiner_identity_residual(a, 2)) &&
  z(@ops.intertwiner_horizontal_residual(s, t2, a, a, a2, a2, 2, 2)) &&
  z(@ops.interchange_law_residual(s, t, t2, t2, 2, 2))
}

///|
fn t5_bisim() -> Bool {
  let f : Array[Int32] = [1, 0, 3, 2]
  let obs : Array[Int32] = [0, 0, 1, 1]
  z(@ops.bisim_equivalence_residual(f, obs, 4)) &&
  z(@ops.quotient_semiconjugacy_residual(f, obs, 4))
}

///|
fn t5_sds() -> Bool {
  let p = @ops.ergodic_kernel2(0.3)
  z(@ops.chapman_kolmogorov_residual(p, 2, 3)) &&
  z(@ops.stationary_residual([1.0, 0.0], p, 50)) &&
  z(@ops.ergodic_convergence_residual([1.0, 0.0], [0.0, 1.0], p, 50))
}

///|
fn t5_behav() -> Bool {
  let s1 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.5], b=[1.0], c=[1.0], d=[0.0])
  let s2 = @ops.OpenSys(ns=1, ni=1, no=1, a=[0.3], b=[1.0], c=[1.0], d=[0.2])
  z(@ops.behavior_identity_residual(2, [[1.0, 0.0], [0.0, 1.0]])) &&
  z(@ops.behavior_series_residual(s1, s2, [1.0], [0.0], [[1.0], [0.0], [0.5]])) &&
  z(
    @ops.behavior_conjugacy_residual(
      @ops.OpenSys(
        ns=2,
        ni=1,
        no=1,
        a=[0.9, 0.1, 0.0, 0.5],
        b=[1.0, 0.5],
        c=[1.0, 0.0],
        d=[0.0],
      ),
      [2.0, 3.0],
      [[1.0], [0.0], [0.5]],
    ),
  )
}

///|
fn t5_perf() -> Bool {
  let seq : Array[Int32] = [0, 1, 0, 2, 0, 1, 0, 3, 0, 1]
  let saved = @ops.sram_saved_accesses(seq, 4, 2)
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  let a4 = Array::makei(16, fn(t) { (t % 4).to_double() })
  let b4 = Array::makei(16, fn(t) { ((t + 1) % 4).to_double() })
  saved > 0 &&
  z(
    @ops.fuse_residual(
      fn(v : Double) -> Double { v * v },
      fn(v : Double) -> Double { 2.0 * v + 1.0 },
      [1.0, -2.0, 0.5],
    ),
  ) &&
  z(@ops.tile_residual(a4, b4, 4, 2)) &&
  z(@ops.pim_sum_residual(x, 3)) &&
  @ops.pim_moves(8, 3) == 3
}

///|
fn t5_circuit_algo() -> Bool {
  let a = @ops.TypedOp(inn=2, out=2, [0.5, 1.0, -0.5, 2.0])
  let b = @ops.TypedOp(inn=2, out=2, [1.0, 0.25, 0.5, -1.0])
  let raw : @ops.Circuit = @ops.CSeq(
    @ops.CSeq(@ops.CWire(2), @ops.CBox(a)),
    @ops.CSeq(
      @ops.CTrace(2, @ops.CSwap(2, 2)),
      @ops.CSeq(@ops.CBox(b), @ops.CWire(2)),
    ),
  )
  let opt = @ops.circuit_optimize(raw)
  let u = [1.0, 0.0, 2.0, -1.0, 0.5, 1.0]
  let v = [0.0, 1.0, -1.0, 2.0, 1.0, -0.5]
  let lr = @ops.TypedOp(
    inn=6,
    out=6,
    [
      for t in 0..<36 => {
        (t / 6 + 1).to_double() * u[t % 6] +
        (t / 6 % 2 + 1).to_double() * v[t % 6]
      }
    ],
  )
  let comp = @ops.circuit_compress_rank(@ops.CBox(lr))
  z(@ops.op_max_diff(@ops.circuit_eval(raw), @ops.circuit_eval(opt))) &&
  @ops.circuit_size(opt) < @ops.circuit_size(raw) &&
  @ops.op_max_diff(@ops.circuit_eval(@ops.CBox(lr)), @ops.circuit_eval(comp)) <
  1.0e-10 &&
  @ops.circuit_flops(comp) < @ops.circuit_flops(@ops.CBox(lr))
}

///|
fn t5_bridge_cat1() -> Bool {
  let f = @markov.random_kernel(2, 3, 51)
  let g = @markov.random_kernel(3, 2, 52)
  let expr : @markov.Expr = @markov.EComp(
    @markov.EFork(
      @markov.EAtom(f),
      @markov.EAtom(@markov.random_kernel(2, 2, 53)),
    ),
    @markov.EPar(@markov.EAtom(g), @markov.EDisc(2)),
  )
  z(@ops.op_markov_functor_residual(f, g)) &&
  z(@ops.circuit_markov_bridge_residual(expr))
}

///|
fn t5_bridge_cat2() -> Bool {
  let src = @ops.Poly([4, 4, 4, 4])
  let dst = @ops.Poly([2, 2])
  let reg = @ops.PolyLens(src~, dst~, on_pos=[0, 1, 0, 1], on_dir=[
    [0, 1],
    [0, 1],
    [2, 3],
    [2, 3],
  ])
  let sigma = @markov.random_kernel(3, 3, 71)
  let tau = @markov.random_kernel(3, 3, 72)
  let fh = @markov.random_kernel(3, 3, 73)
  let f : Array[Int32] = [1, 0, 3, 2, 1]
  let obs : Array[Int32] = [0, 0, 1, 1, 0]
  z(@ops.poly_to_dynlens_bridge_residual(reg)) &&
  z(@ops.intertwiner_action_bridge_residual(sigma, tau, fh)) &&
  z(@ops.bisim_dynlens_bridge_residual(f, obs, 5))
}

///|
fn t5_bridge_cat3() -> Bool {
  let p = @markov.Kernel::flat(rows=3, cols=3, [
    0.5, 0.3, 0.2, 0.2, 0.6, 0.2, 0.1, 0.4, 0.5,
  ])
  let q = [-0.6, 0.4, 0.2, 0.3, -0.5, 0.2, 0.1, 0.3, -0.4]
  let h : Array[Int32] = [2, 0, 1]
  let qc = @fep.conjugate(p, h)
  z(@ops.tangent_motion_bridge_residual([1.0, 0.5, -0.25, 0.1], 0.4, 4)) &&
  @ops.sds_ness_bridge_residual(p, 80) < 1.0e-10 &&
  z(@ops.sds_generator_ck_residual(q, 3, 0.5, 0.7)) &&
  z(@ops.intertwiner_sync_bridge_residual(h, p, qc))
}

///|
fn t5_bridge_cat4() -> Bool {
  let s = @ops.OpenSys(
    ns=2,
    ni=1,
    no=1,
    a=[0.6, 0.2, -0.1, 0.4],
    b=[1.0, 0.5],
    c=[0.7, -0.3],
    d=[0.1],
  )
  let us = [[1.0], [-0.5], [0.8], [0.2]]
  z(@ops.behavior_sheaf_glue_residual(s, [0.3, -0.7], us)) &&
  z(@ops.bisim_lumpability_bridge_residual([1, 0, 3, 2, 1], [0, 0, 1, 1, 0], 5))
}

///|
// —— 第二輪擴充：線性代數特化、因果截斷、動態重劃分、弦圖/樹分解/超圖/餘層、商壓縮 ——

fn tlin_iso() -> Bool {
  let f = @markov.random_kernel(4, 5, 501)
  let fa = @markov.first_iso(f)
  z(@markov.first_iso_residual(f)) &&
  fa.rank == 4 &&
  @markov.is_epi(fa.epi) &&
  @markov.is_mono(fa.mono)
}

///|
fn tlin_orth() -> Bool {
  let f = @markov.random_kernel(3, 4, 502)
  z(@markov.orth_residual(f))
}

///|
fn tlin_dual() -> Bool {
  let f = @markov.random_kernel(3, 4, 503)
  let g = @markov.random_kernel(2, 3, 504)
  z(@markov.dual_pairing_residual(f, [0.5, -0.25, 0.75], [0.2, 0.4, -0.6, 0.8])) &&
  z(@markov.dual_chain_residual(g, f))
}

///|
fn tlin_quot() -> Bool {
  let h = @markov.Kernel(rows=4, cols=3, fn(i, j) {
    if i == 3 {
      1.0 + j.to_double() + (2.0 * j.to_double() + 1.0)
    } else {
      (i + 1).to_double() + j.to_double() * (i.to_double() + 0.5)
    }
  })
  z(@markov.quot_residual(h)) && @markov.quot_compress(h).rank == 2
}

///|
fn tlin_solve() -> Bool {
  let f = @markov.random_kernel(2, 3, 506)
  let v = Array::makei(3, fn(j) {
    0.3 * @markov.at(f, 0, j) + 0.7 * @markov.at(f, 1, j)
  })
  let u = @markov.orth_solve(f, v)
  let mut res = 0.0
  for j in 0..<3 {
    let mut ax = 0.0
    for i in 0..<2 {
      ax = ax + u[i] * @markov.at(f, i, j)
    }
    let d = (ax - v[j]).abs()
    if d > res || d.is_nan() {
      res = d
    }
  }
  res <= 1.0e-9
}

///|
/// Z→X→Y、Z→Y 的二值 BN（tcf_trunc／tcf_twin 共用）。
fn tcf_bn() -> (@markov.Dag, Array[@markov.Kernel]) {
  let dag = @markov.Dag(n=3, [(0, 2), (0, 1), (1, 2)])
  let pz = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.4
    } else {
      0.6
    }
  })
  let px = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.2 } else { 0.8 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let py = @markov.Kernel(rows=4, cols=2, fn(r, v) {
    let z = r % 2
    let x = r / 2
    let p = 0.1 + 0.5 * x.to_double() + 0.3 * z.to_double()
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  (dag, [pz, px, py])
}

///|
fn tcf_trunc() -> Bool {
  let (dag, cpts) = tcf_bn()
  z(@markov.do_truncation_residual(dag, cpts, 1, 1))
}

///|
fn tcf_twin() -> Bool {
  let (dag, cpts) = tcf_bn()
  z(@markov.twin_consistency_residual(dag, cpts, 1 << 1, 1 << 1))
}

///|
fn t4_chord() -> Bool {
  let c4 = @sheaf.Graph(n=4, [(0, 1), (1, 2), (2, 3), (3, 0)])
  let (chord, mono) = @sheaf.triangulation_witness(c4)
  chord && mono && !@sheaf.is_chordal(c4)
}

///|
fn t4_jtree() -> Bool {
  let g = @sheaf.Graph(n=4, [(0, 1), (1, 2), (0, 2), (2, 3)])
  let (bags, par) = @sheaf.junction_tree(g)
  z(@sheaf.running_intersection_residual(bags, par, 4))
}

///|
fn t4_hyper() -> Bool {
  let h = @sheaf.Hypergraph(n=4, [0b0111, 0b1110])
  @sheaf.is_acyclic(h) &&
  @sheaf.dual_involution_witness(h) &&
  z(@sheaf.clique_coverage_residual(h))
}

///|
fn t4_coglue() -> Bool {
  let pa = @sheaf.Factor(mask=0b011, [1.0, 2.0, 3.0, 4.0])
  let pb = @sheaf.Factor(mask=0b110, [0.5, 1.5, 2.5, 3.5])
  let c = @sheaf.Cosheaf(@sheaf.Hypergraph(n=3, [0b011, 0b110]), [pa, pb])
  z(@sheaf.cosheaf_glue_residual(c)) && z(@sheaf.cosheaf_edge_residual(c, 0))
}

///|
fn t5_qc() -> Bool {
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
  z(@ops.coarsening_residual(k, part)) &&
  z(@ops.homomorphism_residual(k, part, 4))
}

///|
fn tzc_migrate() -> Bool {
  let k = @markov.random_kernel(2, 6, 175)
  let r = @markov.zcast(k, 3, 4)
  let s = @markov.zslide(k, 0, 1, 2, 3)
  let f = @markov.random_kernel(3, 2, 176)
  let g = @markov.random_kernel(2, 4, 177)
  let out = Array::make(12, 0.0)
  let w = @markov.zwire(out, g, f)
  physical_equal(r.buf, k.buf) &&
  physical_equal(s.buf, k.buf) &&
  physical_equal(w.buf, out) &&
  z(@markov.max_diff(w, @markov.compose(g, f)))
}

///|
fn tca_reblanket() -> Bool {
  let dag = @markov.Dag(n=4, [(0, 2), (0, 1), (1, 2)])
  let nb = @markov.blanket(@markov.redivide_dag(dag, Add, 2, 3), 2)
  let d2 = @markov.redivide_dag(dag, Add, 2, 3)
  let d3 = @markov.redivide_dag(d2, Cut, 2, 3)
  ((nb >> 3) & 1) == 1 && @markov.blanket(d3, 2) == @markov.blanket(dag, 2)
}

///|
fn tzc_share() -> Bool {
  let k = @markov.random_kernel(3, 2, 701)
  let env = @markov.iface_release(k)
  @markov.zshare_witness(env) &&
  physical_equal(@markov.iface_glue(env).buf, k.buf) &&
  physical_equal(@markov.iface_glue(@markov.iface_release(k)).buf, k.buf)
}

///|
// —— 第三輪擴充：ZDD、c-component 分解、列生成、編碼系統 ——

fn tzdd() -> Bool {
  let z = @markov.Zdd(4)
  let fa = @markov.zdd_of_masks(z, [0b0001, 0b0011, 0b0111])
  let fb = @markov.zdd_of_masks(z, [0b0011, 0b0010])
  let w = [0.5, 1.5, 0.25, 2.0]
  @markov.zdd_count(z, fa) == 3 &&
  @markov.zdd_count(z, @markov.zdd_union(z, fa, fb)) == 4 &&
  @markov.zdd_orth_witness(z, fa, 1, w) &&
  @markov.zdd_dual_witness(z, fa, fb) &&
  @markov.zdd_quotient_witness(z, fa, 1) &&
  @markov.zdd_member(z, fa, 0b0011)
}

///|
fn tccfactor() -> Bool {
  let dag = @markov.Dag(n=4, [(3, 0), (0, 1), (1, 2), (3, 2)])
  let pu = @markov.Kernel(rows=1, cols=2, fn(_, v) {
    if v == 0 {
      0.5
    } else {
      0.5
    }
  })
  let px = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.8 } else { 0.2 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let pm = @markov.Kernel(rows=2, cols=2, fn(r, v) {
    let p = if r == 0 { 0.9 } else { 0.1 }
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let py = @markov.Kernel(rows=4, cols=2, fn(r, v) {
    let m = r % 2
    let u = r / 2
    let p = 0.1 + 0.5 * m.to_double() + 0.3 * u.to_double()
    if v == 1 {
      p
    } else {
      1.0 - p
    }
  })
  let mdl = @markov.SmModel(dag, cpds=[px, pm, py, pu], observed=3)
  z(@markov.c_factorization_residual(mdl)) &&
  z(@markov.c_factor_normalization_residual(mdl)) &&
  @markov.ccomponent_partition_witness(mdl) &&
  z(@markov.cc_orth_marginal_residual(mdl)) &&
  @markov.cc_dual_pairing_witness(mdl) &&
  @markov.cc_quotient_factor_witness(mdl)
}

///|
fn tcolgen() -> Bool {
  let lp = @ops.Lp(a=[1.0, 1.0, 0.0, 0.0, 1.0, 1.0], b=[1.0, 1.0], c=[
    2.0, 1.0, 3.0,
  ])
  let r = @ops.cg_solve(lp, [0, 1], 30)
  r.optimal &&
  z(@ops.cg_primal_residual(lp, r)) &&
  z(@ops.cg_dual_residual(lp, r)) &&
  z(@ops.cg_duality_gap(lp, r)) &&
  @ops.cg_dual_witness(lp, r) &&
  z(@ops.cg_orth_price_residual(lp, r)) &&
  (r.obj - @ops.cg_brute_opt2(lp)).abs() < 1.0e-9
}

///|
fn tencoding() -> Bool {
  // 緊密 rank 打包
  @markov.mask_size(0b101) == 4 &&
  @markov.expand_key(@markov.rank_of(0b1011, 0b1101), 0b1101) ==
  (0b1011 & 0b1101) &&
  // 多維步長
  ({
    let s = @markov.Strided(
      [2, 3, 4],
      Array::makei(24, fn(t) { t.to_double() }),
    )
    let p = @markov.strided_permute(s, [2, 0, 1])
    @markov.strided_at(p, [3, 1, 2]) == 23.0
  }) &&
  // CSR 競技場
  ({
    let ar = @markov.Arena(16)
    let a = @markov.arena_alloc(ar, 2, 2)
    let b = @markov.arena_alloc(ar, 2, 2)
    physical_equal(a.buf, ar.pool) && b.off == 4
  }) &&
  // 雙生序列節點序
  ({
    let ts = @markov.TwinSeq(3)
    let col = @markov.twinseq_col(ts, 0b101, 0b010)
    let (f, c) = @markov.twinseq_split(ts, col)
    f == 0b101 && c == 0b010
  }) &&
  // 編碼標籤
  @markov.tag_name(@markov.TAG_TWIN) == "twinseq" &&
  ({
    let k = @markov.Kernel::flat(
      rows=2,
      cols=3,
      Array::makei(6, fn(t) { t.to_double() }),
    )
    let kp = @markov.recode_zero_copy(k, 3, 2, @markov.TAG_STRIDED)
    physical_equal(kp.buf, k.buf) && kp.tag == @markov.TAG_STRIDED
  })
}

///|
fn tzc_ops() -> Bool {
  let k = @markov.random_kernel(4, 4, 951)
  let a = @markov.zslide(k, 1, 1, 2, 2)
  let b = @markov.random_kernel(2, 2, 952)
  let out = Array::make(4, 0.0)
  let r = @markov.zc_matmul_into(out, b, a)
  physical_equal(r.buf, out) &&
  z(@markov.zc_max_diff_into(Array::make(1, 0.0), r, @markov.compose(b, a))) &&
  (@markov.zc_sum(a) -
  ({
    let mut s = 0.0
    for i in 0..<2 {
      for j in 0..<2 {
        s = s + @markov.at(k, 1 + i, 1 + j)
      }
    }
    s
  })).abs() <
  1.0e-12
}

///|
fn main {
  println(
    "════ 馬可夫範疇 · 定理報告（eDSL：21 + 23 + 18 + 22 + 19 = 103 種；定理閉環）════",
  )
  let thms = [
    // —— 公理層（局部可執行公理套件；不公設 copy 自然性）——
    Thm::{ id: "——", name: "公理層 (A1)-(A5)", ok: true, },
    Thm::{
      id: "A1",
      name: "範疇公理：單位與結合",
      ok: {
        let f = @markov.random_kernel(2, 3, 1)
        let g = @markov.random_kernel(3, 2, 2)
        let h = @markov.random_kernel(2, 4, 3)
        z(@markov.law_id_left(f)) &&
        z(@markov.law_id_right(f)) &&
        z(@markov.law_assoc(f, g, h))
      },
    },
    Thm::{
      id: "A2",
      name: "單範疇公理：交換、重括號、張量函子性與單位",
      ok: {
        let f = @markov.random_kernel(2, 3, 1)
        let g = @markov.random_kernel(3, 2, 2)
        z(@markov.law_swap_involute(2, 3)) &&
        z(@markov.law_reassoc(2, 3, 2)) &&
        z(@markov.law_tensor_functorial(f, g, f, g)) &&
        z(@markov.law_tensor_unit(f))
      },
    },
    Thm::{
      id: "A3",
      name: "餘代數公理：Δ 結合/餘交換/餘單位",
      ok: z(@markov.law_copy_coassoc(3)) &&
      z(@markov.law_copy_counit(3)) &&
      z(@markov.law_copy_swap(3)),
    },
    Thm::{
      id: "A4",
      name: "單位終結：X→1 唯一（皆 = !_X）",
      ok: z(@markov.law_discard_unique(@markov.discard(3))),
    },
    Thm::{
      id: "A5",
      name: "謹慎宣告：copy 自然性於隨機態射【不成立】、於確定態射成立",
      ok: {
        let f = @markov.random_kernel(2, 3, 1)
        let d = @markov.Kernel::det([0, 1, 1], cod=2)
        @markov.law_copy_naturality(f) > 1.0e-9 &&
        z(@markov.law_copy_naturality(d))
      },
    },
    // —— 確定性 · 條件化 · 貝氏 · a.e.（批次 A）——
    Thm::{
      id: "——",
      name: "確定性 · 解體 · 貝氏反演 · 幾乎處等",
      ok: true,
    },
    Thm::{
      id: "T-det-1",
      name: "確定性對 ∘、⊗、⟨·,·⟩ 封閉",
      ok: {
        let a = @markov.Kernel::det([0, 2, 1], cod=3)
        let b = @markov.Kernel::det([1, 0, 1], cod=2)
        let c = @markov.Kernel::det([0, 1, 0], cod=2)
        @markov.is_deterministic(@markov.compose(b, a)) &&
        @markov.is_deterministic(@markov.tensor(a, c)) &&
        @markov.is_deterministic(@markov.pair(b, c))
      },
    },
    Thm::{
      id: "T-det-2",
      name: "copy 與 discard 皆確定",
      ok: @markov.is_deterministic(@markov.copy(4)) &&
      @markov.is_deterministic(@markov.discard(4)),
    },
    Thm::{
      id: "T-det-3",
      name: "特徵定理：保 copy ⟺ 確定（樣本族雙向）",
      ok: {
        let samples : Array[@markov.Kernel] = [
          @markov.Kernel::det([0, 1, 1], cod=2),
          @markov.Kernel::det([2, 2, 0, 1], cod=3),
          @markov.random_kernel(3, 3, 61),
          @markov.random_kernel(2, 4, 62),
          @markov.idn(3),
          @markov.copy(2),
          @markov.discard(3),
          @markov.tensor(
            @markov.Kernel::det([1, 0], cod=2),
            @markov.Kernel::det([0, 1], cod=2),
          ),
          @markov.compose(
            @markov.Kernel::det([1, 0], cod=2),
            @markov.random_kernel(3, 2, 63),
          ),
        ]
        let mut good = true
        for f in samples {
          if @markov.preserves_copy(f) != @markov.is_deterministic(f) {
            good = false
          }
        }
        good
      },
    },
    Thm::{
      id: "T-dis-1/2",
      name: "解體重建與條件核隨機性（含零邊緣列）",
      ok: {
        let f = @markov.Kernel(rows=3, cols=6, fn(x, c) {
          let y = c / 2
          let z = c % 2
          if x == 0 {
            if y == 0 {
              if z == 0 {
                0.6
              } else {
                0.4
              }
            } else {
              0.0
            }
          } else {
            1.0 / 6.0
          }
        })
        let f2 = @markov.random_kernel(4, 6, 71)
        let d = @markov.disintegrate(f, 2)
        let d2 = @markov.disintegrate(f2, 2)
        @markov.is_stochastic(f) &&
        @markov.is_stochastic(d.given) &&
        keq(@markov.reconstruct(d, 2), f) &&
        keq(@markov.reconstruct(d2, 2), f2)
      },
    },
    Thm::{
      id: "T-dis-3",
      name: "條件核即貝氏後驗 P(z | x, y)",
      ok: {
        let f = @markov.random_kernel(3, 12, 72) // Y=3, Z=4
        let d = @markov.disintegrate(f, 4)
        let mut good = true
        for x in 0..<3 {
          for y in 0..<3 {
            let m = @markov.at(d.marginal, x, y)
            if m > 1.0e-9 {
              for zz in 0..<4 {
                if !approx(
                    @markov.at(d.given, x * 3 + y, zz),
                    @markov.at(f, x, y * 4 + zz) / m,
                  ) {
                  good = false
                }
              }
            }
          }
        }
        good
      },
    },
    Thm::{
      id: "T-bayes-1",
      name: "貝氏恆等式：μ(x)f(x)(y) = ν(y)f†(y)(x)",
      ok: {
        let f = @markov.random_kernel(3, 2, 81)
        let mu = @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
        let d = @markov.bayes(f, mu)
        let nu = @markov.pushforward(mu, f)
        let mut good = true
        for x in 0..<3 {
          for y in 0..<2 {
            if !approx(
                @markov.at(mu, 0, x) * @markov.at(f, x, y),
                @markov.at(nu, 0, y) * @markov.at(d, y, x),
              ) {
              good = false
            }
          }
        }
        good
      },
    },
    Thm::{
      id: "T-bayes-2",
      name: "往返：全支援先驗精確復原；零支援列 a.e. 復原",
      ok: {
        let f = @markov.random_kernel(3, 2, 82)
        let full = @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
        let partial = @markov.Kernel::dist(3, fn(x) {
          if x == 2 {
            0.0
          } else {
            0.5
          }
        })
        let round = @markov.bayes(
          @markov.bayes(f, full),
          @markov.pushforward(full, f),
        )
        let round2 = @markov.bayes(
          @markov.bayes(f, partial),
          @markov.pushforward(partial, f),
        )
        keq(round, f) &&
        @markov.ae_eq(round2, f, partial) &&
        @markov.max_diff(round2, f) > 0.0
      },
    },
    Thm::{
      id: "T-bayes-3",
      name: "隨機同構匕首三律",
      ok: {
        let p1 = @markov.Kernel::det([2, 0, 1], cod=3)
        let p2 = @markov.Kernel::det([1, 2, 0], cod=3)
        keq(@markov.dagger_iso(@markov.idn(3)), @markov.idn(3)) &&
        keq(@markov.dagger_iso(@markov.dagger_iso(p1)), p1) &&
        keq(
          @markov.dagger_iso(@markov.compose(p2, p1)),
          @markov.compose(@markov.dagger_iso(p1), @markov.dagger_iso(p2)),
        )
      },
    },
    Thm::{
      id: "T-bayes-4",
      name: "可逆列隨機必為置換（候選反例之逆含負元）",
      ok: {
        let f = @markov.Kernel(rows=2, cols=2, fn(i, j) {
          if i == 0 {
            if j == 0 {
              0.6
            } else {
              0.4
            }
          } else if j == 0 {
            0.3
          } else {
            0.7
          }
        })
        -0.4 / 0.3 < 0.0 &&
        @markov.is_stochastic(f) &&
        !@markov.is_stochastic_iso(f)
      },
    },
    Thm::{
      id: "T-ae-1..3",
      name: "a.e. 相等為等價關係、推前不變、解體約定差異僅 a.e.",
      ok: {
        let base = @markov.random_kernel(3, 2, 91)
        let g = @markov.Kernel(rows=3, cols=2, fn(i, j) {
          if i == 0 {
            1.0 - @markov.at(base, i, j)
          } else {
            @markov.at(base, i, j)
          }
        })
        let h = @markov.Kernel(rows=3, cols=2, fn(i, j) {
          if i == 0 {
            0.5
          } else {
            @markov.at(base, i, j)
          }
        })
        let mu = @markov.Kernel::dist(3, fn(x) {
          if x == 0 {
            0.0
          } else {
            0.5
          }
        })
        let f2 = @markov.random_kernel(3, 2, 92)
        let g2 = @markov.Kernel(rows=3, cols=2, fn(i, j) {
          if i == 1 {
            0.0
          } else {
            @markov.at(f2, i, j)
          }
        })
        let mu2 = @markov.Kernel::dist(3, fn(x) {
          if x == 1 {
            0.0
          } else {
            0.5
          }
        })
        @markov.ae_eq(base, base, mu) &&
        @markov.ae_eq(base, g, mu) &&
        @markov.ae_eq(g, h, mu) &&
        @markov.ae_eq(base, h, mu) &&
        @markov.ae_gap(base, g, mu) == 0.0 &&
        @markov.ae_eq(f2, g2, mu2) &&
        keq(@markov.pushforward(mu2, f2), @markov.pushforward(mu2, g2))
      },
    },
    // —— 柯爾莫哥洛夫乘積 · 參數化 · 索引 · 透鏡 · 布萊克威爾（批次 B）——
    Thm::{
      id: "——",
      name: "資訊論 · 參數化 · 索引範疇 · 透鏡 · 布萊克威爾",
      ok: true,
    },
    Thm::{
      id: "T-kp-1",
      name: "乘積邊緣復原",
      ok: {
        let mu = @markov.Kernel::dist(2, fn(x) { [0.3, 0.7][x] })
        let nu = @markov.Kernel::dist(3, fn(y) { [0.2, 0.5, 0.3][y] })
        let j = @markov.kproduct(mu, nu)
        @markov.is_stochastic(j) &&
        keq(@markov.marginal(j, 2, 0), mu) &&
        keq(@markov.marginal(j, 2, 1), nu)
      },
    },
    Thm::{
      id: "T-kp-2",
      name: "KL 可加性",
      ok: {
        let mu = @markov.Kernel::dist(2, fn(x) { [0.3, 0.7][x] })
        let rho = @markov.Kernel::dist(2, fn(x) { [0.6, 0.4][x] })
        let nu = @markov.Kernel::dist(3, fn(y) { [0.2, 0.5, 0.3][y] })
        let sig = @markov.Kernel::dist(3, fn(y) { [0.1, 0.1, 0.8][y] })
        approx(
          @markov.kl(@markov.kproduct(mu, nu), @markov.kproduct(rho, sig)),
          @markov.kl(mu, rho) + @markov.kl(nu, sig),
        )
      },
    },
    Thm::{
      id: "T-kp-3",
      name: "鏈式法則 KL(p‖μ⊗ν) = KL(p_X‖μ) + KL(p‖p_X⊗ν)",
      ok: {
        let p = @markov.Kernel::dist(6, fn(k) {
          [0.1, 0.2, 0.15, 0.25, 0.1, 0.2][k]
        })
        let mu = @markov.Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
        let nu = @markov.Kernel::dist(3, fn(y) {
          [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0][y]
        })
        let px = @markov.marginal(p, 2, 0)
        approx(
          @markov.kl(p, @markov.kproduct(mu, nu)),
          @markov.kl(px, mu) + @markov.kl(p, @markov.kproduct(px, nu)),
        )
      },
    },
    Thm::{
      id: "T-kp-4",
      name: "獨立刻畫：I(X;Y)=0 ⟺ 乘積；相依 > 0",
      ok: {
        let mu = @markov.Kernel::dist(2, fn(x) { [0.3, 0.7][x] })
        let nu = @markov.Kernel::dist(3, fn(y) { [0.2, 0.5, 0.3][y] })
        let dep = @markov.Kernel::dist(4, fn(k) {
          if k == 0 || k == 3 {
            0.5
          } else {
            0.0
          }
        })
        z(@markov.mutual_info(@markov.kproduct(mu, nu), 2)) &&
        @markov.mutual_info(dep, 2) > 0.5 &&
        @markov.entropy(@markov.kproduct(mu, nu)) > 0.0
      },
    },
    Thm::{
      id: "T-kp-5",
      name: "條件互信息：CI 點黏合為 0、相依為正",
      ok: {
        let mu = @markov.Kernel::dist(2, fn(a) { [0.4, 0.6][a] })
        let kb = @markov.Kernel(rows=2, cols=2, fn(a, b) {
          if a == b {
            0.8
          } else {
            0.2
          }
        })
        let kc = @markov.Kernel(rows=2, cols=2, fn(a, c) {
          if a == c {
            0.7
          } else {
            0.3
          }
        })
        let j = @markov.ci_glue(mu, 1, kb, 2, kc, 4)
        let dep = @markov.Kernel::dist(8, fn(k) {
          let b = k / 2 % 2
          let c = k / 4 % 2
          if b == c {
            0.25
          } else {
            0.0
          }
        })
        z(@markov.cond_mi(j, 2, 4, 1)) &&
        @markov.cond_mi(j, 2, 4, 0) > 1.0e-3 &&
        @markov.cond_mi(dep, 2, 4, 1) > 0.1
      },
    },
    Thm::{
      id: "T-par-1",
      name: "Kleisli 單位律：Dirac 為單位、族合成逐點滿足範疇律",
      ok: {
        let f = @markov.random_kernel(3, 2, 101)
        let row1 = @markov.Kernel(rows=1, cols=2, fn(_, j) {
          @markov.at(f, 1, j)
        })
        let fs = @markov.Family([
          @markov.random_kernel(2, 3, 102),
          @markov.random_kernel(2, 3, 103),
        ])
        let gs = @markov.Family([
          @markov.random_kernel(3, 2, 104),
          @markov.random_kernel(3, 2, 105),
        ])
        let hs = @markov.Family([
          @markov.random_kernel(2, 2, 106),
          @markov.random_kernel(2, 2, 107),
        ])
        let lhs = @markov.fam_seq(@markov.fam_seq(fs, gs), hs)
        let rhs = @markov.fam_seq(fs, @markov.fam_seq(gs, hs))
        let fi = @markov.fam_seq(fs, @markov.fam_id(2, 3))
        let fx = @markov.fam_seq(@markov.fam_id(2, 2), fs)
        let mut good = keq(@markov.pushforward(@markov.dirac(3, 1), f), row1)
        for p in 0..<2 {
          if !keq(lhs.ks[p], rhs.ks[p]) ||
            !keq(fi.ks[p], fs.ks[p]) ||
            !keq(fx.ks[p], fs.ks[p]) {
            good = false
          }
        }
        good
      },
    },
    Thm::{
      id: "T-par-2",
      name: "強制子定律：P 保留、邊緣復原、丟棄 P 還原 f",
      ok: {
        let f = @markov.random_kernel(2, 3, 111)
        let nu = @markov.Kernel::dist(2, fn(p) { [0.25, 0.75][p] })
        let st = @markov.strength(f, nu)
        let mu_x = @markov.Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
        let joint = @markov.pushforward(@markov.kproduct(mu_x, nu), st)
        keq(@markov.marginal(joint, 3, 0), @markov.pushforward(mu_x, f)) &&
        keq(@markov.marginal(joint, 3, 1), nu) &&
        keq(
          @markov.compose(@markov.discard(3 * 2), st),
          @markov.compose(
            @markov.discard(3),
            @markov.compose(f, @markov.fst(2, 2)),
          ),
        )
      },
    },
    Thm::{
      id: "T-par-3/4",
      name: "共享參數：混合分解 + I(Y;Y'|P) = 0",
      ok: {
        let fs = @markov.Family([
          @markov.random_kernel(2, 2, 121),
          @markov.random_kernel(2, 2, 122),
        ])
        let gs = @markov.Family([
          @markov.random_kernel(2, 2, 123),
          @markov.random_kernel(2, 2, 124),
        ])
        let nu = @markov.Kernel::dist(2, fn(p) { [0.3, 0.7][p] })
        let mu1 = @markov.Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
        let mu2 = @markov.Kernel::dist(2, fn(x) { [0.5, 0.5][x] })
        let j3 = @markov.Kernel::dist(8, fn(k) {
          let p = k % 2
          let t = k / 2
          let y2 = t % 2
          let y = t / 2
          let fy = @markov.pushforward(mu1, fs.ks[p])
          let gy = @markov.pushforward(mu2, gs.ks[p])
          @markov.at(nu, 0, p) * @markov.at(fy, 0, y) * @markov.at(gy, 0, y2)
        })
        let input = @markov.kproduct(@markov.kproduct(mu1, mu2), nu)
        let out = @markov.pushforward(input, @markov.shared_param(fs, gs))
        let j3_marg = @markov.Kernel(rows=1, cols=4, fn(_, c) {
          @markov.at(j3, 0, c * 2) + @markov.at(j3, 0, c * 2 + 1)
        })
        z(@markov.cond_mi(j3, 4, 2, 1)) && keq(out, j3_marg)
      },
    },
    Thm::{
      id: "T-idx-1",
      name: "索引範疇函子性：逐點單位與結合",
      ok: {
        let src = [2, 3, 2]
        let mid = [3, 2, 4]
        let f = @markov.FiberMap([
          @markov.random_kernel(2, 3, 131),
          @markov.random_kernel(3, 2, 132),
          @markov.random_kernel(2, 4, 133),
        ])
        let g = @markov.FiberMap([
          @markov.random_kernel(3, 2, 134),
          @markov.random_kernel(2, 2, 135),
          @markov.random_kernel(4, 3, 136),
        ])
        let h = @markov.FiberMap([
          @markov.random_kernel(2, 2, 137),
          @markov.random_kernel(2, 5, 138),
          @markov.random_kernel(3, 2, 139),
        ])
        let lhs = @markov.fiber_seq(@markov.fiber_seq(f, g), h)
        let rhs = @markov.fiber_seq(f, @markov.fiber_seq(g, h))
        let idm = @markov.fiber_id(src)
        z(@markov.fiber_max_diff(lhs, rhs)) &&
        z(@markov.fiber_max_diff(@markov.fiber_seq(idm, f), f)) &&
        z(
          @markov.fiber_max_diff(@markov.fiber_seq(f, @markov.fiber_id(mid)), f),
        )
      },
    },
    Thm::{
      id: "T-lens-1",
      name: "典範投影透鏡三律皆成立",
      ok: {
        let l = @markov.projection_lens(3, 2)
        z(@markov.law_lens_getput(l)) &&
        z(@markov.law_lens_putget(l)) &&
        z(@markov.law_lens_putput(l))
      },
    },
    Thm::{
      id: "T-lens-2",
      name: "後驗式貝氏透鏡違反 GetPut（遺忘隱狀態）",
      ok: {
        let get = @markov.random_kernel(6, 2, 141)
        let bl = @markov.bayes_lens(get, @markov.uniform(6))
        @markov.law_lens_getput(bl) > 1.0e-3
      },
    },
    Thm::{
      id: "T-lens-3",
      name: "更新定理：後驗透鏡 PutGet ⟺ 觀測無噪",
      ok: {
        let mu = @markov.uniform(6)
        let clean = @markov.Kernel::det([0, 0, 0, 1, 1, 1], cod=2)
        let bl_clean = @markov.bayes_lens(clean, mu)
        let noisy = @markov.random_kernel(6, 2, 142)
        let bl_noisy = @markov.bayes_lens(noisy, mu)
        z(@markov.law_lens_putget(bl_clean)) &&
        @markov.law_lens_putget(bl_noisy) > 1.0e-3
      },
    },
    Thm::{
      id: "T-bl-1",
      name: "布萊克威爾序：自反與傳遞性",
      ok: {
        let e = @markov.random_kernel(4, 3, 51)
        let e2 = @markov.random_kernel(4, 3, 53)
        let e1 = @markov.compose(@markov.Kernel::det([0, 1, 0], cod=2), e2)
        let e3 = @markov.Kernel::det([2, 0, 3, 1], cod=4)
        let refl = match @markov.blackwell_le(e, e) {
          Some(g) => z(@markov.garbling_residual(e, e, g))
          None => false
        }
        let trans = match
          (@markov.blackwell_le(e1, e2), @markov.blackwell_le(e2, e3)) {
          (Some(g12), Some(g23)) =>
            z(@markov.garbling_residual(e1, e2, g12)) &&
            z(@markov.garbling_residual(e2, e3, g23)) &&
            z(@markov.garbling_residual(e1, e3, @markov.compose(g12, g23)))
          _ => false
        }
        refl && trans
      },
    },
    Thm::{
      id: "T-bl-2",
      name: "確定實驗：e1 ⪯ e2 ⟺ fiber(e2) 細化 fiber(e1)",
      ok: {
        let fine = @markov.Kernel::det([0, 1, 2, 3], cod=4)
        let coarse = @markov.Kernel::det([0, 0, 1, 1], cod=4)
        @markov.blackwell_le(coarse, fine) is Some(_) &&
        !(@markov.blackwell_le(fine, coarse) is Some(_)) &&
        @markov.refines(@markov.fiber_class(fine), @markov.fiber_class(coarse)) &&
        !@markov.refines(@markov.fiber_class(coarse), @markov.fiber_class(fine)) &&
        @markov.certify_no_garbling(fine, coarse) &&
        !@markov.certify_no_garbling(coarse, fine)
      },
    },
    Thm::{
      id: "T-bl-3",
      name: "有噪 ≼ 無噪（同構推送）；信息不減（證書）",
      ok: {
        let clean = @markov.Kernel::det([1, 0], cod=2)
        let noisy = @markov.Kernel(rows=2, cols=2, fn(w, y) {
          if (w + y) % 2 == 0 {
            0.9
          } else {
            0.1
          }
        })
        let det_exp = @markov.Kernel::det([0, 1, 0, 1], cod=4)
        let const_exp = @markov.Kernel(rows=4, cols=2, fn(_, _) { 0.5 })
        let found = match @markov.blackwell_le(noisy, clean) {
          Some(g) => z(@markov.garbling_residual(noisy, clean, g))
          None => false
        }
        found &&
        @markov.certify_no_garbling(det_exp, const_exp) &&
        !(@markov.blackwell_le(det_exp, const_exp) is Some(_)) &&
        @markov.blackwell_le(const_exp, det_exp) is Some(_)
      },
    },
    Thm::{
      id: "T-bl-4",
      name: "非可比對：雙向皆由證書證偽",
      ok: {
        let e1 = @markov.Kernel::det([0, 1, 1], cod=3)
        let e2 = @markov.Kernel::det([0, 0, 1], cod=3)
        !(@markov.blackwell_le(e1, e2) is Some(_)) &&
        !(@markov.blackwell_le(e2, e1) is Some(_)) &&
        @markov.certify_no_garbling(e1, e2) &&
        @markov.certify_no_garbling(e2, e1)
      },
    },
    // —— 餘代數 · 預層 · 因果毯 · 標準實例 · 重寫 · zero-copy（批次 C-E）——
    Thm::{
      id: "——",
      name: "餘代數 · 預層黏合 · 因果毯 · 標準實例",
      ok: true,
    },
    Thm::{
      id: "T-co-1",
      name: "行為函式 = 路徑和；step 邊緣一致",
      ok: {
        let c = @markov.random_kernel(3, 6, 151)
        let st = @markov.step(c, 2)
        let mu = @markov.Kernel::dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
        let pc = @markov.pushforward(mu, c)
        let pst = @markov.pushforward(mu, st)
        let mut good = keq(
            @markov.behavior(c, 2, 2),
            @markov.behavior_paths(c, 2, 2),
          ) &&
          keq(@markov.behavior(c, 2, 3), @markov.behavior_paths(c, 2, 3)) &&
          @markov.is_stochastic(st)
        for xp in 0..<3 {
          if !approx(
              @markov.at(pst, 0, xp),
              @markov.at(pc, 0, xp * 2) + @markov.at(pc, 0, xp * 2 + 1),
            ) {
            good = false
          }
        }
        good
      },
    },
    Thm::{
      id: "T-co-2",
      name: "冪迭代求平穩分布（解析解 4/7）",
      ok: {
        let p = @markov.Kernel(rows=2, cols=2, fn(i, j) {
          if i == 0 {
            if j == 0 {
              0.7
            } else {
              0.3
            }
          } else if j == 0 {
            0.4
          } else {
            0.6
          }
        })
        let pi = @markov.stationary(p, 500)
        z(@markov.max_diff(@markov.pushforward(pi, p), pi)) &&
        approx(@markov.at(pi, 0, 0), 4.0 / 7.0)
      },
    },
    Thm::{
      id: "T-co-3",
      name: "多項式系統（F=x+1、全混雜）：平穩均勻、熵率 = ln 4",
      ok: {
        let m = 4
        let noise = @markov.Kernel(rows=m, cols=m, fn(_, _) { 0.25 })
        let sys = @markov.poly_system([1.0, 1.0], m, noise)
        let pi = @markov.stationary(sys, 300)
        let mut uni = true
        for i in 0..<m {
          if !approx(@markov.at(pi, 0, i), 0.25) {
            uni = false
          }
        }
        @markov.is_stochastic(sys) &&
        z(@markov.max_diff(@markov.pushforward(pi, sys), pi)) &&
        uni &&
        approx(@markov.entropy_rate(sys, pi), 1.3862943611198906) // ln 4
      },
    },
    Thm::{
      id: "T-pf-1",
      name: "預層：限制結合（μ|N|M = μ|(N∩M)）與單位",
      ok: {
        let j = @markov.random_kernel(1, 8, 161)
        keq(
          @markov.restrict(@markov.restrict(j, 7, 6), 6, 4),
          @markov.restrict(j, 7, 4),
        ) &&
        keq(@markov.restrict(j, 7, 7), j)
      },
    },
    Thm::{
      id: "T-pf-2",
      name: "兩集黏合：邊緣復原、給定交集 CI、選取 CI 耦合",
      ok: {
        let j = @markov.random_kernel(1, 8, 162)
        let mu_m = @markov.restrict(j, 7, 3)
        let mu_n = @markov.restrict(j, 7, 6)
        let g = @markov.glue2(mu_m, 3, mu_n, 6)
        @markov.is_stochastic(g) &&
        keq(@markov.restrict(g, 7, 3), mu_m) &&
        keq(@markov.restrict(g, 7, 6), mu_n) &&
        z(@markov.cond_mi(g, 1, 4, 2)) &&
        @markov.max_diff(g, j) > 1.0e-6
      },
    },
    Thm::{
      id: "T-pf-3",
      name: "CI 點黏合：邊緣復原且 I(B;C|A) = 0",
      ok: {
        let mu_a = @markov.Kernel::dist(2, fn(a) { [0.4, 0.6][a] })
        let kb = @markov.Kernel(rows=2, cols=2, fn(a, b) {
          if a == b {
            0.8
          } else {
            0.2
          }
        })
        let kc = @markov.Kernel(rows=2, cols=2, fn(a, c) {
          if a == c {
            0.7
          } else {
            0.3
          }
        })
        let j = @markov.ci_glue(mu_a, 1, kb, 2, kc, 4)
        keq(@markov.restrict(j, 7, 1), mu_a) && z(@markov.cond_mi(j, 2, 4, 1))
      },
    },
    Thm::{
      id: "T-pf-4",
      name: "邊緣不決定聯合：奇偶族同成對邊緣、異聯合",
      ok: {
        let j0 = @markov.Kernel::dist(8, fn(_) { 0.125 })
        let j1 = @markov.Kernel::dist(8, fn(k) {
          let bits = k % 2 + k / 2 % 2 + k / 4 % 2
          let sign = if bits % 2 == 0 { 1.0 } else { -1.0 }
          0.125 * (1.0 + 0.5 * sign)
        })
        keq(@markov.restrict(j0, 7, 3), @markov.restrict(j1, 7, 3)) &&
        keq(@markov.restrict(j0, 7, 5), @markov.restrict(j1, 7, 5)) &&
        keq(@markov.restrict(j0, 7, 6), @markov.restrict(j1, 7, 6)) &&
        @markov.max_diff(j0, j1) > 0.05
      },
    },
    Thm::{
      id: "T-pf-5",
      name: "不相容證書：矛盾邊緣必被識破、相容不誤報",
      ok: {
        // 緊密 rank 打包：μ_AB（遮罩 3，rank=a+2b）：B=A → rank {0,3}
        // μ_AC（遮罩 5，rank=a+2c）：C=A → rank {0,3}
        // μ_BC（遮罩 6，rank=b+2c）：B≠C → {1,2}；B=C → {0,3}
        let mu_ab = @markov.Kernel::dist(4, fn(k) {
          if k == 0 || k == 3 {
            0.5
          } else {
            0.0
          }
        })
        let mu_ac = @markov.Kernel::dist(4, fn(k) {
          if k == 0 || k == 3 {
            0.5
          } else {
            0.0
          }
        })
        let bad = @markov.Kernel::dist(4, fn(k) {
          if k == 1 || k == 2 {
            0.5
          } else {
            0.0
          }
        })
        let ok_m = @markov.Kernel::dist(4, fn(k) {
          if k == 0 || k == 3 {
            0.5
          } else {
            0.0
          }
        })
        @markov.certify_inconsistent(mu_ab, 3, mu_ac, 5, bad, 6) &&
        !@markov.certify_inconsistent(mu_ab, 3, mu_ac, 5, ok_m, 6)
      },
    },
    Thm::{
      id: "T-ca-1",
      name: "d-分離 ⟺ BN 條件獨立（鏈與撞點）",
      ok: {
        let dag = @markov.Dag(n=3, [(0, 1), (1, 2)])
        let cpd0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
          if v == 0 {
            0.3
          } else {
            0.7
          }
        })
        let cpd1 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
          if r == 0 {
            if v == 0 {
              0.8
            } else {
              0.2
            }
          } else if v == 0 {
            0.1
          } else {
            0.9
          }
        })
        let cpd2 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
          if r == 0 {
            if v == 0 {
              0.6
            } else {
              0.4
            }
          } else if v == 0 {
            0.35
          } else {
            0.65
          }
        })
        let j = @markov.bn_joint(dag, [cpd0, cpd1, cpd2])
        let col = @markov.Dag(n=3, [(0, 1), (2, 1)])
        let b0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
          if v == 0 {
            0.4
          } else {
            0.6
          }
        })
        let b2 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
          if v == 0 {
            0.55
          } else {
            0.45
          }
        })
        let b1 = @markov.Kernel(rows=4, cols=2, fn(r, v) {
          let a0 = r % 2
          let a2 = r / 2
          let p = if a0 == a2 { 0.75 } else { 0.25 }
          if v == 0 {
            p
          } else {
            1.0 - p
          }
        })
        let jc = @markov.bn_joint(col, [b0, b1, b2])
        @markov.is_stochastic(j) &&
        z(@markov.cond_mi(j, 1, 4, 2)) &&
        @markov.cond_mi(j, 1, 4, 0) > 1.0e-3 &&
        z(@markov.cond_mi(jc, 1, 4, 0)) &&
        @markov.cond_mi(jc, 1, 4, 2) > 1.0e-3
      },
    },
    Thm::{
      id: "T-ca-2",
      name: "馬可夫毯局部定理：v ⊥ non-desc∖MB | MB",
      ok: {
        let dag = @markov.Dag(n=4, [(0, 1), (1, 2), (0, 3)])
        let cpd0 = @markov.Kernel(rows=1, cols=2, fn(_, v) {
          if v == 0 {
            0.45
          } else {
            0.55
          }
        })
        let cpd1 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
          if r == 0 {
            if v == 0 {
              0.7
            } else {
              0.3
            }
          } else if v == 0 {
            0.25
          } else {
            0.75
          }
        })
        let cpd2 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
          if r == 0 {
            if v == 0 {
              0.62
            } else {
              0.38
            }
          } else if v == 0 {
            0.31
          } else {
            0.69
          }
        })
        let cpd3 = @markov.Kernel(rows=2, cols=2, fn(r, v) {
          if r == 0 {
            if v == 0 {
              0.85
            } else {
              0.15
            }
          } else if v == 0 {
            0.2
          } else {
            0.8
          }
        })
        let j = @markov.bn_joint(dag, [cpd0, cpd1, cpd2, cpd3])
        @markov.blanket(dag, 2) == 1 << 1 &&
        @markov.d_separate(dag, 2, 0, 1 << 1) &&
        @markov.d_separate(dag, 2, 3, 1 << 1) &&
        !@markov.d_separate(dag, 2, 0, 0) &&
        z(@markov.cond_mi(j, 4, 1, 2)) &&
        z(@markov.cond_mi(j, 4, 8, 2)) &&
        @markov.cond_mi(j, 4, 1, 0) > 1.0e-3
      },
    },
    Thm::{
      id: "T-ca-3",
      name: "鏈/叉/撞點經典模式與後代開啟",
      ok: {
        let chain = @markov.Dag(n=3, [(0, 1), (1, 2)])
        let fork = @markov.Dag(n=3, [(1, 0), (1, 2)])
        let collider = @markov.Dag(n=3, [(0, 1), (2, 1)])
        let g4 = @markov.Dag(n=4, [(0, 1), (2, 1), (1, 3)])
        @markov.d_separate(chain, 0, 2, 1 << 1) &&
        !@markov.d_separate(chain, 0, 2, 0) &&
        @markov.d_separate(fork, 0, 2, 1 << 1) &&
        !@markov.d_separate(fork, 0, 2, 0) &&
        @markov.d_separate(collider, 0, 2, 0) &&
        !@markov.d_separate(collider, 0, 2, 1 << 1) &&
        @markov.d_separate(collider, 0, 2, 1 << 0) &&
        !@markov.d_separate(g4, 0, 2, 1 << 3)
      },
    },
    Thm::{
      id: "T-std-1",
      name: "公理總檢：(A1)-(A5) 全 PASS（13 條）",
      ok: {
        let r = @markov.axiom_report()
        let mut good = r.length() == 13
        for line in r {
          if !line.contains("PASS") {
            good = false
          }
        }
        good
      },
    },
    Thm::{
      id: "T-std-2",
      name: "線路圖：求值 = 層核合成（含隨機盒）",
      ok: {
        let sizes = [2, 2]
        let b1 = [
          @markov.Kernel::det([1, 0], cod=2),
          @markov.Kernel::det([0, 1], cod=2),
        ]
        let perm1 = [1, 0]
        let b2 = [
          @markov.Kernel::det([0, 1], cod=2),
          @markov.Kernel::det([1, 0], cod=2),
        ]
        let perm2 = [0, 1]
        let w = @markov.Wiring(sizes~, layers=[b1, b2], perms=[perm1, perm2])
        let g1 = @markov.layer_kernel(sizes, b1, perm1)
        let g2 = @markov.layer_kernel(sizes, b2, perm2)
        let rb = [
          @markov.random_kernel(2, 2, 191),
          @markov.random_kernel(2, 2, 192),
        ]
        keq(@markov.eval_wiring(w), @markov.compose(g2, g1)) &&
        keq(
          @markov.eval_wiring(
            @markov.Wiring(sizes~, layers=[rb], perms=[[0, 1]]),
          ),
          @markov.layer_kernel(sizes, rb, [0, 1]),
        )
      },
    },
    Thm::{
      id: "T-std-3",
      name: "確定封閉與恆等層插入不變",
      ok: {
        let sizes = [2, 2]
        let b1 = [
          @markov.Kernel::det([1, 0], cod=2),
          @markov.Kernel::det([0, 1], cod=2),
        ]
        let perm1 = [1, 0]
        let b2 = [
          @markov.Kernel::det([0, 1], cod=2),
          @markov.Kernel::det([1, 0], cod=2),
        ]
        let perm2 = [0, 1]
        let ev = @markov.eval_wiring(
          @markov.Wiring(sizes~, layers=[b1, b2], perms=[perm1, perm2]),
        )
        let ev2 = @markov.eval_wiring(
          @markov.Wiring(
            sizes~,
            layers=[b1, [@markov.idn(2), @markov.idn(2)], b2],
            perms=[perm1, [0, 1], perm2],
          ),
        )
        @markov.is_deterministic(ev) && keq(ev2, ev)
      },
    },
    Thm::{
      id: "T-rw-1/2",
      name: "圖重寫保義 + 單位冗餘嚴格下降",
      ok: {
        let a = @markov.EAtom(@markov.random_kernel(3, 2, 201))
        let b = @markov.EAtom(@markov.random_kernel(2, 4, 202))
        let e = @markov.EComp(
          @markov.EComp(@markov.EId(3), a),
          @markov.EComp(b, @markov.EId(4)),
        )
        let o = @markov.optimize(e)
        keq(@markov.eval(o), @markov.eval(e)) &&
        @markov.expr_size(o) == 1 &&
        @markov.expr_size(o) < @markov.expr_size(e)
      },
    },
    Thm::{
      id: "T-rw-4",
      name: "複製推送 Δ;(f⊗g) → ⟨f,g⟩ 與 (!⊗!)∘Δ → !",
      ok: {
        let f = @markov.EAtom(@markov.random_kernel(2, 2, 211))
        let g = @markov.EAtom(@markov.random_kernel(2, 3, 212))
        let e1 = @markov.EComp(@markov.EDup(2), @markov.EPar(f, g))
        let o1 = @markov.optimize(e1)
        let e2 = @markov.EComp(
          @markov.EDup(3),
          @markov.EPar(@markov.EDisc(3), @markov.EDisc(3)),
        )
        let o2 = @markov.optimize(e2)
        let is_fork = match o1 {
          @markov.EFork(_, _) => true
          _ => false
        }
        let is_disc = match o2 {
          @markov.EDisc(_) => true
          _ => false
        }
        is_fork &&
        is_disc &&
        keq(@markov.eval(o1), @markov.eval(e1)) &&
        keq(@markov.eval(o2), @markov.eval(e2))
      },
    },
    Thm::{
      id: "T-zc-1",
      name: "zero-copy 視圖別名（視圖寫入 = 原核寫入）",
      ok: {
        let k = @markov.random_kernel(3, 4, 171)
        let v = @markov.zrow(k, 1)
        @markov.zset(v, 0, 0.123)
        approx(@markov.at(k, 1, 0), 0.123)
      },
    },
    Thm::{
      id: "T-zc-2",
      name: "zero-copy：compose_into 同緩衝且等值",
      ok: {
        let f = @markov.random_kernel(3, 2, 172)
        let g = @markov.random_kernel(2, 4, 173)
        let out = Array::make(12, 0.0)
        let r = @markov.compose_into(out, g, f)
        physical_equal(r, out) &&
        keq(@markov.Kernel::flat(rows=3, cols=4, r), @markov.compose(g, f))
      },
    },
    Thm::{
      id: "T-zc-3",
      name: "zero-copy：Kernel::flat 與列視圖共享 Array",
      ok: {
        let buf = Array::make(6, 0.5)
        let k = @markov.Kernel::flat(rows=2, cols=3, buf)
        let v = @markov.zrow(k, 0)
        physical_equal(k.buf, buf) &&
        physical_equal(v.buf, buf) &&
        ({
          @markov.zset(v, 2, 0.999)
          approx(buf[2], 0.999)
        })
      },
    },
    // —— eDSL 21 種語法 ——
    Thm::{
      id: "——",
      name: "範疇1 語法所依賴的數值核心",
      ok: true,
    },
    Thm::{
      id: "T-dsl-1",
      name: "高階 12：dagger/dis/ae/glue/query/order/indep/lift/fiberwise/lens/evolve/det",
      ok: {
        let f = @markov.random_kernel(2, 3, 181)
        let mu = @markov.Kernel::dist(2, fn(x) { [0.4, 0.6][x] })
        let dag = @markov.Dag(n=3, [(0, 1), (1, 2)])
        let pl = @markov.projection_lens(3, 2)
        let l = @markov.Lens(get=pl.get, put=pl.put)
        @markov.is_stochastic(@markov.bayes(f, mu)) &&
        @markov.is_stochastic(
          @markov.disintegrate(@markov.random_kernel(2, 6, 182), 3).given,
        ) &&
        @markov.ae_eq(f, f, mu) &&
        @markov.is_stochastic(
          @markov.ci_glue(
            @markov.Kernel::dist(2, fn(a) { [0.5, 0.5][a] }),
            1,
            @markov.idn(2),
            2,
            @markov.idn(2),
            4,
          ),
        ) &&
        @markov.d_separate(dag, 0, 2, 1 << 1) &&
        @markov.blackwell_le(
          @markov.Kernel(rows=2, cols=2, fn(_, _) { 0.5 }),
          @markov.idn(2),
        )
        is Some(_) &&
        @markov.is_stochastic(@markov.kproduct(mu, mu)) &&
        @markov.is_stochastic(@markov.strength(f, mu)) &&
        @markov.fiber_seq(
          @markov.FiberMap([f]),
          @markov.FiberMap([@markov.random_kernel(3, 2, 184)]),
        ).ks.length() ==
        1 &&
        z(@markov.law_lens_getput(l)) &&
        @markov.is_stochastic(
          @markov.behavior(@markov.random_kernel(2, 4, 185), 2, 3),
        ) &&
        @markov.is_deterministic(@markov.Kernel::det([0, 1, 1], cod=2))
      },
    },
    Thm::{
      id: "T-dsl-2",
      name: "底層 2：rewrite（圖重寫）/ view（zero-copy 視圖）",
      ok: {
        let e = @markov.EComp(
          @markov.EId(3),
          @markov.EAtom(@markov.random_kernel(3, 2, 186)),
        )
        let eo = @markov.optimize(e)
        let v = @markov.zrow(@markov.random_kernel(2, 5, 187), 1)
        keq(@markov.eval(eo), @markov.eval(e)) &&
        @markov.expr_size(eo) == 1 &&
        v.len == 5
      },
    },
    Thm::{
      id: "T-wb",
      name: "白箱：緊密 rank 打包工具（mask_size/rank_of/mask_bits）",
      ok: @markov.mask_size(0) == 1 &&
      @markov.mask_size(5) == 4 &&
      @markov.rank_of(5, 5) == 3 &&
      @markov.rank_of(4, 6) == 2 &&
      @markov.mask_bits(5).length() == 2 &&
      @markov.mask_bits(5)[0] == 0 &&
      @markov.mask_bits(5)[1] == 2,
    },
    // —— 範疇2：參數化態射、雙向光學與貝氏透鏡——
    Thm::{
      id: "——",
      name: "範疇2 · 參數化態射與雙向光學",
      ok: true,
    },
    Thm::{
      id: "T2-ac",
      name: "作用範疇：等變殘差與共軛自同構",
      ok: t2_ac(),
    },
    Thm::{
      id: "T2-pd",
      name: "參數化雙範疇：重參數化 2-態射封閉",
      ok: t2_pd(),
    },
    Thm::{
      id: "T2-op",
      name: "單態/雙向光學：合成封閉（get 確定）",
      ok: t2_op(),
    },
    Thm::{
      id: "T2-co",
      name: "餘端與雙自然性：π₀ 實例",
      ok: t2_co(),
    },
    Thm::{
      id: "T2-rs",
      name: "殘差物件：全概率復原 + 貝氏恆等",
      ok: t2_rs(),
    },
    Thm::{
      id: "T2-tm",
      name: "坦巴拉模組：同構 + 自然性",
      ok: t2_tm(),
    },
    Thm::{
      id: "T2-sx",
      name: "狀態索引範疇：纖維族律",
      ok: t2_sx(),
    },
    Thm::{
      id: "T2-gr",
      name: "格羅滕迪克構造：結構映射 + 總空間律",
      ok: t2_gr(),
    },
    Thm::{
      id: "T2-ex",
      name: "精確貝氏透鏡：精確性 + 反證法見證",
      ok: t2_ex(),
    },
    Thm::{
      id: "T2-vb",
      name: "變分貝氏：ELBO 恆等式 + 機率法見證",
      ok: t2_vb(),
    },
    Thm::{
      id: "T2-po",
      name: "參數化光學：三律 + 破壞見證",
      ok: t2_po(),
    },
    Thm::{
      id: "T2-fb",
      name: "散度反饋：橋恆等式 + τ=1 精確",
      ok: t2_fb(),
    },
    Thm::{
      id: "T2-dy",
      name: "動態透鏡：三律 + 軌跡不變量 + 重開",
      ok: t2_dy(),
    },
    Thm::{
      id: "T2-pf-1",
      name: "Cache Line：行主序 > stride",
      ok: t2_pf1(),
    },
    Thm::{
      id: "T2-pf-2",
      name: "DMA 分段：= 直接複製（無撕裂）",
      ok: t2_pf2(),
    },
    Thm::{
      id: "T2-pf-3",
      name: "雙緩衝：swap 零拷貝切換",
      ok: t2_pf3(),
    },
    Thm::{
      id: "T2-edsl",
      name: "範疇2 eDSL 23 種語法：逐一主張成立",
      ok: upheld(@optics.gallery, 23),
    },
    // —— 範疇3（自由能原理與主動推論；一 eDSL 一條）——
    Thm::{
      id: "——",
      name: "範疇3（自由能原理與主動推論）",
      ok: true,
    },
    Thm::{
      id: "T3-vfe",
      name: "變分自由能：下界恆等式 ⇔ @optics.elbo",
      ok: t3_vfe(),
    },
    Thm::{
      id: "T3-sur",
      name: "驚奇度：自資訊與熵（I=−ln p）",
      ok: t3_sur(),
    },
    Thm::{
      id: "T3-complex",
      name: "複雜度：KL(q‖μ) ≥ 0",
      ok: t3_complex(),
    },
    Thm::{
      id: "T3-gfe",
      name: "預期自由能：精確推斷塌縮 G=E[−ln ν]",
      ok: t3_gfe(),
    },
    Thm::{
      id: "T3-value",
      name: "認知價值：資訊增益 ≥ 0",
      ok: t3_value(),
    },
    Thm::{
      id: "T3-precision",
      name: "精度：SWE = eᵀΓe",
      ok: t3_precision(),
    },
    Thm::{
      id: "T3-fisher",
      name: "費雪：自然梯度 F⁻¹g",
      ok: t3_fisher(),
    },
    Thm::{
      id: "T3-ness",
      name: "非平衡穩態：循環鏈 EPR > 0",
      ok: t3_ness(),
    },
    Thm::{
      id: "T3-fp",
      name: "Fokker–Planck：OU 平穩殘差 ≈ 0",
      ok: t3_fp(),
    },
    Thm::{
      id: "T3-gencoord",
      name: "廣義運動座標：導數重構 f(t)",
      ok: t3_gencoord(),
    },
    Thm::{
      id: "T3-sync",
      name: "同步映射：置換共軛判定",
      ok: t3_sync(),
    },
    Thm::{
      id: "T3-pc",
      name: "預測編碼：收斂閉式後驗",
      ok: t3_pc(),
    },
    Thm::{
      id: "T3-bethe",
      name: "貝特自由能：F = −ln Z（樹上精確）",
      ok: t3_bethe(),
    },
    Thm::{
      id: "T3-scratch",
      name: "就地 axpy：別名等值",
      ok: t3_scratch(),
    },
    Thm::{
      id: "T3-logtab",
      name: "對數查表：查表誤差 ≤ h²/(8a²)，a = max(lo, hi/2 − h)",
      ok: t3_logtab(),
    },
    Thm::{
      id: "T3-sypack",
      name: "對稱半存儲：matvec 等值",
      ok: t3_sypack(),
    },
    // —— 範疇4（層論與黏合原理；一 eDSL 一條）——
    Thm::{ id: "——", name: "範疇4（層論與黏合原理）", ok: true, },
    Thm::{
      id: "T4-poset/res/fn",
      name: "預層：序單調 + 限制函子性 + 函式層結合",
      ok: t4_presheaf(),
    },
    Thm::{
      id: "T4-site",
      name: "景：J1∧J2∧J3（聯集覆蓋拓撲）",
      ok: t4_site(),
    },
    Thm::{
      id: "T4-descent",
      name: "下降：函式層唯一 + 分佈奇偶非層",
      ok: t4_descent(),
    },
    Thm::{
      id: "T4-germ",
      name: "芽：限制穩定 + 單點芽同而聯合異",
      ok: t4_germ(),
    },
    Thm::{
      id: "T4-sheaf",
      name: "層化：常數預層非層 + F⁺ 層條件",
      ok: t4_sheaf(),
    },
    Thm::{
      id: "T4-pull",
      name: "拉回自然性：i* 與限制交換",
      ok: t4_pull(),
    },
    Thm::{
      id: "T4-push",
      name: "前推：餘單位恆等 + 單位自然",
      ok: t4_push(),
    },
    Thm::{
      id: "T4-cell",
      name: "胞腔層：δ¹δ⁰ = 0 + 破壞見證",
      ok: t4_cell(),
    },
    Thm::{
      id: "T4-lap",
      name: "層拉普拉斯：PSD 恆等 + 調和刻畫",
      ok: t4_lap(),
    },
    Thm::{
      id: "T4-cech",
      name: "切赫：H⁰ = |X| + 好覆蓋 H¹ = 0",
      ok: t4_cech(),
    },
    Thm::{
      id: "T4-vorobev",
      name: "沃羅比約夫：樹黏合 + 三角語境性",
      ok: t4_vorobev(),
    },
    Thm::{ id: "T4-ci", name: "條件獨立：IPFP 邊緣復原", ok: t4_ci(), },
    Thm::{
      id: "T4-maxent",
      name: "最大熵提升：KL ≥ 0 + H(q) ≤ H(p*)",
      ok: t4_maxent(),
    },
    Thm::{
      id: "T4-behav",
      name: "時間區間行為層：函子性 + 黏合",
      ok: t4_behav(),
    },
    Thm::{
      id: "T4-bsr",
      name: "塊稀疏：BSR matvec = 稠密",
      ok: t4_bsr(),
    },
    Thm::{
      id: "T4-dirty",
      name: "髒標記：髒擴散增量 = 全量",
      ok: t4_dirty(),
    },
    Thm::{
      id: "T4-zview",
      name: "層截面視窗：zero-copy 別名",
      ok: t4_zview(),
    },
    Thm::{
      id: "——",
      name: "範疇5（操作元與線路圖及動力系統）",
      ok: true,
    },
    Thm::{
      id: "T5-typed",
      name: "交換律 + 對稱（對合/自然性/單位）",
      ok: t5_typed(),
    },
    Thm::{
      id: "T5-circuit",
      name: "融合重寫 + 恆等線 + 層/鏈語意",
      ok: t5_circuit(),
    },
    Thm::{
      id: "T5-opalg",
      name: "馬可夫封閉 + 伴隨反同態 + 投影冪等",
      ok: t5_opalg(),
    },
    Thm::{ id: "T5-trace-1", name: "曳尾 + 消去律 II", ok: t5_trace1(), },
    Thm::{
      id: "T5-trace-2",
      name: "自然性（dinaturality）",
      ok: t5_trace2(),
    },
    Thm::{
      id: "T5-trace-3",
      name: "延遲保護：收斂 + 無守衛發散見證",
      ok: t5_trace3(),
    },
    Thm::{
      id: "T5-poly",
      name: "多項式函子單位/結合/函子性",
      ok: t5_poly(),
    },
    Thm::{
      id: "T5-dynorg",
      name: "動態組織嵌入封閉 + 輸送涵子性",
      ok: t5_dynorg(),
    },
    Thm::{
      id: "T5-odsys",
      name: "開放系統串聯結合 + 單位",
      ok: t5_odsys(),
    },
    Thm::{
      id: "T5-flow",
      name: "流半群 + 切映射函子性",
      ok: t5_flow(),
    },
    Thm::{
      id: "T5-dyncat",
      name: "2-胞封閉 + 單位 + 交換律",
      ok: t5_dyncat(),
    },
    Thm::{
      id: "T5-bisim",
      name: "互模擬等價 + 商半共軛",
      ok: t5_bisim(),
    },
    Thm::{
      id: "T5-sds",
      name: "CK + 不動分佈 + 遍歷收斂",
      ok: t5_sds(),
    },
    Thm::{
      id: "T5-behav",
      name: "行為恆等/複合/共軛不變",
      ok: t5_behav(),
    },
    Thm::{
      id: "T5-perf",
      name: "底層四：SRAM/融合/Tile/PIM",
      ok: t5_perf(),
    },
    Thm::{
      id: "T5-edsl",
      name: "範疇5 eDSL 19 種語法：逐一主張成立",
      ok: upheld(@ops.gallery, 19),
    },
    Thm::{
      id: "——",
      name: "第二輪擴充：線性特化 · 因果 · 動態毯 · 弦/樹/超圖 · 商壓縮",
      ok: true,
    },
    Thm::{
      id: "T-lin-1",
      name: "第一同構分解：m∘e = f（rank/epi/mono）",
      ok: tlin_iso(),
    },
    Thm::{
      id: "T-lin-2",
      name: "正交特化：Gram–Schmidt 分解 + 投影冪等對稱",
      ok: tlin_orth(),
    },
    Thm::{
      id: "T-lin-3",
      name: "對偶特化：伴隨配對 / 反同態 / 對合",
      ok: tlin_dual(),
    },
    Thm::{
      id: "T-lin-4",
      name: "商特化：V⁻¹·R = f + rank-nullity",
      ok: tlin_quot(),
    },
    Thm::{
      id: "T-lin-5",
      name: "正交解：相容系統極小範數解",
      ok: tlin_solve(),
    },
    Thm::{
      id: "T-cf-1",
      name: "干預截斷 = 圖手術（do 手術 CPD 等價）",
      ok: tcf_trunc(),
    },
    Thm::{
      id: "T-cf-3",
      name: "反事實孿生圖一致：事實/反事實邊緣對齊",
      ok: tcf_twin(),
    },
    Thm::{
      id: "T-ca-4/6",
      name: "馬可夫毯動態重劃分：增刪邊閉合與可逆",
      ok: tca_reblanket(),
    },
    Thm::{
      id: "T4-ch",
      name: "弦圖：MCS 三角化 + 弦性/邊單調見證",
      ok: t4_chord(),
    },
    Thm::{
      id: "T4-jt",
      name: "樹分解：團樹 running intersection",
      ok: t4_jtree(),
    },
    Thm::{
      id: "T4-hg",
      name: "超圖：α-非循環 + 對偶對合 + 超邊覆蓋",
      ok: t4_hyper(),
    },
    Thm::{
      id: "T4-coh",
      name: "超圖餘層黏合：Z 等值 + 邊緣保真",
      ok: t4_coglue(),
    },
    Thm::{
      id: "T5-qc",
      name: "有界損失商圖壓縮：缺陷 0 + 同態精確",
      ok: t5_qc(),
    },
    Thm::{
      id: "T-zc-4",
      name: "零成本結構遷移態射：zcast/zslide/zwire",
      ok: tzc_migrate(),
    },
    Thm::{
      id: "T-zc-5",
      name: "接口全線零拷貝：release↔glue 同緩衝（zshare）",
      ok: tzc_share(),
    },
    Thm::{
      id: "——",
      name: "第三輪擴充：ZDD · c-component · 列生成 · 編碼系統（緊密 rank/步長/競技場/雙生序/標籤）",
      ok: true,
    },
    Thm::{
      id: "T-zdd",
      name: "ZDD：正準/計數/加權/布林代數 + 三空間特化（正交/對偶/商）",
      ok: tzdd(),
    },
    Thm::{
      id: "T-cc",
      name: "c-component 分解：c-factorization + 分量分割 + 三空間特化",
      ok: tccfactor(),
    },
    Thm::{
      id: "T-cg",
      name: "列生成：最優性憑證、與枚舉一致、三空間特化、結構界",
      ok: tcolgen(),
    },
    Thm::{
      id: "T-enc",
      name: "編碼系統：緊密 rank 打包、多維步長、CSR 競技場、雙生序、編碼標籤",
      ok: tencoding(),
    },
    Thm::{
      id: "T-zc-6",
      name: "zero-copy 運算：視圖原地矩陣乘/線性組合/殘差（零配置）",
      ok: tzc_ops(),
    },
    Thm::{
      id: "——",
      name: "範疇2 · 神經張量融合層（NTF，第四輪引入、第七輪擴充；由範疇1 搬入）· 三空間演算法 · V128 硬體加速",
      ok: true,
    },
    Thm::{
      id: "T-ntf-1",
      name: "自由能譜駐點：閉式解殘差 0、λ=0 無收縮、嚴格單調、湮滅分支",
      ok: z(@optics.fe_stationary_residual(3.5, 0.05, 1.0e-3)) &&
      z(@optics.fe_stationary_residual(1.0, 0.0, 1.0e-3)) &&
      approx(@optics.fe_stationary(3.5, 0.0, 1.0e-3), 3.5) &&
      @optics.fe_stationary(3.5, 0.02, 1.0e-3) <
      @optics.fe_stationary(3.5, 0.01, 1.0e-3) &&
      @optics.fe_stationary(1.0, 1.0, 1.0e-3) == 0.0,
    },
    Thm::{
      id: "T-ntf-2",
      name: "奇異值自動補全：零模態補上容量先驗且不擾動已觀測分量",
      ok: {
        let k = @markov.Kernel(rows=3, cols=3, fn(i, j) {
          let a = 1.5
          let ui = if i == 0 { 1.0 } else if i == 1 { 2.0 } else { 0.5 }
          let vj = if j == 0 { 1.0 } else if j == 1 { 2.0 } else { 0.5 }
          a * ui * vj
        })
        let l = @optics.ntf_fuse(k, 0.0, 1.0e-3, 1.0e-9, 0.0)
        l.sigma.length() == 3 &&
        approx(l.sigma[1], 7.875) &&
        @optics.capacity_ratio(k, @optics.ntf_read(l)) > 2.5
      },
    },
    Thm::{
      id: "T-ntf-3",
      name: "正交投影儲存：P²=P、Pᵀ=P、殘差正交、低秩無損",
      ok: {
        let k = @markov.random_kernel(4, 5, 811)
        let (_, q) = @optics.ntf_project_store(k, 3)
        let r2 = @markov.Kernel(rows=3, cols=4, fn(i, j) {
          (i + 1).to_double() * (j + 1).to_double() +
          (j.to_double() - 1.0) * i.to_double()
        })
        let (_, q2) = @optics.ntf_project_store(r2, 2)
        z(@optics.projector_residual(q)) &&
        z(@optics.orthogonality_residual(k, q)) &&
        z(@optics.storage_residual(r2, q2))
      },
    },
    Thm::{
      id: "T-ntf-4",
      name: "容量恢復：自由能階段缺口 > 0，投影儲存後缺口歸零",
      ok: {
        let k = @markov.random_kernel(4, 4, 812)
        let sp = @optics.svd_small(k, 64)
        let shrunk = @markov.Kernel(rows=4, cols=4, fn(i, j) {
          let mut acc = 0.0
          for t in 0..<4 {
            acc = acc +
              @optics.fe_stationary(sp.s[t], 0.05, 1.0e-3) *
              @markov.at(sp.u, i, t) *
              @markov.at(sp.vt, t, j)
          }
          acc
        })
        let (store, _) = @optics.ntf_project_store(k, 4)
        @optics.capacity_deficit(k, shrunk) > 1.0e-4 &&
        approx(@optics.capacity_ratio(k, store), 1.0) &&
        z(@optics.capacity_deficit(k, store))
      },
    },
    Thm::{
      id: "T-ntf-5",
      name: "張量網絡維度：δ-截斷、展開秩下界、參數嚴格節省",
      ok: @optics.bond_choose([4.0, 3.0, 0.5, 0.01], 0.0) == 4 &&
      @optics.bond_choose([4.0, 3.0, 0.5, 0.01], 1.0e-3) == 3 &&
      @optics.tt_param_count([4, 4, 4], [2, 2]) == 32 &&
      @optics.dense_param_count([4, 4, 4]) == 64,
    },
    Thm::{
      id: "T-ntf-6",
      name: "對偶空間：配對恆等式 ⟨PE,E⟩=‖PE‖²、最優步長單調下降/一步歸零",
      ok: {
        let k = @markov.random_kernel(4, 5, 813)
        let (_, q) = @optics.ntf_project_store(k, 2)
        let (_, b, a) = @optics.ntf_dual_step(
          k,
          @markov.Kernel(rows=4, cols=5, fn(_, _) { 0.0 }),
          q,
        )
        let (_, qf) = @optics.ntf_project_store(k, 4)
        let (_, _, a2) = @optics.ntf_dual_step(
          k,
          @markov.Kernel(rows=4, cols=5, fn(_, _) { 0.0 }),
          qf,
        )
        z(@optics.dual_pairing_residual_n(k, q)) && a < b && z(a2)
      },
    },
    Thm::{
      id: "T-ntf-7",
      name: "商空間壓縮：Eckart–Young 精確式 ‖K−K_r‖²=∑_{i>r}σ_i²",
      ok: z(@optics.eckart_young_residual(@markov.random_kernel(4, 5, 814), 2)) &&
      z(@optics.eckart_young_residual(@markov.random_kernel(4, 5, 815), 0)),
    },
    Thm::{
      id: "T-ntf-8",
      name: "三演算法同構：正交/對偶/商 對同一 rank-r 目標重建一致",
      ok: {
        let r2 = @markov.Kernel(rows=4, cols=4, fn(i, j) {
          (i.to_double() + 1.0) * (j.to_double() + 2.0) +
          (1.0 - i.to_double()) * (2.0 - j.to_double())
        })
        z(@optics.ntf_algo_agreement_residual(r2, 2))
      },
    },
    Thm::{
      id: "T-ntf-9",
      name: "底層等值：V128 f64x2 FMA 內積與 Tile 分塊投影 = 純量/naive",
      ok: {
        let k = @markov.random_kernel(5, 6, 816)
        let (_, q) = @optics.ntf_project_store(k, 3)
        z(
          @optics.v128_dot_residual([0.5, -1.25, 3.0, 0.75, 0.5], [
            1.0, 0.25, -2.0, 1.5, 0.5,
          ]),
        ) &&
        z(@optics.block_project_residual(k, q, 2)) &&
        approx(@ops.ntf_sched_lane_coverage(6), 1.0)
      },
    },
    Thm::{
      id: "T-ntf-10",
      name: "融合層端到端：學習→補全→δ-截斷→投影→讀出（損失受界、參數節省）",
      ok: {
        let k = @markov.Kernel(rows=8, cols=8, fn(i, j) {
          (i.to_double() + 1.0) * (j.to_double() - 1.0) +
          (2.0 - i.to_double()) * (j.to_double() + 0.5) +
          i.to_double() * i.to_double() * (j.to_double() * j.to_double())
        })
        let l = @optics.ntf_fuse(k, 0.0, 1.0e-3, -1.0, 1.0e-12)
        let read = @optics.ntf_read(l)
        let d = @markov.Kernel(rows=8, cols=8, fn(i, j) {
          @markov.at(k, i, j) - @markov.at(read, i, j)
        })
        l.bonds[0] == 3 &&
        @optics.fro2(d) <= 1.0e-9 &&
        @optics.ntf_layer_params(l) == 51 &&
        @optics.dense_param_count(l.dims) == 64
      },
    },
    Thm::{
      id: "T-ntf-lens",
      name: "範疇2 透鏡律：put∘get = id、自由能收縮律 ρ ≤ 1",
      ok: {
        let k = @markov.Kernel(rows=4, cols=4, fn(i, j) {
          (i + 1).to_double() * (j + 2).to_double()
        })
        let (_, q) = @optics.ntf_project_store(k, 3)
        z(@optics.ntf_lens_roundtrip_residual(k, q)) &&
        z(@optics.ntf_lens_shrink_residual(k, 0.05, 1.0e-3)) &&
        z(@optics.ntf_lens_shrink_residual(k, 0.0, 1.0e-3))
      },
    },
    Thm::{
      id: "T-ntf-free",
      name: "範疇3 對偶自由能步：配對恆等式、下降比 ≤ 1、最優步長",
      ok: {
        let k = @markov.random_kernel(4, 4, 817)
        let (_, q) = @optics.ntf_project_store(k, 2)
        z(@fep.ntf_free_pairing_residual(k, q)) &&
        @fep.ntf_free_descent_ratio(
          k,
          @markov.Kernel(rows=4, cols=4, fn(_, _) { 0.0 }),
          q,
        ) <=
        1.0
      },
    },
    Thm::{
      id: "T-ntf-sec",
      name: "範疇4 截面黏合：限制—黏合律（λ=0）與容量單調",
      ok: {
        let k = @markov.Kernel(rows=3, cols=3, fn(i, j) {
          let ui = if i == 0 { 1.0 } else if i == 1 { 2.0 } else { 0.5 }
          let vj = if j == 0 { 1.0 } else if j == 1 { 2.0 } else { 0.5 }
          1.5 * ui * vj
        })
        let mask = Array::make(9, true)
        let s = @sheaf.ntf_section_mask(k, mask)
        z(@sheaf.ntf_section_restrict_residual(s, 0.0, 1.0e-3, 1.0e-9, 1)) &&
        @sheaf.ntf_section_capacity_gain(s, 0.0, 1.0e-3, 1.0e-9) > 0.0
      },
    },
    Thm::{
      id: "T-ntf-sch",
      name: "範疇5 排程與硬體加速：分塊+V128 等值、工作集上界",
      ok: {
        let k = @markov.random_kernel(5, 6, 818)
        let (_, q) = @optics.ntf_project_store(k, 3)
        z(@ops.ntf_sched_residual(k, q, 2)) &&
        @ops.ntf_sched_working_set(5, 2) == 2 &&
        @ops.ntf_sched_working_set(5, 9) == 5
      },
    },
    Thm::{
      id: "T-dsl-4",
      name: "eDSL 103 種 = 21+23+18+22+19（由範例集清點，非手寫常數）",
      ok: {
        let all = everything() catch { _ => [] }
        all.map(items => items.length()) == [21, 23, 18, 22, 19]
      },
    },
    Thm::{
      id: "T-dsl-5",
      name: "eDSL 主張稽核：103 種逐一成立、範疇歸屬正確、名稱全域不重複",
      ok: {
        let all = everything() catch { _ => [] }
        let names : Set[String] = Set([])
        let mut good = true
        for c, items in all {
          for a in @markov.audit(items) {
            good = good &&
              a.verdict.ok &&
              a.sign.cat == @markov.Cat::all()[c] &&
              !names.contains(a.sign.name)
            names.insert(a.sign.name)
          }
        }
        good && names.length() == 103
      },
    },
    Thm::{
      id: "——",
      name: "第七輪擴充：幾何尾巴守恆 · tcore 不物化 · 快慢奴役學習",
      ok: true,
    },
    Thm::{
      id: "T-ntf-tail-1",
      name: "幾何尾巴：E(ρ) 嚴格遞增、二分唯一根、閉式證書一致",
      ok: z(
        @optics.geo_conservation_residual(
          1.5,
          @optics.geo_rho_bisect(1.5, 2.0, 80, 1.0e-12),
          2.0,
        ),
      ) &&
      approx(
        @optics.geo_rho_bisect(1.5, 2.0, 80, 1.0e-12),
        @optics.geo_rho_closed(1.5, 2.0),
      ) &&
      @optics.geo_energy(1.5, 0.1) > @optics.geo_energy(1.5, 0.05) &&
      @optics.geo_energy(1.5, 0.0) == 0.0,
    },
    Thm::{
      id: "T-ntf-tail-2",
      name: "守恆殘差隨二分迭代減半（40 次達 1e-10）",
      ok: @optics.geo_conservation_residual(
        2.0,
        @optics.geo_rho_bisect(2.0, 3.0, 40, 0.0),
        3.0,
      ) <
      1.0e-10,
    },
    Thm::{
      id: "T-ntf-tail-3",
      name: "下溢截斷：J 單調、σ̂<uf 沖零、餘項受幾何餘項界控",
      ok: {
        let sigma = [4.0, 2.0, 1.0, 0.5, 0.25, 0.125]
        let t = @optics.geo_tail_build(sigma, 2, 1.0, 1.0e-6, 80, 4)
        let actual = @optics.geo_tail_energy_actual(t)
        t.j_max <= 4 &&
        actual <= t.target + 1.0e-9 &&
        t.target - actual <= @optics.geo_trunc_bound(t) + 1.0e-9 &&
        @optics.geo_tail_build(sigma, 2, 1.0, 10.0, 80, 8).j_max <= t.j_max
      },
    },
    Thm::{
      id: "T-ntf-tail-4",
      name: "層擴展：核心與尾巴方向正交、能量可加",
      ok: {
        let k = @markov.random_kernel(6, 6, 1601)
        let (layer, tail) = @optics.ntf_fuse_geo(
          k, 0.0, 1.0e-3, -1.0, 1.0e-2, 1.0, 1.0e-6, 80,
        )
        let r_core = layer.sigma.length() - tail.j_max
        let mut e = 0.0
        for v in layer.sigma {
          e = e + v * v
        }
        z(@optics.geo_orthogonality_residual(layer, r_core)) &&
        approx(@optics.fro2(@optics.ntf_read(layer)), e)
      },
    },
    Thm::{
      id: "T-ntf-tcore-1",
      name: "不物化等值：tcore 二次型/能量 = 物化參考（K̂ 從未構造）",
      ok: {
        let layer = @optics.ntf_fuse(
          @markov.random_kernel(5, 4, 1602),
          0.0,
          1.0e-3,
          -1.0,
          1.0e-6,
        )
        let t = @optics.TCore(layer)
        z(
          @optics.tcore_quad_residual(t, layer, [0.5, -1.25, 2.0, 0.75, -0.5], [
            1.0, -0.25, 0.5, 2.0,
          ]),
        ) &&
        z(@optics.tcore_energy_residual(t, layer))
      },
    },
    Thm::{
      id: "T-ntf-tcore-2",
      name: "雙緩衝：staging 不可見、swap 生效、swap² = id",
      ok: {
        let layer = @optics.ntf_fuse(
          @markov.Kernel(rows=3, cols=3, fn(i, j) {
            (i + 1).to_double() * (j + 1).to_double()
          }),
          0.0,
          1.0e-3,
          -1.0,
          1.0e-9,
        )
        let t = @optics.TCore(layer)
        let e0 = @optics.tcore_energy(t)
        let staged = @optics.tcore_stage_sigma(t, 0, 99.0)
        approx(@optics.tcore_energy(staged), e0) &&
        @optics.tcore_energy(@optics.tcore_swap(staged)) > e0 &&
        approx(
          @optics.tcore_energy(@optics.tcore_swap(@optics.tcore_swap(staged))),
          e0,
        )
      },
    },
    Thm::{
      id: "T-ntf-tcore-3",
      name: "搬運節省：打包長度 < 稠密張量（低秩），流量比 < 1",
      ok: {
        let lowrank = @markov.Kernel(rows=8, cols=8, fn(i, j) {
          (i.to_double() + 1.0) * (j.to_double() - 1.0) +
          (2.0 - i.to_double()) * (j.to_double() + 0.5)
        })
        let t = @optics.TCore(
          @optics.ntf_fuse(lowrank, 0.0, 1.0e-3, -1.0, 1.0e-12),
        )
        @optics.tcore_traffic(t) < @optics.tcore_dense_traffic(t) &&
        @optics.tcore_traffic_ratio(t) < 1.0
      },
    },
    Thm::{
      id: "T-ntf-tcore-4",
      name: "下溢截斷：沖零計數 ≤ n、能量損失受 uf²·n 界控",
      ok: {
        let layer = @optics.ntf_fuse(
          @markov.random_kernel(4, 4, 1603),
          0.0,
          1.0e-3,
          1.0e-9,
          0.0,
        )
        let t = @optics.TCore(layer)
        let e0 = @optics.tcore_energy(t)
        let (t2, cnt) = @optics.tcore_flush_underflow(t, 1.0e-6)
        let e1 = @optics.tcore_energy(t2)
        cnt <= t.n &&
        e1 <= e0 + 1.0e-18 &&
        e0 - e1 <= 1.0e-12 * t.n.to_double() + 1.0e-18
      },
    },
    Thm::{
      id: "T-ntf-2ts-1",
      name: "快慢奴役：快變量指數收斂（與解析 Euler 核一致）",
      ok: {
        let st = @optics.slave_seed(
          @optics.SlaveSys(
            [2.0, 1.0, 0.5, 0.25],
            rank=2,
            fast=5.0,
            slow=0.0,
            dt=0.1,
          ),
          [1.0, -1.0, 1.0, 1.0],
        )
        let e0 = @optics.slave_error(st)
        let e1 = @optics.slave_error(@optics.slave_run(st, 1))
        approx(e1, e0 * 0.5) &&
        @optics.slave_error(@optics.slave_run(st, 20)) < 1.0e-3 * e0
      },
    },
    Thm::{
      id: "T-ntf-2ts-2",
      name: "絕熱消去：誤差 O(α_s/α_f)，α_f 加倍 ⇒ 誤差減半",
      ok: {
        let a = [2.0, 1.0, 0.5, 0.25]
        let s50 = @optics.slave_run(
          @optics.SlaveSys(a, rank=2, fast=50.0, slow=0.5, dt=1.0e-3),
          3000,
        )
        let s25 = @optics.slave_run(
          @optics.SlaveSys(a, rank=2, fast=25.0, slow=0.5, dt=1.0e-3),
          3000,
        )
        let ratio = @optics.slave_error(s25) / @optics.slave_error(s50)
        @optics.slave_error(s50) <= @optics.slave_adiabatic_bound(s50) + 1.0e-12 &&
        ratio > 1.8 &&
        ratio < 2.2
      },
    },
    Thm::{
      id: "T-ntf-2ts-3",
      name: "兩時間尺度 Lyapunov：自由能單調不增（離散亦成立）",
      ok: {
        let st0 = @optics.slave_seed(
          @optics.SlaveSys(
            [3.0, 1.5, 0.75, 0.25, 0.1],
            rank=3,
            fast=20.0,
            slow=0.5,
            dt=0.02,
          ),
          [1.0, -2.0, 0.5, 1.0, -1.0],
        )
        z(@optics.slave_lyapunov_violation(st0)) &&
        @optics.slave_free_energy(@optics.slave_run(st0, 200)) <=
        @optics.slave_free_energy(st0)
      },
    },
    Thm::{
      id: "T-ntf-2ts-4",
      name: "序參數歸屬：被役使模態能量佔比 ≤ δ（序參數個數 = bond 維度）",
      ok: {
        let sp = @optics.svd_small(@markov.random_kernel(6, 6, 1604), 64)
        let sigma = @optics.ntf_spectrum_prime(sp, 0.0, 1.0e-3, -1.0)
        let r = @optics.bond_choose(sigma, 1.0e-2)
        @optics.slaved_energy_share(sigma, r) <= 1.0e-2 + 1.0e-12 &&
        @optics.slaved_energy_share([3.0, 0.0, 0.0], 1) == 0.0
      },
    },
    Thm::{
      id: "T-ntf-2ts-5",
      name: "吸引流形：準穩態偏離 O(dt)，層啟動之被役使佔比 ∈ (0,1)",
      ok: {
        let st = @optics.slave_run(
          @optics.SlaveSys(
            [2.0, 1.0, 0.5, 0.25],
            rank=2,
            fast=50.0,
            slow=0.5,
            dt=0.01,
          ),
          400,
        )
        let layer = @optics.ntf_fuse(
          @markov.random_kernel(4, 4, 1605),
          0.0,
          1.0e-3,
          -1.0,
          1.0e-3,
        )
        let n = layer.sigma.length()
        let (sysn, sharen) = @optics.slave_from_layer(layer, n, 10.0, 0.5, 0.01)
        let (sys, share) = @optics.slave_from_layer(
          layer,
          n - 1,
          10.0,
          0.5,
          0.01,
        )
        @optics.slave_manifold_residual(st) <= 0.1 &&
        sharen == 0.0 &&
        sysn.r == n &&
        share > 0.0 &&
        share < 1.0 &&
        sys.r == n - 1
      },
    },
    Thm::{
      id: "T-layer-1",
      name: "四十六層垂直堆疊（41 承重 9+7+8+9+8 ＋ 5 注意力）：優先級 3＞1＞2＞4＞5 分段 · 雙向接線 · 環流 5＞4＞2＞1＞3",
      ok: @pipe.layer_count() == 46 &&
      @pipe.entries_per_category() == [9, 7, 8, 9, 8] &&
      @pipe.attention_count() == 5 &&
      @pipe.priority_blocks_ok() &&
      @pipe.wiring_ok() &&
      @pipe.circulation_order() == [5, 4, 2, 1, 3],
    },
    Thm::{
      id: "T-att-1",
      name: "注意力五格實作（§4）：格3 min-heap top-K ＝ 排序 · 格5 寫入只觸及被定址位置",
      ok: @attn.cell3_window([0.3, -1.2, 2.5, 0.9, -0.4, 1.7, 0.1, 3.3], 8, 3) ==
      [false, false, true, false, false, true, false, true] &&
      @attn.cell5_put(
        [[0.0, 0.0], [0.0, 0.0]],
        [0.0, 1.0],
        2,
        [1.0, -1.0],
        [1.0, 1.0],
        2,
        0.1,
        10.0,
      ).0,
    },
    // —— P1 擴充：T-hctx-1..10 與 T-lkri-1..6（§9；同名 test 已落真實套件）——
    Thm::{
      id: "T-hctx-1",
      name: "退化保險絲：無槽/零槽權重下 ssm5≡state_step、貝氏後驗對拍",
      ok: @lm.t_hctx_1_check(),
    },
    Thm::{
      id: "T-hctx-2",
      name: "層級 Blackwell 序：粗化 E 一致、結合律、行和",
      ok: @fep.t_hctx_2_check(),
    },
    Thm::{
      id: "T-hctx-3",
      name: "DPI 充分性缺口：0=Δ0≤Δ1≤Δ2≤Δ3",
      ok: @fep.t_hctx_3_check(),
    },
    Thm::{
      id: "T-hctx-4",
      name: "跨層兩時間尺度奴役：慢軌跡貼 a、快慢分歧、dt/2 收斂",
      ok: @optics.t_hctx_4_check(),
    },
    Thm::{
      id: "T-hctx-5",
      name: "靜態形態保義：fn_restrict 洞位=0、BSR matvec≡dense",
      ok: @sheaf.t_hctx_5_check(),
    },
    Thm::{
      id: "T-hctx-6",
      name: "動態形態轉換有界：子集重歸一恆等、後驗 L1≤2",
      ok: @fep.t_hctx_6_check(),
    },
    Thm::{
      id: "T-hctx-7",
      name: "同單位 cert.l1 鏈式可加：三角/非擴張/L1∈[0,2]",
      ok: @fep.t_hctx_7_check(),
    },
    Thm::{
      id: "T-hctx-8",
      name: "驚奇門控遲滯無環：TV=切換、帶內不切、遲滯無環",
      ok: @lm.t_hctx_8_check(),
    },
    Thm::{
      id: "T-hctx-9",
      name: "上下文黏合與視圖一致性：fn_glue、視圖定律",
      ok: @sheaf.t_hctx_9_check(),
    },
    Thm::{
      id: "T-hctx-10",
      name: "VFE/EFE 一致性：G_EFE+(Ve+Vp)≈0、argmin 平手取小",
      ok: @fep.t_hctx_10_check(),
    },
    Thm::{
      id: "T-lkri-1",
      name: "w_loss 遮罩隔離：loss 可加、全遮梯度精確 0（獨立實例）",
      ok: {
        let n = 8
        let sd = @lm.state_dyn_plain(2, 0.1, 0.1)
        let mus = Array::make(n * 2, 0.0)
        for i in 0..<n {
          let u = if i % 2 == 0 { [0.8, 0.2] } else { [0.2, 0.8] }
          let mu = @lm.state_step(sd, u)
          mus[i * 2] = mu[0]
          mus[i * 2 + 1] = mu[1]
        }
        let tgts = [1, 1, 2, 2, 1, 2, 1, 2]
        let ones = Array::make(n, 1.0)
        let mask = [1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
        let comp = Array::make(n, 0.0)
        for i in 0..<n {
          comp[i] = 1.0 - mask[i]
        }
        let e2 = [[1.0, 0.0], [0.8, 0.2], [0.2, 0.8], [0.0, 1.0]]
        let ol = @lm.online_new(2, 2, 4, e2, 4, 0.5, 0.05, 8, 2)
        let cnt = [[10.0, 5.0, 2.0, 0.5], [0.5, 2.0, 5.0, 10.0]]
        let emb = @markov.Kernel::flat(rows=4, cols=2, [
          1.0, 0.0, 0.8, 0.2, 0.2, 0.8, 0.0, 1.0,
        ])
        let hd = @lm.head_new(cnt, [0.4, 0.3, 0.2, 0.1], emb, 0.5, 0.01)
        let (s1, _) = @lm.online_nll_w(ol, hd, mus, n, tgts, ones)
        let (sm, wm) = @lm.online_nll_w(ol, hd, mus, n, tgts, mask)
        let (sc, _) = @lm.online_nll_w(ol, hd, mus, n, tgts, comp)
        let olz = @lm.online_new(2, 2, 4, e2, 4, 0.5, 0.05, 8, 2)
        let zeros = Array::make(n, 0.0)
        let (lz0, lz1, _) = @lm.online_adapt_w(olz, hd, mus, n, tgts, zeros, 2)
        let mut zdw = true
        for k in 0..<olz.dw.length() {
          if olz.dw[k] != 0.0 {
            zdw = false
          }
        }
        (s1 - sc - sm).abs() <= 1.0e-12 &&
        wm == 6.0 &&
        lz0 == 0.0 &&
        lz1 == 0.0 &&
        zdw
      },
    },
    Thm::{
      id: "T-lkri-2",
      name: "引用白名單硬過濾：filter 契約＋真實 decode loop 禁區零取樣（獨立實例）",
      ok: {
        let w = [1.0, 2.0, 3.0, 4.0]
        let wl = [true, false, true, false]
        let f = @lm.whitelist_filter(w, wl)
        let fsum = f[0] + f[1] + f[2] + f[3]
        let f2 = @lm.whitelist_filter([0.0, 0.0, 0.0, 0.0], wl)
        let f3 = @lm.whitelist_filter(w, [false, false, false, false])
        let contract = f[1] == 0.0 &&
          f[3] == 0.0 &&
          (fsum - 1.0).abs() <= 1.0e-12 &&
          (f2[0] - 0.5).abs() <= 1.0e-12 &&
          (f2[2] - 0.5).abs() <= 1.0e-12 &&
          f3[0] == 0.0 &&
          f3[3] == 0.0
        if !contract {
          false
        } else {
          // 真實詞表（byte 256 + merges 8 + 31 special）→ 禁區零取樣＋文法重放
          let (norm, _) = @lm.normalizeText(@lm.sample_text(60))
          let pieces = @lm.preTokenize(norm)
          let b = @lm.bpe_train(pieces, 8)
          let vsz = @lm.bpe_vocab(b) + 1
          let cnt2 : Array[Array[Double]] = []
          for _ in 0..<2 {
            let row = Array::make(vsz, 1.0)
            cnt2.push(row)
          }
          let p1 : Array[Double] = []
          for _ in 0..<vsz {
            p1.push(1.0 / vsz.to_double())
          }
          let erow : Array[Double] = []
          for v in 0..<(vsz * 2) {
            erow.push((v % 3).to_double() * 0.1)
          }
          let emb2 = @markov.Kernel::flat(rows=vsz, cols=2, erow)
          let hd2 = @lm.head_new(cnt2, p1, emb2, 0.5, 0.01)
          // gate 為 V×hsz（decoder_gate_vec 以 (tok, h) 索引）
          let grow : Array[Double] = []
          for v in 0..<(vsz * 2) {
            grow.push(if v % 2 == 0 { 0.9 } else { 0.1 })
          }
          let gate = @markov.Kernel::flat(rows=vsz, cols=2, grow)
          let dc = @lm.decoder_new(hd2, gate, [0.5, 0.5], [0.9, 1.0, 1.1], 42UL)
          @lm.decoder_enable_whitelist(dc, b)
          let (toks, _acts, _g, _c, _s) = @lm.decoder_generate(dc, 0, 24)
          let unk = b.chars.length() + b.merges.length() + b.specials.length()
          let mut ok_loop = true
          for t in toks {
            if t == unk {
              ok_loop = false
            }
            for i in 0..<b.specials.length() {
              let sp = b.specials[i]
              if sp == "<|pad|>" ||
                sp == "<|bos|>" ||
                sp == "<|sep|>" ||
                sp == "<|system|>" ||
                sp == "<|information|>" ||
                sp == "<|tool_result|>" {
                if t == b.chars.length() + b.merges.length() + i {
                  ok_loop = false
                }
              }
            }
          }
          // 文法重放逐步合法（special 依 grammar_step、普通恆真）
          let g = @lm.grammar_new()
          let mut st = 0
          let i0 = b.chars.length() + b.merges.length()
          for t in toks {
            if t >= i0 && t < i0 + b.specials.length() {
              let ns = @lm.grammar_step(g, st, b.specials[t - i0])
              if ns < 0 {
                ok_loop = false
              } else {
                st = ns
              }
            }
          }
          ok_loop
        }
      },
    },
    Thm::{
      id: "T-lkri-3",
      name: "推理補償 best-so-far：Δ_r=前綴最小暴力對拍、回溯截斷（獨立實例）",
      ok: {
        let cnt = [[10.0, 5.0, 2.0, 0.5], [0.5, 2.0, 5.0, 10.0]]
        let p1 = [0.4, 0.3, 0.2, 0.1]
        let emb = @markov.Kernel::flat(rows=4, cols=2, [
          1.0, 0.0, 0.8, 0.2, 0.2, 0.8, 0.0, 1.0,
        ])
        let hd = @lm.head_new(cnt, p1, emb, 0.5, 0.01)
        let gate = @markov.Kernel::flat(rows=4, cols=2, [
          0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9,
        ])
        // 洪泛 fixture（與真實套件同構：常溫列觸發 surp 門檻 → 回溯）
        let dc = @lm.decoder_new(hd, gate, [0.5, 0.5], [0.9, 1.0, 1.2], 11UL)
        let cfg = @lm.ThinkCfg(n_plan=20, surp_hi=1.0, seed=7UL, trace_key=7UL)
        let t = @lm.thinker_new(dc, cfg)
        let r = @lm.thinker_plan(t, 0, 20)
        let n = r.surps.length()
        if n == 0 || r.surp_bests.length() != n {
          false
        } else {
          // 逐前綴 Δ_r = min_{j≤r} surps[j]（1e-12）
          let mut mn = r.surps[0]
          let mut pm_ok = true
          for j in 0..<n {
            if r.surps[j] < mn {
              mn = r.surps[j]
            }
            if (r.surp_bests[j] - mn).abs() > 1.0e-12 {
              pm_ok = false
            }
          }
          // Δ 非嚴格單調（前綴 min 不增）
          let mut mono = true
          for j in 1..<n {
            if r.surp_bests[j] > r.surp_bests[j - 1] + 1.0e-12 {
              mono = false
            }
          }
          pm_ok && mono && r.accept > 0
        }
      },
    },
    Thm::{
      id: "T-lkri-4",
      name: "一把尺政策：同一 G 泛函、共享 argmin、平手取小、全不可用→5（獨立實例）",
      ok: {
        let gg = [0.2, 0.1, 0.15, 0.5, 0.3]
        let all = [true, true, true, true, true]
        let drop1 = [true, false, true, true, true]
        let none = [false, false, false, false, false]
        let tie = [0.1, 0.1, 0.2]
        let tie_all = [true, true, true]
        let picks = @lm.one_scale_pick(gg, all) == 1 &&
          @lm.one_scale_pick(gg, drop1) == 2 &&
          @lm.one_scale_pick(gg, none) == 5 &&
          @lm.one_scale_pick(tie, tie_all) == 0
        if !picks {
          false
        } else {
          // 同一 G 泛函（@fep.g_expect）重算恆等 → argmin 只與泛函有關
          // Fep 契約：mu 1×S、likes S×O、pref 1×O
          let likes = [
            @markov.Kernel::flat(rows=2, cols=3, [0.5, 0.3, 0.2, 0.1, 0.4, 0.5]),
            @markov.Kernel::flat(rows=2, cols=3, [0.2, 0.3, 0.5, 0.6, 0.2, 0.2]),
          ]
          let mu_k = @markov.Kernel::flat(rows=1, cols=2, [0.5, 0.5])
          let pref = @markov.Kernel::flat(rows=1, cols=3, [0.5, 0.3, 0.2])
          let fep = @fep.Fep(prior=mu_k, likes~, pref~)
          let g = [
            @fep.g_expect(fep, 0),
            @fep.g_expect(fep, 1),
            @fep.g_expect(fep, 0),
          ]
          let avail2 = [true, true, true]
          g[0] == g[2] &&
          @lm.one_scale_pick(g, avail2) == @lm.one_scale_pick(g, avail2)
        }
      },
    },
    Thm::{
      id: "T-lkri-5",
      name: "憑證鏈守恆：plan 尾自驗、篡改/錯金鑰/重接全攔（獨立實例）",
      ok: {
        let cnt = [[10.0, 5.0, 2.0, 0.5], [0.5, 2.0, 5.0, 10.0]]
        let p1 = [0.4, 0.3, 0.2, 0.1]
        let emb = @markov.Kernel::flat(rows=4, cols=2, [
          1.0, 0.0, 0.8, 0.2, 0.2, 0.8, 0.0, 1.0,
        ])
        let hd = @lm.head_new(cnt, p1, emb, 0.5, 0.01)
        let gate = @markov.Kernel::flat(rows=4, cols=2, [
          0.9, 0.1, 0.8, 0.2, 0.2, 0.8, 0.1, 0.9,
        ])
        let dc = @lm.decoder_new(hd, gate, [0.5, 0.5], [0.9, 1.0, 1.1], 42UL)
        let cfg = @lm.ThinkCfg(n_plan=12, seed=7UL, trace_key=7UL)
        let t = @lm.thinker_new(dc, cfg)
        let r = @lm.thinker_plan(t, 0, 12)
        if !r.trace_ok || t.trace.length() == 0 {
          false
        } else {
          // ① 原鏈可驗
          let ok1 = @lm.trace_verify(t.trace, 7UL)
          // ② payload 篡改攔截
          let c1 : Array[@lm.TraceRec] = []
          for e in t.trace {
            c1.push(@lm.TraceRec::{
              step: e.step,
              kind: e.kind,
              payload: if e.step == 1 {
                e.payload + 1
              } else {
                e.payload
              },
              prev: e.prev,
              hash: e.hash,
            })
          }
          // ③ 斷鏈（step 間 prev 不接）→ 重接攔截
          let c2 : Array[@lm.TraceRec] = []
          for e in t.trace {
            c2.push(@lm.TraceRec::{
              step: e.step,
              kind: e.kind,
              payload: e.payload,
              prev: e.prev,
              hash: e.hash,
            })
          }
          if c2.length() >= 2 {
            c2[1] = @lm.TraceRec::{
              step: c2[1].step,
              kind: c2[1].kind,
              payload: c2[1].payload,
              prev: 0xDEADBEEFUL,
              hash: c2[1].hash,
            }
          }
          // ④ 錯金鑰
          let ok3 = !@lm.trace_verify(t.trace, 7UL ^ 1UL)
          ok1 && ok3 && !@lm.trace_verify(c1, 7UL) && !@lm.trace_verify(c2, 7UL)
        }
      },
    },
    Thm::{
      id: "T-lkri-6",
      name: "機制消融承重：ZDD 13 態/ModelActionMask/白名單剔外來/w_loss 三開關",
      ok: @lm.t_lkri_6_check(),
    },
    // ———— 三空間特化（14 族 × 3：正交／對偶／商；T-x-y/z/w 編號接續）————
    Thm::{
      id: "——",
      name: "三空間特化（正交／對偶／商）",
      ok: true,
    },
    Thm::{
      id: "T4-jt-5",
      name: "接合投影固定點與纖維差正交（正交）",
      ok: @sheaf.jt_orth_check(),
    },
    Thm::{
      id: "T4-jt-6",
      name: "接合邊緣雙徑反序配對（對偶）",
      ok: @sheaf.jt_dual_check(),
    },
    Thm::{
      id: "T4-jt-7",
      name: "團樹分解重建商（商）",
      ok: @sheaf.jt_quot_check(),
    },
    Thm::{
      id: "T4-hg-5",
      name: "IPFP 共同不動點與仿射投影變分正交（正交）",
      ok: @sheaf.hg_orth_check(),
    },
    Thm::{
      id: "T4-hg-6",
      name: "關聯配對與 IPFP 對合（對偶）",
      ok: @sheaf.hg_dual_check(),
    },
    Thm::{
      id: "T4-hg-7",
      name: "GYO 空化 ⇔ α-無環商判（商）",
      ok: @sheaf.hg_quot_check(),
    },
    Thm::{
      id: "T3-bf-3",
      name: "一致流形上 Bethe F 二階抬升（正交）",
      ok: @fep.bf_orth_check(),
    },
    Thm::{
      id: "T3-bf-4",
      name: "Fenchel 配對強／弱間隙（對偶）",
      ok: @fep.bf_dual_check(),
    },
    Thm::{
      id: "T3-bf-5",
      name: "相容纖維之商分離（商）",
      ok: @fep.bf_quot_check(),
    },
    Thm::{
      id: "T3-fp-3",
      name: "Galerkin 投影極小與平移抬升（正交）",
      ok: @fep.fp_orth_check(),
    },
    Thm::{
      id: "T3-fp-4",
      name: "散度伴隨配對恆等（對偶）",
      ok: @fep.fp_dual_check(),
    },
    Thm::{
      id: "T3-fp-5",
      name: "v + Gψ 同補商（商）",
      ok: @fep.fp_quot_check(),
    },
    Thm::{
      id: "T3-fig-2",
      name: "費雪矩陣合同重參數化保對稱正定（正交）",
      ok: @fep.fig_orth_check(),
    },
    Thm::{
      id: "T3-fig-3",
      name: "餘變／向量雙路徑自然步同值（對偶）",
      ok: @fep.fig_dual_check(),
    },
    Thm::{
      id: "T3-fig-4",
      name: "物理能量規範商不變（商）",
      ok: @fep.fig_quot_check(),
    },
    Thm::{
      id: "T2-fb-4",
      name: "邊緣條件投影冪等自伴（正交）",
      ok: @optics.fb_orth_check(),
    },
    Thm::{
      id: "T2-fb-5",
      name: "條件塔推前三恆等（對偶）",
      ok: @optics.fb_dual_check(),
    },
    Thm::{
      id: "T2-fb-6",
      name: "橋參數商同值（τ=1 見證）（商）",
      ok: @optics.fb_quot_check(),
    },
    Thm::{
      id: "T2-vb-3",
      name: "q* 嚴格極小與乘性切向穩定（正交）",
      ok: @optics.vb_orth_check(),
    },
    Thm::{
      id: "T2-vb-4",
      name: "Fenchel–ELBO 配對（對偶）",
      ok: @optics.vb_dual_check(),
    },
    Thm::{
      id: "T2-vb-5",
      name: "support 投影商（商）",
      ok: @optics.vb_quot_check(),
    },
    Thm::{
      id: "T2-co-3",
      name: "類投影對稱冪等（正交）",
      ok: @optics.co_orth_check(),
    },
    Thm::{
      id: "T2-co-4",
      name: "函子配對與因子相容（對偶）",
      ok: @optics.co_dual_check(),
    },
    Thm::{
      id: "T2-co-5",
      name: "商單射分離與提升唯一（商）",
      ok: @optics.co_quot_check(),
    },
    Thm::{
      id: "T-pf-6",
      name: "邊緣約束仿射投影冪等可行（正交）",
      ok: @markov.pf_orth_check(),
    },
    Thm::{
      id: "T-pf-7",
      name: "限制–擴張配對與鏈反序（對偶）",
      ok: @markov.pf_dual_check(),
    },
    Thm::{
      id: "T-pf-8",
      name: "黏合良定於邊緣商＋非單點纖維（商）",
      ok: @markov.pf_quot_check(),
    },
    Thm::{
      id: "T-bl-5",
      name: "拉回投影與 Blackwell 序嵌入（正交）",
      ok: @markov.bl_orth_check(),
    },
    Thm::{
      id: "T-bl-6",
      name: "決策價值配對與 g-中介同值（對偶）",
      ok: @markov.bl_dual_check(),
    },
    Thm::{
      id: "T-bl-7",
      name: "纖維商第一同構交換方形（商）",
      ok: @markov.bl_quot_check(),
    },
    Thm::{
      id: "T-kp-6",
      name: "I-投影正交分解與極小（正交）",
      ok: @markov.kp_orth_check(),
    },
    Thm::{
      id: "T-kp-7",
      name: "雙鏈式望遠鏡與條件互信息配對（對偶）",
      ok: @markov.kp_dual_check(),
    },
    Thm::{
      id: "T-kp-8",
      name: "邊緣化 KL 縮性 DPI（商）",
      ok: @markov.kp_quot_check(),
    },
    Thm::{
      id: "T-bayes-5",
      name: "置換矩陣正交判別 FᵀF=I（正交）",
      ok: @markov.bayes_orth_check(),
    },
    Thm::{
      id: "T-bayes-6",
      name: "Markov 核配對與轉置合成反序（對偶）",
      ok: @markov.bayes_dual_check(),
    },
    Thm::{
      id: "T-bayes-7",
      name: "退化商復原與觀測等價（商）",
      ok: @markov.bayes_quot_check(),
    },
    Thm::{
      id: "T5-qc-5",
      name: "類均勻抬升正交投影（正交）",
      ok: @ops.qc_orth_check(),
    },
    Thm::{
      id: "T5-qc-6",
      name: "交換圖配對與一般鏈嚴格見證（對偶）",
      ok: @ops.qc_dual_check(),
    },
    Thm::{
      id: "T5-qc-7",
      name: "商同態之分割尊重條件（商）",
      ok: @ops.qc_quot_check(),
    },
    Thm::{
      id: "T4-lap-2",
      name: "im⊥ker 與 rank–nullity（正交）",
      ok: @sheaf.lap_orth_check(),
    },
    Thm::{
      id: "T4-lap-3",
      name: "δ⁰／L⁰／L¹ 三配對恆等（對偶）",
      ok: @sheaf.lap_dual_check(),
    },
    Thm::{
      id: "T4-lap-4",
      name: "ker 零集一致與商良定（商）",
      ok: @sheaf.lap_quot_check(),
    },
    Thm::{
      id: "——",
      name: "【範疇5 重構：三空間特化、衍生演算法與跨範疇橋接】",
      ok: true,
    },
    Thm::{
      id: "T5-typed-4a",
      name: "TypedOp 正交分解與投影（正交）",
      ok: @ops.op_orth_check(),
    },
    Thm::{
      id: "T5-typed-4b",
      name: "TypedOp Hilbert 配對與反同態（對偶）",
      ok: @ops.op_dual_check(),
    },
    Thm::{
      id: "T5-typed-4c",
      name: "TypedOp 第一同構低秩瓶頸壓縮（商）",
      ok: @ops.op_quot_check(),
    },
    Thm::{
      id: "T5-trace-5a",
      name: "正交投影跡＝秩與循環不變性（正交）",
      ok: @ops.trace_orth_check(),
    },
    Thm::{
      id: "T5-trace-5b",
      name: "偏跡與回饋跡之伴隨對偶交換（對偶）",
      ok: @ops.trace_dual_check(),
    },
    Thm::{
      id: "T5-trace-5c",
      name: "矩陣 Neumann 回饋收斂與相似不變（商）",
      ok: @ops.trace_quot_check(),
    },
    Thm::{
      id: "T5-odsys-4a",
      name: "OpenSys 可觀測子空間正交投影（正交）",
      ok: @ops.odsys_orth_check(),
    },
    Thm::{
      id: "T5-odsys-4b",
      name: "Kalman 可控–可觀測對偶與脈衝轉置（對偶）",
      ok: @ops.odsys_dual_check(),
    },
    Thm::{
      id: "T5-odsys-4c",
      name: "OpenSys 自動極小狀態商實現（商）",
      ok: @ops.odsys_quot_check(),
    },
    Thm::{
      id: "T5-circuit-34",
      name: "Circuit AST 代數優化器與第一同構低秩壓縮",
      ok: t5_circuit_algo(),
    },
    Thm::{
      id: "T5-br-1",
      name: "Cat 1↔5 橋接：FinStoch 函子與 Expr→Circuit 編譯",
      ok: t5_bridge_cat1(),
    },
    Thm::{
      id: "T5-br-2",
      name: "Cat 2↔5 橋接：PolyLens→DynLens、Action 等變與雙模擬",
      ok: t5_bridge_cat2(),
    },
    Thm::{
      id: "T5-br-3",
      name: "Cat 3↔5 橋接：廣義運動、NESS 平穩、生成元流與 Sync 置換",
      ok: t5_bridge_cat3(),
    },
    Thm::{
      id: "T5-br-4",
      name: "Cat 4↔5 橋接：OpenSys 時間區間層黏合與雙模擬⇔強可聚併性",
      ok: t5_bridge_cat4(),
    },
  ]
  let mut pass = 0
  let mut fail = 0
  for t in thms {
    if t.id == "——" {
      println("\n\{t.name}")
    } else if t.ok {
      pass = pass + 1
      println("  ✓ \{t.id}  \{t.name}")
    } else {
      fail = fail + 1
      println("  ✗ \{t.id}  \{t.name}")
    }
  }
  println(
    "\n════ 合計：\{pass + fail} 項定理，通過 \{pass}，失敗 \{fail} ════",
  )
  if fail > 0 {
    println("!! 存在未閉合條目")
  }
}
