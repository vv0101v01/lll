///|
/// ---------------- 範疇5 接口（ops@cat5） ----------------
/// 接口 = 預留作握手與黏合之函式：TypedOp 往返、
/// eDSL 高階 12 種轉發、核心函式轉發、
/// 產生器：最大互模擬等價類、共軛與等變結構。

///|
/// 接口識別（握手用）。
pub fn iface_id() -> String {
  "ops@cat5"
}

///|
/// 握手：接受五接口與外部端口。
pub fn iface_handshake(peer : String) -> Bool {
  peer == "markov@cat1" ||
  peer == "optics@cat2" ||
  peer == "fep@cat3" ||
  peer == "sheaf@cat4" ||
  peer == "ops@cat5" ||
  peer == "external"
}

///|
/// 黏合（入向，零拷貝）：Envelope → TypedOp；marks = [inn, out]，m 為共享
/// 緩衝視圖（mk_view，off 起算，out×inn 行主序）。
pub fn iface_glue(env : @markov.Envelope) -> TypedOp {
  let env = @markov.envelope_compact(env)
  if env.marks.length() != 2 {
    abort("ops.iface_glue: need marks [inn, out]")
  }
  let inn = env.marks[0]
  let out = env.marks[1]
  if inn < 1 || out < 1 || env.off + out * inn > env.values.length() {
    abort("ops.iface_glue: shape mismatch")
  }
  mk_op_view(inn, out, @markov.mk_view(out, inn, env.values, env.off))
}

///|
/// 黏合（出向）：TypedOp → Envelope。連續佈局共享 m.buf（零拷貝，off 隨視圖）；
/// 步長視圖複製為緊湊載荷。
pub fn iface_release(f : TypedOp) -> @markov.Envelope {
  let (values, off) = if @markov.is_contiguous(f.m) {
    (f.m.buf, f.m.off)
  } else {
    (@markov.contiguous_buf(f.m), 0)
  }
  @markov.Envelope::{ tag: "ops@cat5", values, marks: [f.inn, f.out], off, }
}

///|
/// ===== 產生器：最大互模擬等價類產生器 =====
/// 對 (f, obs) 求最大互模擬之等價類標籤（同類 = 互模擬）。
pub fn gen_max_bisim_classes(
  f : Array[Int32],
  obs : Array[Int32],
  n : Int32,
) -> Array[Int32] {
  bisim_classes(bisim_self(f, obs, n), n)
}

///|
/// 共軛與等變結構之產生結果：A′ = S A S⁻¹（S 對角）與尺度見證。
pub(all) struct ConjEquiv {
  conj : Array[Double] // A′ = S A S⁻¹（行主序 n×n）
  scale : Array[Double] // 對角尺度 s_i（非零）
}

///|
/// ===== 產生器：共軛與等變結構產生器 =====
/// 給定 A 與非零對角尺度 s，產生共軛 A′ = S A S⁻¹ 與等變結構 S；
/// S∘A = A′∘S 為交換方塊（等變映射見證）。
pub fn gen_conjugacy_equivariant(
  a : Array[Double],
  s : Array[Double],
  n : Int32,
) -> ConjEquiv {
  if n < 1 || a.length() != n * n || s.length() != n {
    abort("gen_conjugacy_equivariant: shape mismatch")
  }
  for i in 0..<n {
    if s[i] == 0.0 {
      abort("gen_conjugacy_equivariant: zero scale")
    }
  }
  let conj = Array::makei(n * n, fn(t) {
    let i = t / n
    let j = t % n
    s[i] * a[i * n + j] / s[j]
  })
  ConjEquiv::{ conj, scale: Array::makei(n, fn(i) { s[i] }), }
}

///|
/// ===== eDSL 高階 12 種轉發（接口命名空間 dsl_*） =====
pub fn dsl_typed(
  f : TypedOp,
  g : TypedOp,
  fp : TypedOp,
  gp : TypedOp,
) -> Double {
  e_typed(f, g, fp, gp)
}

///|
pub fn dsl_circuit(a : Array[TypedOp], b : Array[TypedOp]) -> Double {
  e_circuit(a, b)
}

///|
pub fn dsl_opalg(ops : Array[TypedOp]) -> Double {
  e_opalg(ops)
}

///|
pub fn dsl_trace(x : Int32) -> Double {
  e_trace(x)
}

///|
pub fn dsl_poly(p : Poly, q : Poly) -> Bool {
  e_poly(p, q)
}

///|
pub fn dsl_dynorg(
  f : Array[Int32],
  nb : Int32,
  g : Array[Int32],
  nc : Int32,
  s : Array[Double],
) -> Double {
  e_dynorg(f, nb, g, nc, s)
}

///|
pub fn dsl_odsys(s1 : OpenSys, s2 : OpenSys, s3 : OpenSys) -> Double {
  e_odsys(s1, s2, s3)
}

///|
pub fn dsl_flow(m : Array[Double], n : Int32, s : Double, t : Double) -> Double {
  e_flow(m, n, s, t)
}

///|
pub fn dsl_dyncat(
  s1 : Array[Double],
  s2 : Array[Double],
  t1 : Array[Double],
  t2 : Array[Double],
  n1 : Int32,
  n2 : Int32,
) -> Double {
  e_dyncat(s1, s2, t1, t2, n1, n2)
}

///|
pub fn dsl_bisim(f : Array[Int32], obs : Array[Int32], n : Int32) -> Double {
  e_bisim(f, obs, n)
}

///|
pub fn dsl_sds(p : @markov.Kernel, k : Int32, m : Int32) -> Double {
  e_sds(p, k, m)
}

///|
pub fn dsl_behav(n : Int32, inputs : Array[Array[Double]]) -> Double {
  e_behav(n, inputs)
}

///|
/// ===== eDSL 第三輪擴充（cat5 高階 14）：列生成 =====
pub fn dsl_colgen(
  lp : Lp,
  init_basis : Array[Int32],
  max_iter : Int32,
) -> Double {
  let r = cg_solve(lp, init_basis, max_iter)
  r.obj
}

///|
/// ===== eDSL 第二輪擴充（cat5 高階 13）：有界損失商圖壓縮 =====
pub fn dsl_coarsen(k : @markov.Kernel, part : Partition) -> Double {
  e_coarsen(k, part)
}

///|
/// ===== 核心函式轉發（其他函式之接口子集） =====
pub fn core_mk_op(inn : Int32, out : Int32, m : Array[Double]) -> TypedOp {
  mk_op(inn, out, m)
}

///|
pub fn core_op_id(n : Int32) -> TypedOp {
  op_id(n)
}

///|
pub fn core_op_compose(f : TypedOp, g : TypedOp) -> TypedOp {
  op_compose(f, g)
}

///|
pub fn core_op_tensor(f : TypedOp, g : TypedOp) -> TypedOp {
  op_tensor(f, g)
}

///|
pub fn core_op_swap(m : Int32, n : Int32) -> TypedOp {
  op_swap(m, n)
}

///|
pub fn core_markov_op(weights : Array[Double], n : Int32) -> TypedOp {
  markov_op(weights, n)
}

///|
pub fn core_mk_opensys(
  ns : Int32,
  ni : Int32,
  no : Int32,
  a : Array[Double],
  b : Array[Double],
  c : Array[Double],
  d : Array[Double],
) -> OpenSys {
  mk_opensys(ns, ni, no, a, b, c, d)
}

///|
pub fn core_mk_poly(arity : Array[Int32]) -> Poly {
  mk_poly(arity)
}

///|
pub fn core_ergodic_kernel2(r : Double) -> @markov.Kernel {
  ergodic_kernel2(r)
}
