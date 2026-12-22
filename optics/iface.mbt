///|
/// ---------------- 範疇2 接口（optics@cat2） ----------------
/// 接口 = 預留作握手與黏合之函式：MonoOptic 往返、
/// eDSL 高階 14 種轉發、核心函式轉發。

///|
/// 接口識別（握手用）。
pub fn iface_id() -> String {
  "optics@cat2"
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
/// 黏合（入向，零拷貝）：Envelope → MonoOptic；marks = [s, a]，get 為共享
/// 緩衝視圖（mk_view，off 起算行主序）。
pub fn iface_glue(env : @markov.Envelope) -> MonoOptic {
  let env = @markov.envelope_compact(env)
  if env.marks.length() != 2 {
    abort("optics.iface_glue: need marks [s, a]")
  }
  let s = env.marks[0]
  let a = env.marks[1]
  if s < 1 || a < 1 || env.off + s * a > env.values.length() {
    abort("optics.iface_glue: shape mismatch")
  }
  let get = @markov.mk_view(s, a, env.values, env.off)
  mk_mono(s, a, get)
}

///|
/// 黏合（出向）：MonoOptic → Envelope。連續佈局共享 get.buf（零拷貝，off 隨視圖）；
/// 步長視圖複製為緊湊載荷。
pub fn iface_release(o : MonoOptic) -> @markov.Envelope {
  let (values, off) = if @markov.is_contiguous(o.get) {
    (o.get.buf, o.get.off)
  } else {
    (@markov.contiguous_buf(o.get), 0)
  }
  @markov.Envelope::{ tag: "optics@cat2", values, marks: [o.s, o.a], off, }
}

///|
/// ===== eDSL 高階 14 種轉發（接口命名空間 dsl_*） =====
pub fn dsl_action(
  sigma : @markov.Kernel,
  tau : @markov.Kernel,
  f : @markov.Kernel,
) -> Double {
  e_action(sigma, tau, f)
}

///|
pub fn dsl_pdouble(v : @markov.Kernel, f : Param1, g : Param1) -> Double {
  e_pdouble(v, f, g)
}

///|
pub fn dsl_repar2(u : @markov.Kernel, s : Int32) -> Param1 {
  e_repar2(u, s)
}

///|
pub fn dsl_optic(l1 : @markov.Lens, l2 : @markov.Lens) -> Double {
  e_optic(l1, l2)
}

///|
pub fn dsl_coend(d : CoendData) -> Int32 {
  e_coend(d)
}

///|
pub fn dsl_residual(mu : @markov.Kernel, f : @markov.Kernel) -> Double {
  e_residual(mu, f)
}

///|
pub fn dsl_tambara(d : Int32, x : Int32, g : @markov.Kernel) -> Double {
  e_tambara(d, x, g)
}

///|
pub fn dsl_six(fl : FiberLens) -> Double {
  e_six(fl)
}

///|
pub fn dsl_groth(fl : FiberLens) -> Double {
  e_groth(fl)
}

///|
pub fn dsl_blex(mu : @markov.Kernel, o : @markov.Kernel) -> Double {
  e_blex(mu, o)
}

///|
pub fn dsl_bvar(
  mu : @markov.Kernel,
  o : @markov.Kernel,
  y : Int32,
  q : @markov.Kernel,
) -> Double {
  e_bvar(mu, o, y, q)
}

///|
pub fn dsl_popt(l : ParamLens) -> Double {
  e_popt(l)
}

///|
pub fn dsl_fb(
  mu : @markov.Kernel,
  o : @markov.Kernel,
  q : @markov.Kernel,
) -> Double {
  e_fb(mu, o, q)
}

///|
pub fn dsl_dyn(l : DynLens, g : DynLens, k : Int32) -> Double {
  e_dyn(l, g, k)
}

///|
/// ===== 核心函式轉發（其他函式之接口子集） =====
pub fn core_mk_mono(s : Int32, a : Int32, get : @markov.Kernel) -> MonoOptic {
  mk_mono(s, a, get)
}

///|
pub fn core_mk_param1(
  x : Int32,
  y : Int32,
  p : Int32,
  f : @markov.Kernel,
) -> Param1 {
  mk_param1(x, y, p, f)
}

///|
pub fn core_mk_exact(mu : @markov.Kernel, o : @markov.Kernel) -> ExactBayes {
  mk_exact(mu, o)
}

///|
pub fn core_mk_feedback(d : ExactBayes, q : @markov.Kernel) -> FeedbackLoop {
  mk_feedback(d, q)
}

///|
pub fn core_mk_dyn(
  x : Int32,
  y : Int32,
  xp : Int32,
  o : @markov.Kernel,
  put : @markov.Kernel,
  step : @markov.Kernel,
) -> DynLens {
  mk_dyn(x, y, xp, o, put, step)
}

///|
pub fn core_comp_lens(l1 : @markov.Lens, l2 : @markov.Lens) -> @markov.Lens {
  comp_lens(l1, l2)
}

///|
pub fn core_lens_law_max(l : @markov.Lens) -> Double {
  lens_law_max(l)
}
