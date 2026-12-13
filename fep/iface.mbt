///|
/// ---------------- 範疇3 接口（fep@cat3） ----------------
/// 接口 = 預留作握手與黏合之函式：VarFree 往返、
/// eDSL 高階 13 種轉發、核心函式轉發、
/// 產生器：對數網格查表產生器。

///|
/// 接口識別（握手用）。
pub fn iface_id() -> String {
  "fep@cat3"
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
/// 黏合（入向）：Envelope → VarFree；
/// marks = [x, y]，values = mu(1×x) 主序 ⧺ o(x×y) 主序。
pub fn iface_glue(env : @markov.Envelope) -> VarFree {
  if env.marks.length() != 2 {
    abort("fep.iface_glue: need marks [x, y]")
  }
  let x = env.marks[0]
  let y = env.marks[1]
  if x < 1 || y < 1 || env.values.length() != x + x * y {
    abort("fep.iface_glue: shape mismatch")
  }
  let mu = @markov.mk_kernel(1, x, fn(_i, j) { env.values[j] })
  let o = @markov.mk_kernel(x, y, fn(i, j) { env.values[x + i * y + j] })
  mk_vfe(mu, o)
}

///|
/// 黏合（出向）：VarFree → Envelope（mu⧺o 拷貝攤平）。
pub fn iface_release(v : VarFree) -> @markov.Envelope {
  @markov.Envelope::{
    tag: "fep@cat3",
    values: Array::makei(v.x + v.x * v.y, fn(t) {
      if t < v.x {
        v.mu.buf[t]
      } else {
        v.o.buf[t - v.x]
      }
    }),
    marks: [v.x, v.y],
  }
}

///|
/// ===== 產生器：對數網格查表產生器 =====
/// 產生 0 < lo < hi 之均勻網格與 ln 查表（線性插值基礎）。
pub fn gen_log_grid_lut(lo : Double, hi : Double, n : Int32) -> LogTab {
  mk_logtab(lo, hi, n)
}

///|
/// 對數網格產生器之網格點重取（同包可視欄位）。
pub fn gen_log_grid_points(t : LogTab) -> Array[Double] {
  Array::makei(t.tab.length(), fn(i) { t.lo + i.to_double() * t.h })
}

///|
/// ===== eDSL 高階 13 種轉發（接口命名空間 dsl_*） =====
pub fn dsl_vfe(v : VarFree, q : @markov.Kernel, yy : Int32) -> Double {
  e_vfe(v, q, yy)
}

///|
pub fn dsl_surprise(p : @markov.Kernel, x : Int32) -> Double {
  e_surprise(p, x)
}

///|
pub fn dsl_complex(v : VarFree, q : @markov.Kernel) -> Double {
  e_complex(v, q)
}

///|
pub fn dsl_gfe(b : Fep, a : Int32) -> Double {
  e_gfe(b, a)
}

///|
pub fn dsl_value(b : Fep, a : Int32) -> Double {
  e_value(b, a)
}

///|
pub fn dsl_precision(gamma : Array[Double], e : Array[Double]) -> Double {
  e_precision(gamma, e)
}

///|
pub fn dsl_fisher(sig2 : Double, g : Array[Double]) -> Array[Double] {
  e_fisher(sig2, g)
}

///|
pub fn dsl_ness(pi : @markov.Kernel, p : @markov.Kernel) -> Double {
  e_ness(pi, p)
}

///|
pub fn dsl_fp(
  rho : Array[Double],
  k : Double,
  d : Double,
  h : Double,
) -> Double {
  e_fp(rho, k, d, h)
}

///|
pub fn dsl_gencoord(coeffs : Array[Double], t : Double) -> Double {
  e_gencoord(coeffs, t)
}

///|
pub fn dsl_sync(p : @markov.Kernel, q : @markov.Kernel) -> Array[Int32]? {
  e_sync(p, q)
}

///|
pub fn dsl_pc(p : PCParams, y : Double, steps : Int32, rate : Double) -> Double {
  e_pc(p, y, steps, rate)
}

///|
pub fn dsl_bethe(c : BetheChain) -> Double {
  e_bethe(c)
}

///|
/// ===== 核心函式轉發（其他函式之接口子集） =====
pub fn core_mk_vfe(mu : @markov.Kernel, o : @markov.Kernel) -> VarFree {
  mk_vfe(mu, o)
}

///|
pub fn core_vfe(v : VarFree, q : @markov.Kernel, yy : Int32) -> Double {
  vfe(v, q, yy)
}

///|
pub fn core_entropy_production(
  pi : @markov.Kernel,
  p : @markov.Kernel,
) -> Double {
  entropy_production_rate(pi, p)
}

///|
pub fn core_mk_logtab(lo : Double, hi : Double, n : Int32) -> LogTab {
  mk_logtab(lo, hi, n)
}

///|
pub fn core_logtab_eval(t : LogTab, x : Double) -> Double {
  logtab_eval(t, x)
}

///|
pub fn core_sypack_matvec(
  packed : Array[Double],
  n : Int32,
  x : Array[Double],
) -> Array[Double] {
  sypack_matvec(packed, n, x)
}
