///|
/// ---------------- 範疇1 接口（markov@cat1） ----------------
/// 接口 = 預留作握手與黏合之函式：Envelope 中立載荷往返、
/// eDSL 高階 12 種轉發、核心函式轉發、主序乘積編碼封裝。

///|
/// 雙向管線中立載荷：values 主序攤平 + marks 元資料（各接口自釋）。
pub(all) struct Envelope {
  tag : String // markov@cat1 | optics@cat2 | fep@cat3 | sheaf@cat4 | ops@cat5 | external
  values : Array[Double]
  marks : Array[Int32]
}

///|
/// 接口識別（握手用）。
pub fn iface_id() -> String {
  "markov@cat1"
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
/// 黏合（入向）：Envelope → Kernel；marks = [rows, cols]，values 行主序。
pub fn iface_glue(env : Envelope) -> Kernel {
  if env.marks.length() != 2 {
    abort("markov.iface_glue: need marks [rows, cols]")
  }
  let rows = env.marks[0]
  let cols = env.marks[1]
  if rows < 1 || cols < 1 || env.values.length() != rows * cols {
    abort("markov.iface_glue: shape mismatch")
  }
  mk_kernel(rows, cols, fn(i, j) { env.values[i * cols + j] })
}

///|
/// 黏合（出向）：Kernel → Envelope（拷貝攤平，防別名串擾）。
pub fn iface_release(k : Kernel) -> Envelope {
  Envelope::{
    tag: "markov@cat1",
    values: Array::makei(k.rows * k.cols, fn(t) { k.buf[t] }),
    marks: [k.rows, k.cols],
  }
}

///|
/// 主序乘積編碼封裝：col = x·|Y| + y。
pub fn prod_encode(x : Int32, y : Int32, y_size : Int32) -> Int32 {
  if y_size < 1 || x < 0 || y < 0 || y >= y_size {
    abort("prod_encode: bad cell")
  }
  x * y_size + y
}

///|
/// 主序乘積編碼解封：col ↦ (x, y)。
pub fn prod_decode(col : Int32, y_size : Int32) -> (Int32, Int32) {
  if y_size < 1 || col < 0 {
    abort("prod_decode: bad col")
  }
  (col / y_size, col % y_size)
}

///|
/// ===== eDSL 高階 12 種轉發（接口命名空間 dsl_*） =====
pub fn dsl_dagger(f : Kernel, mu : Kernel) -> Kernel {
  dagger(f, mu)
}

///|
pub fn dsl_dis(f : Kernel, z_size : Int32) -> Disintegration {
  dis(f, z_size)
}

///|
pub fn dsl_ae(f : Kernel, g : Kernel, mu : Kernel) -> Bool {
  ae(f, g, mu)
}

///|
pub fn dsl_glue(
  mu_a : Kernel,
  mask_a : Int32,
  kb : Kernel,
  mask_b : Int32,
  kc : Kernel,
  mask_c : Int32,
) -> Kernel {
  glue(mu_a, mask_a, kb, mask_b, kc, mask_c)
}

///|
pub fn dsl_query(dag : Dag, v : Int32, w : Int32, s_mask : Int32) -> Bool {
  query(dag, v, w, s_mask)
}

///|
pub fn dsl_order(e1 : Kernel, e2 : Kernel) -> Kernel? {
  order(e1, e2)
}

///|
pub fn dsl_indep(mu : Kernel, nu : Kernel) -> Kernel {
  indep(mu, nu)
}

///|
pub fn dsl_lift(f : Kernel, nu_p : Dist) -> Kernel {
  lift(f, nu_p)
}

///|
pub fn dsl_fiberwise(f : FiberMap, g : FiberMap) -> FiberMap {
  fiberwise(f, g)
}

///|
pub fn dsl_lens(s : Int32, a : Int32, get : Kernel, put : Kernel) -> Lens {
  lens(s, a, get, put)
}

///|
pub fn dsl_evolve(c : Kernel, y_size : Int32, n : Int32) -> Kernel {
  evolve(c, y_size, n)
}

///|
pub fn dsl_det(y : Int32, table : Array[Int32]) -> Kernel {
  det(y, table)
}

///|
/// ===== 核心函式轉發（其他函式之接口子集） =====
pub fn core_kernel(
  rows : Int32,
  cols : Int32,
  f : (Int32, Int32) -> Double,
) -> Kernel {
  mk_kernel(rows, cols, f)
}

///|
pub fn core_kproduct(mu : Kernel, nu : Kernel) -> Kernel {
  kproduct(mu, nu)
}

///|
pub fn core_marginal(j : Kernel, x_size : Int32, which : Int32) -> Kernel {
  marginal(j, x_size, which)
}

///|
pub fn core_kl(p : Kernel, q : Kernel) -> Double {
  kl(p, q)
}

///|
pub fn core_mi(j : Kernel, x_size : Int32) -> Double {
  mutual_info(j, x_size)
}

///|
pub fn core_optimize(e : Expr) -> Expr {
  optimize(e)
}

///|
pub fn core_eval(e : Expr) -> Kernel {
  eval(e)
}

///|
pub fn core_zrow(k : Kernel, i : Int32) -> ZView {
  zrow(k, i)
}

///|
pub fn core_zsub(v : ZView, off : Int32, len : Int32, stride : Int32) -> ZView {
  zsub(v, off, len, stride)
}

///|
pub fn core_zget(v : ZView, i : Int32) -> Double {
  zget(v, i)
}

///|
pub fn core_rank_of(key : Int32, mask : Int32) -> Int32 {
  rank_of(key, mask)
}

///|
pub fn core_mask_bits(m : Int32) -> Array[Int32] {
  mask_bits(m)
}
