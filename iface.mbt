///|
/// ---------------- 範疇1 接口（markov@cat1） ----------------
/// 接口 = 預留作握手與黏合之函式：Envelope 中立載荷往返、
/// eDSL 高階 12 種轉發、核心函式轉發、主序乘積編碼封裝。

///|
/// 雙向管線中立載荷：values 為共享緩衝視圖（off 起算，不複製）+ marks 元資料。
/// markov@cat1 之 marks = [rows, cols]（行主序緊湊）或 [rows, cols, rs, cs]（步長視圖，
/// 如切片／轉置）；其他接口先以 envelope_compact 壓成緊湊行主序再解讀。
/// 零拷貝契約：iface_release 直接共享源物件緩衝；iface_glue 直接取視圖
/// （mk_flat／mk_view），五範疇全程無資料搬移。
pub(all) struct Envelope {
  tag : String // markov@cat1 | optics@cat2 | fep@cat3 | sheaf@cat4 | ops@cat5 | external
  values : Array[Double]
  marks : Array[Int32]
  off : Int32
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
/// 黏合（入向，零拷貝）：Envelope → Kernel，直接取共享緩衝視圖（mk_view）。
/// marks = [rows, cols]（載荷自 off 起算行主序）或 [rows, cols, rs, cs]（步長視圖）。
pub fn iface_glue(env : Envelope) -> Kernel {
  if env.marks.length() == 4 {
    let rows = env.marks[0]
    let cols = env.marks[1]
    let rs = env.marks[2]
    let cs = env.marks[3]
    if rows < 1 ||
      cols < 1 ||
      rs < 1 ||
      cs < 1 ||
      env.off < 0 ||
      env.off + (rows - 1) * rs + (cols - 1) * cs >= env.values.length() {
      abort("markov.iface_glue: strided view out of range")
    }
    return Kernel::{
      rows,
      cols,
      buf: env.values,
      off: env.off,
      rs,
      cs,
      tag: 0,
    }
  }
  if env.marks.length() != 2 {
    abort("markov.iface_glue: need marks [rows, cols]")
  }
  let rows = env.marks[0]
  let cols = env.marks[1]
  if rows < 1 || cols < 1 || env.off + rows * cols > env.values.length() {
    abort("markov.iface_glue: shape mismatch")
  }
  mk_view(rows, cols, env.values, env.off)
}

///|
/// 黏合（出向，零拷貝）：Kernel → Envelope：共享源緩衝（off 隨視圖）；
/// 步長視圖（切片／轉置）於 marks 附帶 [rs, cs]，元素位置不失真。
pub fn iface_release(k : Kernel) -> Envelope {
  let marks = if is_contiguous(k) {
    [k.rows, k.cols]
  } else {
    [k.rows, k.cols, k.rs, k.cs]
  }
  Envelope::{ tag: "markov@cat1", values: k.buf, marks, off: k.off, }
}

///|
/// 步長視圖封包 → 緊湊行主序封包（marks = [rows, cols]，需複製）；其他原樣回傳。
pub fn envelope_compact(env : Envelope) -> Envelope {
  if env.marks.length() != 4 {
    return env
  }
  let k = iface_glue(env)
  Envelope::{
    tag: env.tag,
    values: contiguous_buf(k),
    marks: [k.rows, k.cols],
    off: 0,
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

///|
/// ===== zero-copy 共享捆綁見證（T-zc-5） =====
/// 檢驗整條接口鏈的零拷貝契約：release → glue 全程共享同一 Array
/// 物理對象（physical_equal）、數值恆等（off 位移正確則 max_diff = 0）。
pub fn zshare_witness(env : Envelope) -> Bool {
  if env.marks.length() != 2 && env.marks.length() != 4 {
    return false
  }
  let k = iface_glue(env)
  let e2 = iface_release(k)
  physical_equal(e2.values, env.values) &&
  e2.off == env.off &&
  e2.marks == env.marks &&
  e2.tag == env.tag
}

///|
/// eDSL 高階 15 種轉發計數（cat1：12 舊 + 3 新；供總數見證）。
pub fn cat1_edsl_high() -> Int32 {
  17
}

///|
/// 底層語法計數（cat1：4 = rewrite/view/zcast/zshare）。
pub fn cat1_edsl_low() -> Int32 {
  4
}

///|
/// ===== eDSL 第三輪擴充（cat1 高階 20-21）轉發 =====
pub fn dsl_zdd(n : Int32, masks : Array[Int32]) -> (Int32, Int32) {
  zdd(n, masks)
}

///|
pub fn dsl_cfactor(m : SmModel) -> Double {
  cfactor(m)
}

///|
/// ===== eDSL 第二輪擴充（cat1 高階 15-17 + 底層 18-19）轉發 =====
pub fn dsl_reblanket(
  dag : Dag,
  add : Bool,
  u : Int32,
  w : Int32,
  v : Int32,
) -> Int32 {
  reblanket(dag, add, u, w, v)
}

///|
pub fn dsl_migrate(
  k : Kernel,
  r0 : Int32,
  c0 : Int32,
  rows : Int32,
  cols : Int32,
) -> Kernel {
  migrate(k, r0, c0, rows, cols)
}

///|
pub fn dsl_twin(
  dag : Dag,
  cpds : Array[Kernel],
  s_mask : Int32,
  s_val : Int32,
) -> Kernel {
  twin(dag, cpds, s_mask, s_val)
}

///|
pub fn dsl_reinterpret(k : Kernel, rows : Int32, cols : Int32) -> Kernel {
  reinterpret(k, rows, cols)
}

///|
pub fn dsl_zshare(env : Envelope) -> Bool {
  zshare(env)
}
