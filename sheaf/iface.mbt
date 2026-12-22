///|
/// ---------------- 範疇4 接口（sheaf@cat4） ----------------
/// 接口 = 預留作握手與黏合之函式：函式層截面（vals, mask）往返、
/// eDSL 高階 14 種轉發、核心函式轉發、
/// 產生器：層化函子、最大熵與聯合分佈黏合、上邊界與核空間。

///|
/// 接口識別（握手用）。
pub fn iface_id() -> String {
  "sheaf@cat4"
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
/// 黏合（入向，零拷貝）：Envelope → 截面視圖；marks = [mask, len]。
/// 回傳 (ZView 截面視圖, mask)——ZView 為共享 (base, off, len) 視圖。
pub fn iface_glue(env : @markov.Envelope) -> (ZView, Int32) {
  let env = @markov.envelope_compact(env)
  if env.marks.length() != 2 {
    abort("sheaf.iface_glue: need marks [mask, len]")
  }
  let mask = env.marks[0]
  let len = env.marks[1]
  if len < 1 || mask < 0 || env.off + len > env.values.length() {
    abort("sheaf.iface_glue: shape mismatch")
  }
  let zv = ZView::{ base: env.values, off: env.off, len, }
  (zv, mask)
}

///|
/// 黏合（出向，零拷貝）：截面視圖 → Envelope（共享 base、off）。
pub fn iface_release(sec : ZView, mask : Int32) -> @markov.Envelope {
  @markov.Envelope::{
    tag: "sheaf@cat4",
    values: sec.base,
    marks: [mask, sec.len],
    off: sec.off,
  }
}

///|
/// ===== 產生器：層化函子產生器 =====
/// 常數層化：c 在遮罩 u 上之層化截面（常數預層反例的修復像）。
pub fn gen_sheafify(c : Double, mask_u : Int32, n : Int32) -> Array[Double] {
  sheafify_const(c, mask_u, n)
}

///|
/// ===== 產生器：最大熵與聯合分佈黏合產生器 =====
/// 以 IPFP 由邊緣黏合出最大熵聯合分佈。
pub fn gen_maxent_glue(
  margs : Array[@markov.Kernel],
  masks : Array[Int32],
  n_vars : Int32,
  n_pass : Int32,
) -> @markov.Kernel {
  ipfp(margs, masks, n_vars, n_pass)
}

///|
/// 上邊界與核空間之產生結果。
pub(all) struct CobKernel {
  cob : Array[Array[Double]] // δ⁰ 列（上邊界算子）
  ker : Array[Array[Double]] // L¹ 核空間（諧和 1-上鏈）基底
}

///|
/// 高斯消去求 n×n 矩陣之核空間基底（行主序輸入）。
fn null_space(mat : Array[Double], n : Int32) -> Array[Array[Double]] {
  if mat.length() != n * n || n < 1 {
    abort("null_space: shape mismatch")
  }
  let a = Array::makei(n * n, fn(t) { mat[t] })
  let piv : Array[Int32] = Array::make(n, -1)
  let mut r = 0
  for c in 0..<n {
    if r >= n {
      break
    }
    let mut pivrow = -1
    let mut best = 1.0e-12
    for i in r..<n {
      let v = a[i * n + c].abs()
      if v > best {
        best = v
        pivrow = i
      }
    }
    if pivrow < 0 {
      continue
    }
    if pivrow != r {
      for j in 0..<n {
        let tmp = a[r * n + j]
        a[r * n + j] = a[pivrow * n + j]
        a[pivrow * n + j] = tmp
      }
    }
    let d = a[r * n + c]
    for j in c..<n {
      a[r * n + j] = a[r * n + j] / d
    }
    for i in 0..<n {
      if i != r {
        let f = a[i * n + c]
        if f != 0.0 {
          for j in c..<n {
            a[i * n + j] = a[i * n + j] - f * a[r * n + j]
          }
        }
      }
    }
    piv[r] = c
    r = r + 1
  }
  let basis : Array[Array[Double]] = Array::make(0, Array::make(0, 0.0))
  for c in 0..<n {
    let mut is_piv = false
    for i in 0..<n {
      if piv[i] == c {
        is_piv = true
      }
    }
    if !is_piv {
      let v = Array::make(n, 0.0)
      v[c] = 1.0
      for i in 0..<n {
        if piv[i] >= 0 {
          v[piv[i]] = -a[i * n + c]
        }
      }
      basis.push(v)
    }
  }
  basis
}

///|
/// ===== 產生器：上邊界與核空間產生器 =====
/// δ⁰ 列（上邊界）與 L¹ 核空間基底一併產生。
pub fn gen_coboundary_kernel(c : CellSheaf) -> CobKernel {
  CobKernel::{ cob: delta0_cols(c), ker: null_space(sheaf_lap1(c), 3), }
}

///|
/// ===== eDSL 高階 14 種轉發（接口命名空間 dsl_*） =====
pub fn dsl_restrict(
  v : Array[Double],
  mask_u : Int32,
  mask_v : Int32,
) -> Array[Double] {
  e_restrict(v, mask_u, mask_v)
}

///|
pub fn dsl_site(s : Site) -> Bool {
  e_site(s)
}

///|
pub fn dsl_descent(
  su : Array[Double],
  mask_u : Int32,
  sv : Array[Double],
  mask_v : Int32,
) -> Bool {
  e_descent(su, mask_u, sv, mask_v)
}

///|
pub fn dsl_germ(v : Array[Double], mask_u : Int32, mask_v : Int32) -> Double {
  e_germ(v, mask_u, mask_v)
}

///|
pub fn dsl_sheafify(
  c : Double,
  mask_u : Int32,
  mask_v : Int32,
  n : Int32,
) -> Double {
  e_sheafify(c, mask_u, mask_v, n)
}

///|
pub fn dsl_pullback(
  s : Array[Double],
  mask_a : Int32,
  mask_u : Int32,
  mask_w : Int32,
) -> Double {
  e_pullback(s, mask_a, mask_u, mask_w)
}

///|
pub fn dsl_pushforward(
  s : Array[Double],
  mask_a : Int32,
  mask_v : Int32,
  mask_vp : Int32,
) -> Double {
  e_pushforward(s, mask_a, mask_v, mask_vp)
}

///|
pub fn dsl_cellular(c : CellSheaf) -> Double {
  e_cellular(c)
}

///|
pub fn dsl_laplacian(c : CellSheaf, x : Array[Double]) -> Double {
  e_laplacian(c, x)
}

///|
pub fn dsl_cech(cov : Array[Int32], n : Int32) -> Int32 {
  e_cech(cov, n)
}

///|
pub fn dsl_vorobev(contexts : Array[Int32]) -> Bool {
  e_vorobev(contexts)
}

///|
pub fn dsl_ci(
  margs : Array[@markov.Kernel],
  masks : Array[Int32],
  n_vars : Int32,
  n_pass : Int32,
) -> Double {
  e_ci(margs, masks, n_vars, n_pass)
}

///|
pub fn dsl_maxent(
  p_star : @markov.Kernel,
  q : @markov.Kernel,
  masks : Array[Int32],
) -> Bool {
  e_maxent(p_star, q, masks)
}

///|
pub fn dsl_behaviour(n : Int32) -> Double {
  e_behaviour(n)
}

///|
/// ===== eDSL 第二輪擴充（cat4 高階 15-18）轉發 =====
pub fn dsl_chord(g : Graph) -> (Bool, Bool) {
  e_chord(g)
}

///|
pub fn dsl_jtree(g : Graph) -> Double {
  e_jtree(g)
}

///|
pub fn dsl_hyper(h : Hypergraph) -> Bool {
  e_hyper(h)
}

///|
pub fn dsl_coglue(c : Cosheaf) -> Double {
  e_coglue(c)
}

///|
/// ===== 核心函式轉發（其他函式之接口子集） =====
pub fn core_mk_poset(n : Int32, le : Array[Bool]) -> Poset {
  mk_poset(n, le)
}

///|
pub fn core_mk_restriction(
  poset : Poset,
  m : Int32,
  res_full : Array[Array[Double]],
) -> RestrictionSystem {
  mk_restriction(poset, m, res_full)
}

///|
pub fn core_fn_restrict(
  v : Array[Double],
  mask_u : Int32,
  mask_v : Int32,
) -> Array[Double] {
  fn_restrict(v, mask_u, mask_v)
}

///|
pub fn core_fn_eq(a : Array[Double], b : Array[Double]) -> Bool {
  fn_eq(a, b)
}

///|
pub fn core_mk_cell(
  alpha : Array[Double],
  beta : Array[Double],
  gamma : Array[Double],
) -> CellSheaf {
  mk_cell(alpha, beta, gamma)
}

///|
pub fn core_fn_glue(
  su : Array[Double],
  mask_u : Int32,
  sv : Array[Double],
  mask_v : Int32,
) -> (Array[Double], Bool) {
  fn_glue(su, mask_u, sv, mask_v)
}
