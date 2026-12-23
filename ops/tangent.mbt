///|
/// ---------------- 範疇5.8：切空間函子、矩陣流半群與連續時間馬可夫流（Tangent）----------------
/// 實作結構：
///   1) 縮放–平方矩陣指數 `expm(m, n, t)`（重用 `prim.mbt` 矩陣原語，無重複迴圈）；
///   2) 一般光滑映射切叢結構 `TangentMap`（`eval`, `jac`, `dim_in`, `dim_out`）與
///      鏈式複合 `tangent_compose`、切抬升 `tangent_apply`（消除單一硬編碼函數限制）；
///   3) **範疇3 橋接** `tangent_motion_bridge_residual`：驗證 `expm(@fep.motion_shift(n), n, t)`
///      與 `@fep.motion_expmv_matrix` 精確一致；
///   4) **連續→離散馬可夫生成元流** `markov_generator_flow(q, n, t)`：將連續時間馬可夫生成元
///      Q（列和 = 0、非對角 ≥ 0）映為列隨機 `@markov.Kernel` `P_t = exp(t·Q)`，直接銜接 `sds.mbt`！
///
/// 定理：
///   T5-flow-1 流半群律：exp(M·s) · exp(M·t) = exp(M·(s+t))。
///   T5-flow-2 切函子性（鏈式法則）：T(g ∘ f) = T(g) ∘ T(f)（一般 `TangentMap` 與 `quad_sin`）。
///   T5-flow-3 範疇3↔5 廣義運動橋接：`expm(D, t)·v == @fep.motion_expmv_matrix(v, t, n)`。
///   T5-flow-4 連續時間馬可夫生成元流：Q ↦ P_t = exp(t·Q) 為合法列隨機核且滿足 Chapman–Kolmogorov。

///|
/// 一般光滑映射 `f : ℝ^{dim_in} → ℝ^{dim_out}` 及其解析 Jacobi 矩陣。
pub struct TangentMap {
  dim_in : Int32
  dim_out : Int32
  eval : (Array[Double]) -> Array[Double]
  jac : (Array[Double]) -> Array[Double] // dim_out × dim_in 列主序
}

///|
pub fn TangentMap::TangentMap(
  dim_in~ : Int32,
  dim_out~ : Int32,
  eval~ : (Array[Double]) -> Array[Double],
  jac~ : (Array[Double]) -> Array[Double],
) -> TangentMap {
  guard dim_in >= 1 && dim_out >= 1 else {
    abort("TangentMap: dimensions must be >= 1")
  }
  { dim_in, dim_out, eval, jac, }
}

///|
/// 切叢抬升：`T(m)(x, v) = (f(x), J_f(x) · v)`。
pub fn tangent_apply(
  m : TangentMap,
  x : Array[Double],
  v : Array[Double],
) -> (Array[Double], Array[Double]) {
  guard x.length() == m.dim_in && v.length() == m.dim_in else {
    abort("tangent_apply: input vector dimension mismatch")
  }
  let fx = (m.eval)(x)
  let jx = (m.jac)(x)
  let jv = mat_vec_flat(jx, m.dim_out, m.dim_in, v)
  (fx, jv)
}

///|
/// 光滑映射複合 `g ∘ f`（鏈式法則 `J_{g∘f}(x) = J_g(f(x)) · J_f(x)`）。
pub fn tangent_compose(g : TangentMap, f : TangentMap) -> TangentMap {
  guard f.dim_out == g.dim_in else {
    abort("tangent_compose: f.dim_out != g.dim_in")
  }
  TangentMap(
    dim_in=f.dim_in,
    dim_out=g.dim_out,
    eval=fn(x) { (g.eval)((f.eval)(x)) },
    jac=fn(x) {
      let fx = (f.eval)(x)
      mat_mul_flat(
        (g.jac)(fx),
        g.dim_out,
        g.dim_in,
        (f.jac)(x),
        f.dim_out,
        f.dim_in,
      )
    },
  )
}

///|
/// 一般切函子性殘差：比較 `T(g ∘ f)(x, v)` 與 `T(g)(T(f)(x, v))`。
pub fn tangent_chain_residual(
  g : TangentMap,
  f : TangentMap,
  x : Array[Double],
  v : Array[Double],
) -> Double {
  let gf = tangent_compose(g, f)
  let (y1, dy1) = tangent_apply(gf, x, v)
  let (mid, dmid) = tangent_apply(f, x, v)
  let (y2, dy2) = tangent_apply(g, mid, dmid)
  @markov.max_err(vec_max_diff(y1, y2), vec_max_diff(dy1, dy2))
}

///|
/// 矩陣指數 exp(M·t)（縮放–平方 + 自適應早停至多 30 項 Taylor，兼顧速度與雙精度極限）。
pub fn expm(m : Array[Double], n : Int32, t : Double) -> Array[Double] {
  guard n >= 1 && m.length() == n * n else { abort("expm: shape mismatch") }
  // 以 ∞-範數估算縮放次方 s 使 ‖M·t / 2^s‖_∞ ≤ 0.5
  let mut inf_norm = 0.0
  for i in 0..<n {
    let mut row_s = 0.0
    for j in 0..<n {
      row_s = row_s + (m[i * n + j] * t).abs()
    }
    inf_norm = @markov.max_err(inf_norm, row_s)
  }
  let mut squarings = 0
  let mut h = t
  let mut scaled = inf_norm
  while scaled > 0.5 && squarings < 30 {
    scaled = scaled * 0.5
    h = h * 0.5
    squarings = squarings + 1
  }
  let mh = mat_scale_flat(m, h)
  let mut term = mat_identity_flat(n)
  let mut out = mat_identity_flat(n)
  for k in 1..<=30 {
    term = mat_scale_flat(
      mat_mul_flat(term, n, n, mh, n, n),
      1.0 / k.to_double(),
    )
    out = mat_add_flat(out, term)
    let mut t_max = 0.0
    let mut o_max = 0.0
    for i in 0..<term.length() {
      t_max = @markov.max_err(t_max, term[i].abs())
      o_max = @markov.max_err(o_max, out[i].abs())
    }
    if !t_max.is_nan() && t_max <= 1.0e-16 * (1.0 + o_max) {
      break
    }
  }
  let mut acc = out
  for _ in 0..<squarings {
    acc = mat_mul_flat(acc, n, n, acc, n, n)
  }
  acc
}

///|
/// T5-flow-1 流半群殘差：‖exp(M·s) · exp(M·t) − exp(M·(s+t))‖。
pub fn flow_semigroup_residual(
  m : Array[Double],
  n : Int32,
  s : Double,
  t : Double,
) -> Double {
  let ps = expm(m, n, s)
  let pt = expm(m, n, t)
  let lhs = mat_mul_flat(ps, n, n, pt, n, n)
  let rhs = expm(m, n, s + t)
  vec_max_diff(lhs, rhs)
}

///|
/// 連續時間馬可夫生成元流 `Q ↦ P_t = exp(t·Q)`（列隨機 `@markov.Kernel`）。
/// 要求 Q 為合法 Q-矩陣（非對角 ≥ 0，列和 ≈ 0，t ≥ 0）。
pub fn markov_generator_flow(
  q : Array[Double],
  n : Int32,
  t : Double,
) -> @markov.Kernel {
  guard n >= 1 && q.length() == n * n && t >= 0.0 else {
    abort("markov_generator_flow: invalid generator or negative time")
  }
  for i in 0..<n {
    let mut row_s = 0.0
    for j in 0..<n {
      let v = q[i * n + j]
      guard !v.is_nan() else { abort("markov_generator_flow: NaN entry") }
      if i != j {
        guard v >= -1.0e-12 else {
          abort("markov_generator_flow: negative off-diagonal rate")
        }
      }
      row_s = row_s + v
    }
    guard row_s.abs() <= 1.0e-9 else {
      abort("markov_generator_flow: generator row sum != 0")
    }
  }
  @markov.Kernel::flat(rows=n, cols=n, expm(q, n, t))
}

///|
/// T5-flow-3 範疇3↔5 廣義運動橋接殘差：
/// 比較 `expm(@fep.motion_shift(n), n, t) · v` 與範疇3 `@fep.motion_expmv_matrix(v, t, n)`。
pub fn tangent_motion_bridge_residual(
  v : Array[Double],
  t : Double,
  n : Int32,
) -> Double {
  guard n >= 1 && v.length() == n else {
    abort("tangent_motion_bridge_residual: shape mismatch")
  }
  let d = @fep.motion_shift(n)
  let etd = expm(d, n, t)
  let lhs = mat_vec_flat(etd, n, n, v)
  let rhs = @fep.motion_expmv_matrix(v, t, n)
  vec_max_diff(lhs, rhs)
}

///|
/// 線性映射 f(x) = L·x 之解析 Jacobi = L（常數）。
pub fn linear_jacobi(l : Array[Double]) -> Array[Double] {
  l
}

///|
/// 非線性映射 g(x) = [x₀², sin(x₁)] 之解析 Jacobi：[[2x₀, 0], [0, cos(x₁)]]（2×2）。
pub fn quad_sin_jacobi(x : Array[Double]) -> Array[Double] {
  [2.0 * x[0], 0.0, 0.0, @math.cos(x[1])]
}

///|
/// 以 `TangentMap` 建構線性映射（2×2）與 `quad_sin` 並執行鏈式驗證。
pub fn tangent_linear_map(l : Array[Double], n : Int32) -> TangentMap {
  guard n >= 1 && l.length() == n * n else {
    abort("tangent_linear_map: shape mismatch")
  }
  TangentMap(dim_in=n, dim_out=n, eval=fn(x) { mat_vec_flat(l, n, n, x) }, jac=fn(
    _,
  ) {
    [
      for v in l => v
    ]
  })
}

///|
/// `quad_sin` 映射 `[x₀², sin(x₁)]` 之 `TangentMap`。
pub fn tangent_quad_sin_map() -> TangentMap {
  TangentMap(
    dim_in=2,
    dim_out=2,
    eval=fn(x) { [x[0] * x[0], @math.sin(x[1])] },
    jac=quad_sin_jacobi,
  )
}

///|
/// T5-flow-2 切映射函子性：J(g∘f)(q) = J(g)(f(q))·J(f)(q)（透過 `TangentMap` 統一計算）。
pub fn tangent_functorial_residual(
  l : Array[Double],
  q : Array[Double],
) -> Double {
  let f = tangent_linear_map(l, 2)
  let g = tangent_quad_sin_map()
  let gf = tangent_compose(g, f)
  let chained = (gf.jac)(q)
  let fq = (f.eval)(q)
  let direct = [
    2.0 * fq[0] * l[0],
    2.0 * fq[0] * l[1],
    @math.cos(fq[1]) * l[2],
    @math.cos(fq[1]) * l[3],
  ]
  vec_max_diff(direct, chained)
}

///|
/// 切抬升：(q, v) ↦ (f(q), J_f(q)·v)（2D 線性介面，共享 `mat_vec_flat`）。
pub fn tangent_lift(
  f : Array[Double],
  jq : Array[Double],
  q : Array[Double],
  v : Array[Double],
) -> Array[Double] {
  let fq = mat_vec_flat(f, 2, 2, q)
  let jv = mat_vec_flat(jq, 2, 2, v)
  [fq[0], fq[1], jv[0], jv[1]]
}
