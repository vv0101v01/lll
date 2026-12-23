///|
/// ---------------- 範疇5.7：開放線性動態系統代數與 Kalman 極小實現（OpenSys）----------------
/// 實作結構：
///   離散時間線性開放動態系統 `OpenSys`：
///     x_{t+1} = A·x_t + B·u_t,   y_t = C·x_t + D·u_t
///   配備完整操作元接線代數：
///     - `opensys_identity`（單位系統）
///     - `opensys_series`（串聯複合 s₂ ∘ s₁，共享 `mat_mul_flat` 消除重複迴圈）
///     - `opensys_parallel`（並聯張量 s₁ ⊗ s₂，塊對角直和）
///     - `opensys_feedback`（閉迴路回饋跡 u_eff = u + y，以 `@markov.invert_square(I − D)` 求解）
///     - `opensys_dual`（Kalman 對偶系統 s† = (Aᵀ, Cᵀ, Bᵀ, Dᵀ)）
///     - `opensys_conjugate`（一般可逆座標變換 P·s·P⁻¹，統一 `behavior.mbt` 與 `iface.mbt`）
///   衍生演算法（由範疇1 第一同構定理 `@markov.orth_factor` 推出！）：
///     - `opensys_observability` / `opensys_controllability` / `opensys_impulse`
///     - `opensys_minimize`：**自動極小狀態商實現**——以 `@markov.orth_factor` 提取可觀測子空間
///       正交基 `Q (r × ns)`，投影為 `r = rank(O) ≤ ns` 維極小系統 `(Q A Qᵀ, Q B, C Qᵀ, D)`，
///       嚴格保輸入–輸出行為零損失（`ker(O)` 為 A-不變且 `ker(O) ⊆ ker(C)`）！
///
/// 定理：
///   T5-odsys-1 串聯結合律：(s₃ ∘ s₂) ∘ s₁ = s₃ ∘ (s₂ ∘ s₁)。
///   T5-odsys-2 串聯單位律：id ∘ s = s = s ∘ id。
///   T5-odsys-3 並聯張量與閉迴路回饋適定性（`opensys_parallel`, `opensys_feedback`）。
///   T5-odsys-4 三空間特化：`odsys_orth_check`（可觀測正交投影）、
///              `odsys_dual_check`（Kalman 可控–可觀測對偶）、
///              `odsys_quot_check`（極小商實現零損失降維）。

///|
pub struct OpenSys {
  ns : Int32 // 狀態維度（0 表示無狀態直通系統）
  ni : Int32 // 輸入維度 ≥ 1
  no : Int32 // 輸出維度 ≥ 1
  a : Array[Double] // ns × ns
  b : Array[Double] // ns × ni
  c : Array[Double] // no × ns
  d : Array[Double] // no × ni
}

///|
/// 建構開放系統（嚴格形狀校驗）。
pub fn OpenSys::OpenSys(
  ns~ : Int32,
  ni~ : Int32,
  no~ : Int32,
  a~ : Array[Double],
  b~ : Array[Double],
  c~ : Array[Double],
  d~ : Array[Double],
) -> OpenSys {
  guard ns >= 0 && ni >= 1 && no >= 1 else {
    abort("OpenSys: invalid dimensions")
  }
  guard a.length() == ns * ns &&
    b.length() == ns * ni &&
    c.length() == no * ns &&
    d.length() == no * ni else {
    abort("OpenSys: matrix length mismatch")
  }
  OpenSys::{ ns, ni, no, a, b, c, d, }
}

///|
/// 無狀態單位直通系統 id_n（ns = 0, D = I_n）。
pub fn opensys_identity(n : Int32) -> OpenSys {
  guard n >= 1 else { abort("opensys_identity: n must be >= 1") }
  OpenSys::{
    ns: 0,
    ni: n,
    no: n,
    a: [],
    b: [],
    c: [],
    d: mat_identity_flat(n),
  }
}

///|
/// 串聯複合 s₂ ∘ s₁（先 s₁ 後 s₂，要求 s₁.no == s₂.ni）：
///   A = [[A₁, 0], [B₂·C₁, A₂]],   B = [B₁; B₂·D₁]
///   C = [D₂·C₁, C₂],              D = D₂·D₁
pub fn opensys_series(s1 : OpenSys, s2 : OpenSys) -> OpenSys {
  guard s1.no == s2.ni else { abort("opensys_series: s1.no must equal s2.ni") }
  let ns = s1.ns + s2.ns
  let ni = s1.ni
  let no = s2.no
  let a = Array::make(ns * ns, 0.0)
  for i in 0..<s1.ns {
    for j in 0..<s1.ns {
      a[i * ns + j] = s1.a[i * s1.ns + j]
    }
  }
  if s2.ns > 0 && s1.ns > 0 {
    let b2c1 = mat_mul_flat(s2.b, s2.ns, s2.ni, s1.c, s1.no, s1.ns)
    for i in 0..<s2.ns {
      for j in 0..<s1.ns {
        a[(s1.ns + i) * ns + j] = b2c1[i * s1.ns + j]
      }
    }
  }
  for i in 0..<s2.ns {
    for j in 0..<s2.ns {
      a[(s1.ns + i) * ns + (s1.ns + j)] = s2.a[i * s2.ns + j]
    }
  }
  let b = Array::make(ns * ni, 0.0)
  for i in 0..<s1.ns {
    for j in 0..<ni {
      b[i * ni + j] = s1.b[i * ni + j]
    }
  }
  if s2.ns > 0 {
    let b2d1 = mat_mul_flat(s2.b, s2.ns, s2.ni, s1.d, s1.no, s1.ni)
    for i in 0..<s2.ns {
      for j in 0..<ni {
        b[(s1.ns + i) * ni + j] = b2d1[i * ni + j]
      }
    }
  }
  let c = Array::make(no * ns, 0.0)
  if s1.ns > 0 {
    let d2c1 = mat_mul_flat(s2.d, s2.no, s2.ni, s1.c, s1.no, s1.ns)
    for i in 0..<no {
      for j in 0..<s1.ns {
        c[i * ns + j] = d2c1[i * s1.ns + j]
      }
    }
  }
  for i in 0..<no {
    for j in 0..<s2.ns {
      c[i * ns + (s1.ns + j)] = s2.c[i * s2.ns + j]
    }
  }
  let d = mat_mul_flat(s2.d, s2.no, s2.ni, s1.d, s1.no, s1.ni)
  OpenSys::{ ns, ni, no, a, b, c, d, }
}

///|
/// 並聯張量複合 s₁ ⊗ s₂：狀態、輸入、輸出均為直和（塊對角矩陣）。
pub fn opensys_parallel(s1 : OpenSys, s2 : OpenSys) -> OpenSys {
  let ns = s1.ns + s2.ns
  let ni = s1.ni + s2.ni
  let no = s1.no + s2.no
  let a = if s1.ns == 0 {
    [
      for x in s2.a => x
    ]
  } else if s2.ns == 0 {
    [
      for x in s1.a => x
    ]
  } else {
    mat_block_diag(s1.a, s1.ns, s1.ns, s2.a, s2.ns, s2.ns)
  }
  let b = Array::make(ns * ni, 0.0)
  for i in 0..<s1.ns {
    for j in 0..<s1.ni {
      b[i * ni + j] = s1.b[i * s1.ni + j]
    }
  }
  for i in 0..<s2.ns {
    for j in 0..<s2.ni {
      b[(s1.ns + i) * ni + (s1.ni + j)] = s2.b[i * s2.ni + j]
    }
  }
  let c = Array::make(no * ns, 0.0)
  for i in 0..<s1.no {
    for j in 0..<s1.ns {
      c[i * ns + j] = s1.c[i * s1.ns + j]
    }
  }
  for i in 0..<s2.no {
    for j in 0..<s2.ns {
      c[(s1.no + i) * ns + (s1.ns + j)] = s2.c[i * s2.ns + j]
    }
  }
  let d = mat_block_diag(s1.d, s1.no, s1.ni, s2.d, s2.no, s2.ni)
  OpenSys::{ ns, ni, no, a, b, c, d, }
}

///|
/// 閉迴路回饋跡（u_eff = u + y，要求 ni == no 且 I − D 可逆）：
///   M = (I − D)⁻¹,  A_cl = A + B·M·C,  B_cl = B·M,  C_cl = M·C,  D_cl = M·D。
pub fn opensys_feedback(s : OpenSys) -> OpenSys {
  guard s.ni == s.no else {
    abort("opensys_feedback: requires square I/O (ni == no)")
  }
  let n = s.ni
  let i_minus_d = mat_sub_flat(mat_identity_flat(n), s.d)
  let m = @markov.contiguous_buf(
    @markov.invert_square(@markov.Kernel::flat(rows=n, cols=n, i_minus_d)),
  )
  let d_cl = mat_mul_flat(m, n, n, s.d, n, n)
  if s.ns == 0 {
    return OpenSys::{ ns: 0, ni: n, no: n, a: [], b: [], c: [], d: d_cl, }
  }
  let mc = mat_mul_flat(m, n, n, s.c, n, s.ns)
  let a_cl = mat_add_flat(s.a, mat_mul_flat(s.b, s.ns, n, mc, n, s.ns))
  let b_cl = mat_mul_flat(s.b, s.ns, n, m, n, n)
  OpenSys::{ ns: s.ns, ni: n, no: n, a: a_cl, b: b_cl, c: mc, d: d_cl, }
}

///|
/// Kalman 對偶系統 s† = (Aᵀ, Cᵀ, Bᵀ, Dᵀ)（輸入輸出對調）。
pub fn opensys_dual(s : OpenSys) -> OpenSys {
  let a = if s.ns == 0 { [] } else { mat_transpose_flat(s.a, s.ns, s.ns) }
  let b = if s.ns == 0 { [] } else { mat_transpose_flat(s.c, s.no, s.ns) }
  let c = if s.ns == 0 { [] } else { mat_transpose_flat(s.b, s.ns, s.ni) }
  let d = mat_transpose_flat(s.d, s.no, s.ni)
  OpenSys::{ ns: s.ns, ni: s.no, no: s.ni, a, b, c, d, }
}

///|
/// 一般可逆狀態空間相似變換 z = P·x（要求 P 為 ns×ns 可逆矩陣）：
///   A' = P·A·P⁻¹,  B' = P·B,  C' = C·P⁻¹,  D' = D。
pub fn opensys_conjugate(s : OpenSys, p : Array[Double]) -> OpenSys {
  guard s.ns >= 1 && p.length() == s.ns * s.ns else {
    abort("opensys_conjugate: need ns >= 1 and ns×ns matrix P")
  }
  let pinv = @markov.contiguous_buf(
    @markov.invert_square(@markov.Kernel::flat(rows=s.ns, cols=s.ns, p)),
  )
  let pa = mat_mul_flat(p, s.ns, s.ns, s.a, s.ns, s.ns)
  let a2 = mat_mul_flat(pa, s.ns, s.ns, pinv, s.ns, s.ns)
  let b2 = mat_mul_flat(p, s.ns, s.ns, s.b, s.ns, s.ni)
  let c2 = mat_mul_flat(s.c, s.no, s.ns, pinv, s.ns, s.ns)
  OpenSys::{ ns: s.ns, ni: s.ni, no: s.no, a: a2, b: b2, c: c2, d: s.d, }
}

///|
/// 兩開放系統矩陣四元組之最大絕對差。
pub fn opensys_max_diff(x : OpenSys, y : OpenSys) -> Double {
  guard x.ns == y.ns && x.ni == y.ni && x.no == y.no else {
    abort("opensys_max_diff: shape mismatch")
  }
  let mut err = vec_max_diff(x.d, y.d)
  if x.ns > 0 {
    for
      e in [
        vec_max_diff(x.a, y.a),
        vec_max_diff(x.b, y.b),
        vec_max_diff(x.c, y.c),
      ] {
      err = @markov.max_err(err, e)
    }
  }
  err
}

///|
/// T5-odsys-1 串聯結合律殘差：‖(s₃∘s₂)∘s₁ − s₃∘(s₂∘s₁)‖。
pub fn series_associative_residual(
  s1 : OpenSys,
  s2 : OpenSys,
  s3 : OpenSys,
) -> Double {
  let lhs = opensys_series(opensys_series(s1, s2), s3)
  let rhs = opensys_series(s1, opensys_series(s2, s3))
  opensys_max_diff(lhs, rhs)
}

///|
/// T5-odsys-2 串聯左右單位律殘差：max(‖id∘s − s‖, ‖s∘id − s‖)。
pub fn series_unital_residual(s : OpenSys) -> Double {
  @markov.max_err(
    opensys_max_diff(opensys_series(opensys_identity(s.ni), s), s),
    opensys_max_diff(opensys_series(s, opensys_identity(s.no)), s),
  )
}

///|
/// ---------------- Kalman 可觀測／可控性與自動極小商實現演算法 ----------------
/// 可觀測矩陣 O = [C; C·A; ...; C·A^{ns-1}]（形狀 (ns·no) × ns）。
pub fn opensys_observability(s : OpenSys) -> @markov.Kernel {
  guard s.ns >= 1 else { abort("opensys_observability: ns must be >= 1") }
  let rows = s.ns * s.no
  let buf = Array::make(rows * s.ns, 0.0)
  let mut ca_k = [ for x in s.c => x ] // C · A^k（no × ns）
  for k in 0..<s.ns {
    let base = k * s.no * s.ns
    for i in 0..<(s.no * s.ns) {
      buf[base + i] = ca_k[i]
    }
    if k + 1 < s.ns {
      ca_k = mat_mul_flat(ca_k, s.no, s.ns, s.a, s.ns, s.ns)
    }
  }
  @markov.Kernel::flat(rows~, cols=s.ns, buf)
}

///|
/// 可控矩陣 R = [B, A·B, ..., A^{ns-1}·B]（形狀 ns × (ns·ni)）。
pub fn opensys_controllability(s : OpenSys) -> @markov.Kernel {
  guard s.ns >= 1 else { abort("opensys_controllability: ns must be >= 1") }
  let cols = s.ns * s.ni
  let buf = Array::make(s.ns * cols, 0.0)
  let mut ab_k = [ for x in s.b => x ] // A^k · B（ns × ni）
  for k in 0..<s.ns {
    for r in 0..<s.ns {
      for c in 0..<s.ni {
        buf[r * cols + k * s.ni + c] = ab_k[r * s.ni + c]
      }
    }
    if k + 1 < s.ns {
      ab_k = mat_mul_flat(s.a, s.ns, s.ns, ab_k, s.ns, s.ni)
    }
  }
  @markov.Kernel::flat(rows=s.ns, cols~, buf)
}

///|
/// 脈衝響應（Markov 參數）：h_0 = D，h_k = C · A^{k-1} · B（k = 1..horizon-1）。
pub fn opensys_impulse(s : OpenSys, horizon : Int32) -> Array[@markov.Kernel] {
  guard horizon >= 1 else { abort("opensys_impulse: horizon must be >= 1") }
  let out : Array[@markov.Kernel] = [
    @markov.Kernel::flat(rows=s.no, cols=s.ni, s.d),
  ]
  if horizon == 1 {
    return out
  }
  if s.ns == 0 {
    for _k in 1..<horizon {
      out.push(
        @markov.Kernel::flat(
          rows=s.no,
          cols=s.ni,
          Array::make(s.no * s.ni, 0.0),
        ),
      )
    }
    return out
  }
  let mut pow_a = mat_identity_flat(s.ns)
  for k in 1..<horizon {
    let ca = mat_mul_flat(s.c, s.no, s.ns, pow_a, s.ns, s.ns)
    let h = mat_mul_flat(ca, s.no, s.ns, s.b, s.ns, s.ni)
    out.push(@markov.Kernel::flat(rows=s.no, cols=s.ni, h))
    if k + 1 < horizon {
      pow_a = mat_mul_flat(pow_a, s.ns, s.ns, s.a, s.ns, s.ns)
    }
  }
  out
}

///|
/// 單階段可觀測商化：正交 QR 投影至可觀測子空間 `row(O)`（消除所有不可觀測狀態），
/// 單次呼叫 `@markov.orth_factor`（無冗餘 `rank_k` 重複分解），零損失保 I/O。
fn opensys_reduce_observable(s : OpenSys) -> OpenSys {
  if s.ns == 0 {
    return s
  }
  let obs = opensys_observability(s)
  let mut has_nz = false
  for v in obs.buf {
    if v.abs() > 1.0e-12 || v.is_nan() {
      has_nz = true
      break
    }
  }
  if !has_nz {
    return OpenSys::{
      ns: 0,
      ni: s.ni,
      no: s.no,
      a: [],
      b: [],
      c: [],
      d: [
        for x in s.d => x
      ],
    }
  }
  let (_, qk) = @markov.orth_factor(obs)
  let r = qk.rows
  let q = @markov.contiguous_buf(qk)
  // 若 orth_factor 回傳 1×ns 零佔位（極小數值退化為零秩），降為無狀態系統
  let mut q_nz = false
  for v in q {
    if v.abs() > 1.0e-12 || v.is_nan() {
      q_nz = true
      break
    }
  }
  if !q_nz {
    return OpenSys::{
      ns: 0,
      ni: s.ni,
      no: s.no,
      a: [],
      b: [],
      c: [],
      d: [
        for x in s.d => x
      ],
    }
  }
  if r == s.ns {
    return s
  }
  let qt = mat_transpose_flat(q, r, s.ns)
  let qa = mat_mul_flat(q, r, s.ns, s.a, s.ns, s.ns)
  let a_min = mat_mul_flat(qa, r, s.ns, qt, s.ns, r)
  let b_min = mat_mul_flat(q, r, s.ns, s.b, s.ns, s.ni)
  let c_min = mat_mul_flat(s.c, s.no, s.ns, qt, s.ns, r)
  OpenSys::{
    ns: r,
    ni: s.ni,
    no: s.no,
    a: a_min,
    b: b_min,
    c: c_min,
    d: [
      for x in s.d => x
    ],
  }
}

///|
/// 完整 Kalman 極小商實現演算法（衍生自範疇1 `@markov.orth_factor` ＋ Kalman 對偶）：
///   1) 第一階段 `s_obs = reduce_obs(s)` 商去所有不可觀測狀態（`ker(O)`）；
///   2) 第二階段 `s_min = dual(reduce_obs(dual(s_obs)))` 藉 Kalman 對偶 `O(S†) = R(S)ᵀ`
///      商去所有不可控狀態（`Im(R)^⊥`）；
///   3) 由 Kalman 分解定理，`s_min` 同時完全可控且完全可觀測（真正極小實現），
///      對任意輸入流（零初態）之行為與原系統**精確等值（零損失）**！
pub fn opensys_minimize(s : OpenSys) -> OpenSys {
  let s_obs = opensys_reduce_observable(s)
  opensys_dual(opensys_reduce_observable(opensys_dual(s_obs)))
}

///|
/// ---------------- 三空間特化（T5-odsys-4）----------------
/// [正交空間] 可觀測子空間正交投影基 Q 滿足 Q·Qᵀ = I_r 且投影後脈衝響應不變。
pub fn odsys_orth_check() -> Bool {
  // 3 態系統中第 3 態不可觀測（C 僅觀測 x₀+x₁，x₂ 不耦合至 x₀, x₁）
  let s = OpenSys(
    ns=3,
    ni=1,
    no=1,
    a=[0.5, 0.2, 0.0, 0.0, 0.4, 0.0, 0.3, -0.1, 0.9],
    b=[1.0, 0.5, 2.0],
    c=[1.0, 1.0, 0.0],
    d=[0.25],
  )
  let obs = opensys_observability(s)
  let (_, qk) = @markov.orth_factor(obs)
  let qqt = @markov.matmul(qk, @markov.transpose(qk))
  let e_orth = @markov.max_diff(qqt, @markov.idn(qk.rows))
  let smin = opensys_minimize(s)
  let h1 = opensys_impulse(s, 6)
  let h2 = opensys_impulse(smin, 6)
  let mut e_imp = 0.0
  for k in 0..<6 {
    let e = @markov.max_diff(h1[k], h2[k])
    e_imp = @markov.max_err(e_imp, e)
  }
  e_orth < 1.0e-10 && e_imp < 1.0e-11 && smin.ns == 2
}

///|
/// [對偶空間] Kalman 可控–可觀測對偶：Obs(s†) = Ctrl(s)ᵀ 且 h_{s†}(k) = h_s(k)ᵀ。
pub fn odsys_dual_check() -> Bool {
  let s = OpenSys(
    ns=2,
    ni=2,
    no=1,
    a=[0.6, 0.1, -0.2, 0.5],
    b=[1.0, 0.3, -0.4, 0.8],
    c=[0.7, -0.5],
    d=[0.2, 0.4],
  )
  let sd = opensys_dual(s)
  let e_mat = @markov.max_diff(
    opensys_observability(sd),
    @markov.transpose(opensys_controllability(s)),
  )
  let h1 = opensys_impulse(s, 5)
  let h2 = opensys_impulse(sd, 5)
  let mut e_h = 0.0
  for k in 0..<5 {
    let e = @markov.max_diff(h2[k], @markov.transpose(h1[k]))
    e_h = @markov.max_err(e_h, e)
  }
  e_mat < 1.0e-12 && e_h < 1.0e-12
}

///|
/// [商空間] 極小實現演算法將 3 態（含不可觀測核）壓縮至 2 態，對任意輸入流行為誤差 = 0。
pub fn odsys_quot_check() -> Bool {
  let s = OpenSys(
    ns=3,
    ni=1,
    no=1,
    a=[0.5, 0.2, 0.0, 0.0, 0.4, 0.0, 0.3, -0.1, 0.9],
    b=[1.0, 0.5, 2.0],
    c=[1.0, 1.0, 0.0],
    d=[0.25],
  )
  let smin = opensys_minimize(s)
  let us = [[1.0], [-0.5], [0.8], [0.2], [-1.2], [0.4]]
  let y1 = behavior(s, [0.0, 0.0, 0.0], us)
  let y2 = behavior(smin, Array::make(smin.ns, 0.0), us)
  smin.ns < s.ns && stream_max_diff(y1, y2) < 1.0e-11
}
