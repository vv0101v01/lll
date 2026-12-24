///|
/// ---------------- 範疇5.5：多項式函子與依賴透鏡範疇（Poly）----------------
/// 實作結構（Spivak / Myers 多項式函子系統理論）：
///   1) 多項式函子 `Poly`：`p(y) = Σ_{i ∈ p(1)} y^{p[i]}`，配備
///      - 複合單範疇結構 `(Poly, ∘, y)`（`poly_compose`, `poly_unit`）
///      - Dirichlet 並聯張量 `(Poly, ⊗, y)`（`poly_tensor`：介面平行接線）
///   2) 真正的 **Poly** 態射 = 依賴雙向透鏡 `PolyLens`：
///      `φ = (φ₁ : p(1) → q(1),  φ♯_i : q[φ₁(i)] → p[i])`
///      （前向映位置、反向拉回方向——與範疇2 雙向透鏡同源！）；
///   3) Yoneda 自然變換 `poly_lens_apply`：`φ : p → q` 誘導容器映射 `p(X) → q(X)`；
///   4) 範疇2 橋接 `poly_lens_to_dynlens`：將單項式餘代數透鏡 `S·y^S → O·y^I`
///      直接編譯為範疇2 `@optics.DynLens`（連結 Poly 與 NTF 動態透鏡）。
///
/// 定理：
///   T5-poly-1 複合結合律與單位律：(p∘q)∘r ≃ p∘(q∘r)、p∘y ≃ p ≃ y∘p。
///   T5-poly-2 函子律：map id = id、map (g∘f) = (map g)∘(map f)。
///   T5-poly-3 Dirichlet 張量結合與交換律：(p⊗q)⊗r ≃ p⊗(q⊗r)、p⊗q ≃ q⊗p。
///   T5-poly-4 PolyLens 範疇律與 Yoneda 函子性：apply(ψ∘φ) = apply(ψ)∘apply(φ)。
///   T5-poly-5 範疇2↔5 橋接：單項式 PolyLens 編譯為 `@optics.DynLens` 保觀測與更新語意。

///|
#derive(Eq, Debug)
pub struct Poly {
  arity : Array[Int32]
  res : Bool // 單位律判定（建構時預計算）
}

///|
/// 單位律的陣列級判定：複合與同構都只看元數陣列，
/// 不經 `Poly` 建構（否則預計算會遞迴觸發自身）。
fn poly_unit_law(arity : Array[Int32]) -> Bool {
  let sorted = (xs : Array[Int32]) => {
    let out = [ for a in xs => a ]
    out.sort()
    out
  }
  let mul = (a : Array[Int32], b : Array[Int32]) => {
    let out : Array[Int32] = []
    for x in a {
      for y in b {
        out.push(x + y)
      }
    }
    out
  }
  let pow = (q : Array[Int32], d : Int32) => {
    let mut acc : Array[Int32] = [0]
    if d != 0 {
      acc = q
      for _ in 1..<d {
        acc = mul(acc, q)
      }
    }
    acc
  }
  let compose = (p : Array[Int32], q : Array[Int32]) => {
    let out : Array[Int32] = []
    for d in p {
      for a in pow(q, d) {
        out.push(a)
      }
    }
    out
  }
  sorted(compose(arity, [1])) == sorted(arity) &&
  sorted(compose([1], arity)) == sorted(arity)
}

///|
/// 以陣列建 `Poly` 並預計算單位律（所有建構路徑共用）。
fn poly_raw(arity : Array[Int32]) -> Poly {
  { arity, res: poly_unit_law(arity), }
}

///|
/// 建構多項式函子（要求至少 1 項且各項元數 ≥ 0）。
pub fn Poly::Poly(arity : Array[Int32]) -> Poly {
  guard arity.length() >= 1 else { abort("Poly: empty polynomial") }
  for a in arity {
    guard a >= 0 else { abort("Poly: negative arity") }
  }
  poly_raw([ for a in arity => a ])
}

///|
/// 單位多項式 y（單項、元數 1）。
pub fn poly_unit() -> Poly {
  poly_raw([1])
}

///|
/// 遞增排序之元數多重集（作為多項式同構正準型）。
pub fn poly_arity_sorted(p : Poly) -> Array[Int32] {
  let out = [ for a in p.arity => a ]
  out.sort()
  out
}

///|
/// 多項式同構判定（元數多重集相等）。
pub fn poly_equiv(p : Poly, q : Poly) -> Bool {
  poly_arity_sorted(p) == poly_arity_sorted(q)
}

///|
/// 兩多項式之點乘積（指數相加，用於展開 (q(y))^d）。
fn poly_mul(a : Poly, b : Poly) -> Poly {
  let out : Array[Int32] = []
  for x in a.arity {
    for y in b.arity {
      out.push(x + y)
    }
  }
  poly_raw(out)
}

///|
/// 多項式冪 q^d（d ≥ 0；d = 0 為常數多項式 1 = y^0）。
fn poly_pow(q : Poly, d : Int32) -> Poly {
  if d == 0 {
    return poly_raw([0])
  }
  let mut acc = q
  for _ in 1..<d {
    acc = poly_mul(acc, q)
  }
  acc
}

///|
/// 多項式複合 (p ∘ q)(y) = Σ_i (q(y))^{p[i]}。
pub fn poly_compose(p : Poly, q : Poly) -> Poly {
  let out : Array[Int32] = []
  for d in p.arity {
    let term = poly_pow(q, d)
    for a in term.arity {
      out.push(a)
    }
  }
  poly_raw(out)
}

///|
/// Dirichlet 張量積 (p ⊗ q)(y) = Σ_{i,j} y^{p[i]·q[j]}（並聯系統介面）。
pub fn poly_tensor(p : Poly, q : Poly) -> Poly {
  let out : Array[Int32] = []
  for a in p.arity {
    for b in q.arity {
      out.push(a * b)
    }
  }
  poly_raw(out)
}

///|
/// 多項式函子在值容器上的映射 p(f)。
pub fn poly_map(
  p : Poly,
  xs : Array[Array[Double]],
  f : (Double) -> Double,
) -> Array[Array[Double]] {
  guard xs.length() == p.arity.length() else {
    abort("poly_map: shape mismatch")
  }
  [
    for i in 0..<p.arity.length() => {
      guard xs[i].length() == p.arity[i] else {
        abort("poly_map: arity mismatch")
      }
      [
        for v in xs[i] => f(v)
      ]
    }
  ]
}

///|
/// T5-poly-2(a) 單位映射殘差：‖p(id)(x) − x‖。
pub fn poly_map_id_residual(p : Poly, xs : Array[Array[Double]]) -> Double {
  stream_max_diff(poly_map(p, xs, fn(v) { v }), xs)
}

///|
/// T5-poly-2(b) 複合映射殘差：‖p(g∘f)(x) − p(g)(p(f)(x))‖。
pub fn poly_map_compose_residual(
  p : Poly,
  xs : Array[Array[Double]],
  f : (Double) -> Double,
  g : (Double) -> Double,
) -> Double {
  let lhs = poly_map(p, xs, fn(v) { g(f(v)) })
  let rhs = poly_map(p, poly_map(p, xs, f), g)
  stream_max_diff(lhs, rhs)
}

///|
/// ---------------- Poly 依賴雙向透鏡（PolyLens）----------------
/// 多項式態射 φ : src → dst，由兩部分組成：
///   - `on_pos : src(1) → dst(1)`（前向位置映射）
///   - `on_dir[i] : dst[on_pos[i]] → src[i]`（反向方向拉回）
#derive(Eq, Debug)
pub struct PolyLens {
  src : Poly
  dst : Poly
  on_pos : Array[Int32]
  on_dir : Array[Array[Int32]]
}

///|
/// 建構並校驗依賴透鏡 `PolyLens`。
pub fn PolyLens::PolyLens(
  src~ : Poly,
  dst~ : Poly,
  on_pos~ : Array[Int32],
  on_dir~ : Array[Array[Int32]],
) -> PolyLens {
  let n = src.arity.length()
  let m = dst.arity.length()
  guard on_pos.length() == n && on_dir.length() == n else {
    abort("PolyLens: length mismatch with src positions")
  }
  for i in 0..<n {
    let q_pos = on_pos[i]
    guard q_pos >= 0 && q_pos < m else {
      abort("PolyLens: on_pos out of range")
    }
    let dirs = on_dir[i]
    guard dirs.length() == dst.arity[q_pos] else {
      abort("PolyLens: on_dir length != dst arity")
    }
    for d in dirs {
      guard d >= 0 && d < src.arity[i] else {
        abort("PolyLens: direction index out of src arity")
      }
    }
  }
  PolyLens::{
    src,
    dst,
    on_pos: [
      for x in on_pos => x
    ],
    on_dir: [
      for row in on_dir => [ for x in row => x ]
    ],
  }
}

///|
/// 單位透鏡 `id_p : p → p`。
pub fn poly_lens_id(p : Poly) -> PolyLens {
  let n = p.arity.length()
  PolyLens(
    src=p,
    dst=p,
    on_pos=[ for i in 0..<n => i ],
    on_dir=[ for i in 0..<n => [ for d in 0..<p.arity[i] => d ] ],
  )
}

///|
/// 透鏡複合 `psi ∘ phi : p → r`（先 `phi : p → q` 後 `psi : q → r`）：
///   on_pos(i) = psi.on_pos[phi.on_pos[i]]
///   on_dir(i)(d) = phi.on_dir[i][psi.on_dir[phi.on_pos[i]][d]]（反向拉回！）
pub fn poly_lens_compose(phi : PolyLens, psi : PolyLens) -> PolyLens {
  guard phi.dst == psi.src else {
    abort("poly_lens_compose: phi.dst != psi.src")
  }
  let n = phi.src.arity.length()
  let on_pos = [ for i in 0..<n => psi.on_pos[phi.on_pos[i]] ]
  let on_dir = [
    for i in 0..<n => {
      let mid = phi.on_pos[i]
      [
        for d in psi.on_dir[mid] => phi.on_dir[i][d]
      ]
    }
  ]
  PolyLens(src=phi.src, dst=psi.dst, on_pos~, on_dir~)
}

///|
/// Yoneda 自然變換：`phi : p → q` 作用於容器元素 `(pos, vals) ∈ p(ℝ)`，
/// 回傳 `(phi.on_pos[pos], [vals[phi.on_dir[pos][d]]]) ∈ q(ℝ)`。
pub fn poly_lens_apply(
  phi : PolyLens,
  pos : Int32,
  vals : Array[Double],
) -> (Int32, Array[Double]) {
  guard pos >= 0 && pos < phi.src.arity.length() else {
    abort("poly_lens_apply: pos out of range")
  }
  guard vals.length() == phi.src.arity[pos] else {
    abort("poly_lens_apply: vals length != src arity")
  }
  let out_pos = phi.on_pos[pos]
  let out_vals = [ for d in phi.on_dir[pos] => vals[d] ]
  (out_pos, out_vals)
}

///|
/// T5-poly-4(a) PolyLens 結合律殘差（0.0 = 精確相等；1.0 = 不等）。
pub fn poly_lens_assoc_residual(
  f : PolyLens,
  g : PolyLens,
  h : PolyLens,
) -> Double {
  let lhs = poly_lens_compose(poly_lens_compose(f, g), h)
  let rhs = poly_lens_compose(f, poly_lens_compose(g, h))
  if lhs == rhs {
    0.0
  } else {
    1.0
  }
}

///|
/// T5-poly-4(b) Yoneda 函子性殘差：apply(ψ∘φ)(pos, vals) == apply(ψ)(apply(φ)(pos, vals))。
pub fn poly_lens_yoneda_residual(
  phi : PolyLens,
  psi : PolyLens,
  pos : Int32,
  vals : Array[Double],
) -> Double {
  let comp = poly_lens_compose(phi, psi)
  let (p1, v1) = poly_lens_apply(comp, pos, vals)
  let (pm, vm) = poly_lens_apply(phi, pos, vals)
  let (p2, v2) = poly_lens_apply(psi, pm, vm)
  if p1 != p2 {
    return 1.0
  }
  vec_max_diff(v1, v2)
}

///|
/// ---------------- 範疇2 ↔ 範疇5 橋接：PolyLens ↦ @optics.DynLens ----------------
/// 單項式狀態餘代數 `phi : S·y^S → O·y^O`（`src = [S, ..., S]`、`dst = [O, ..., O]`）
/// 直接定義確定性有限動態透鏡 `@optics.DynLens`：
///   - `obs(s) = phi.on_pos[s]`（觀測核 `S → O`）
///   - `put(s, y) = phi.on_dir[s][y]`（反向狀態更新核 `S×O → S`）
///   - `step(s) = put(s, obs(s))`（自主一步轉移核 `S → S`）
pub fn poly_lens_to_dynlens(phi : PolyLens) -> @optics.DynLens {
  let s = phi.src.arity.length()
  let o = phi.dst.arity.length()
  for a in phi.src.arity {
    guard a == s else {
      abort("poly_lens_to_dynlens: src must be monomial S·y^S")
    }
  }
  for b in phi.dst.arity {
    guard b == o else {
      abort("poly_lens_to_dynlens: dst must be monomial O·y^O")
    }
  }
  let obs_k = @markov.Kernel(rows=s, cols=o, fn(st, y) {
    if y == phi.on_pos[st] {
      1.0
    } else {
      0.0
    }
  })
  let put_k = @markov.Kernel(rows=s * o, cols=s, fn(r, next_s) {
    let st = r / o
    let y = r % o
    if next_s == phi.on_dir[st][y] {
      1.0
    } else {
      0.0
    }
  })
  let step_k = @markov.Kernel(rows=s, cols=s, fn(st, next_s) {
    let y = phi.on_pos[st]
    if next_s == phi.on_dir[st][y] {
      1.0
    } else {
      0.0
    }
  })
  @optics.DynLens(get=obs_k, put=put_k, step=step_k)
}

///|
/// T5-poly-5 橋接殘差：對合法雙向透鏡（滿足 GetPut/PutGet/PutPut 之單項式 PolyLens），
/// 編譯為範疇2 `@optics.DynLens` 後三律殘差 `dyn_law_max == 0`。
pub fn poly_to_dynlens_bridge_residual(phi : PolyLens) -> Double {
  @optics.dyn_law_max(poly_lens_to_dynlens(phi))
}
