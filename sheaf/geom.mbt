///|
/// ---------------- 範疇4：幾何態射——拉回與前推 ----------------
/// 閉包含 i : A ↪ X（A ⊆ X 為子遮罩）誘導層態射：
///   拉回 i*（逆像）： (i*F)(U) = F(U)（U ⊆ A；截面本身）。
///   前推 i_*（直接像）： (i_*G)(V) = G(V ∩ A)。
/// 伴隨 i* ⊣ i_*：單位 η_V : s ↦ s|_{V∩A}；餘單位 ε_U : t ↦ t（恆等）。
/// 定理：
///   T4-geo-pull-1 拉回函子性：限制交換（i* 保限制、保恆等）。
///   T4-geo-push-1 前推 + 餘單位恆等：i*(i_*t) = t；單位自然：
///           res∘η = η∘res（三角恆等於 ε = id 時退化為單位自然性）。

///|
/// 拉回：U ⊆ A 上截面 → 自身（校驗支撐後回傳同值副本，保持純值語意）。
pub fn pullback(
  s : Array[Double],
  mask_a : Int32,
  mask_u : Int32,
) -> Array[Double] {
  if (mask_a | mask_u) != mask_a {
    abort("pullback: U must be inside A")
  }
  // i*F(U) = F(U)：校驗支撐後原樣回傳（複製以保持純值語意）
  if !fn_valid(s, mask_u) {
    abort("pullback: section not supported on U")
  }
  Array::makei(s.length(), fn(x) { s[x] })
}

///|
/// 前推：V 上截面（可超出 A）→ V∩A 上截面（限制到 A）。
pub fn pushforward(
  s : Array[Double],
  mask_a : Int32,
  mask_v : Int32,
) -> Array[Double] {
  fn_restrict(s, mask_v, mask_v & mask_a)
}

///|
/// T4-geo-pull-1 殘差：拉回與限制交換 —— i*(res s) = res(i*s)。
pub fn pullback_natural_residual(
  s : Array[Double],
  mask_a : Int32,
  mask_u : Int32,
  mask_w : Int32,
) -> Double {
  // W ⊆ U ⊆ A
  let left = pullback(fn_restrict(s, mask_u, mask_w), mask_a, mask_w)
  let right = fn_restrict(pullback(s, mask_a, mask_u), mask_u, mask_w)
  let mut mx = 0.0
  for i in 0..<s.length() {
    let d = (left[i] - right[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}

///|
/// T4-geo-push-1：餘單位 i*(i_*t) = t（t 為 A 上截面）。
pub fn counit_identity(t : Array[Double], mask_a : Int32) -> Bool {
  let pushed = pushforward(t, mask_a, mask_a) // V = A
  let back = pullback(pushed, mask_a, mask_a)
  fn_eq(back, t)
}

///|
/// T4-geo-push-1(2)：單位自然——η_V(res s) = res(η_{V'} s)（V' ⊆ V）。
pub fn unit_natural_residual(
  s : Array[Double],
  mask_a : Int32,
  mask_v : Int32,
  mask_vp : Int32,
) -> Double {
  // η_V(s) = s|_{V∩A}
  let left = pushforward(fn_restrict(s, mask_v, mask_vp), mask_a, mask_vp)
  let right = fn_restrict(
    pushforward(s, mask_a, mask_v),
    mask_v & mask_a,
    mask_vp & mask_a,
  )
  let mut mx = 0.0
  for i in 0..<s.length() {
    let d = (left[i] - right[i]).abs()
    if d > mx || d.is_nan() {
      mx = d
    }
  }
  mx
}
