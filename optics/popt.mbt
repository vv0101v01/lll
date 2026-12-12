///|
/// ---------------- 範疇2：參數化光學（parameterized optics） ----------------
/// get : S×P → A；put : S×P×A → S×P（參數隨 put 演化 = 記憶）。
/// 定理：
///   T2-po-1 三律（以 S×P 為狀態的透鏡律，含參數位）。
///   T2-po-2 重參數化保律：參數同構 u : P≅P′ 光學化後三律殘差不變。

///|
pub(all) struct ParamLens {
  s : Int32
  a : Int32
  p : Int32
  get : @markov.Kernel // (s*p) → a
  put : @markov.Kernel // (s*p*a) → (s*p)
}

///|
pub fn mk_popt(
  s : Int32,
  a : Int32,
  p : Int32,
  get : @markov.Kernel,
  put : @markov.Kernel,
) -> ParamLens {
  if s < 1 ||
    a < 1 ||
    p < 1 ||
    get.rows != s * p ||
    get.cols != a ||
    put.rows != s * p * a ||
    put.cols != s * p {
    abort("mk_popt: shape mismatch ((s*p)→a, (s*p*a)→(s*p))")
  }
  ParamLens::{ s, a, p, get, put, }
}

///|
/// GetPut 殘差：‖put∘⟨id, get⟩ − id_{S×P}‖。
pub fn p_law_getput(l : ParamLens) -> Double {
  let st = l.s * l.p
  @markov.max_diff(
    @markov.compose(l.put, @markov.pair(@markov.idn(st), l.get)),
    @markov.idn(st),
  )
}

///|
fn proj_a(l : ParamLens) -> @markov.Kernel {
  // (s*p*a) → a：π = r % a
  @markov.mk_kernel(l.s * l.p * l.a, l.a, fn(r, c) {
    if c == r % l.a {
      1.0
    } else {
      0.0
    }
  })
}

///|
/// PutGet 殘差：‖get∘put − π_A‖。
pub fn p_law_putget(l : ParamLens) -> Double {
  @markov.max_diff(@markov.compose(l.get, l.put), proj_a(l))
}

///|
/// PutPut 殘差：put(put(x, a₁), a₂) = put(x, a₂)（x = (s,p)）。
pub fn p_law_putput(l : ParamLens) -> Double {
  let st = l.s * l.p
  let a = l.a
  // keep1 : (st×a)×a → st×a（丟 a₂）
  let keep1 = @markov.mk_kernel(st * a * a, st * a, fn(r, c) {
    if c == r / a {
      1.0
    } else {
      0.0
    }
  })
  let m1 = @markov.compose(l.put, keep1) // ((st×a)×a) → st
  // π_{a₂}
  let get_a2 = @markov.mk_kernel(st * a * a, a, fn(r, c) {
    if c == r % a {
      1.0
    } else {
      0.0
    }
  })
  let r1 = @markov.compose(l.put, @markov.pair(m1, get_a2))
  // keep2 : (st×a)×a → st×a（保留 (x, a₂)）
  let keep2 = @markov.mk_kernel(st * a * a, st * a, fn(r, c) {
    if c == r / (a * a) * a + r % a {
      1.0
    } else {
      0.0
    }
  })
  let r2 = @markov.compose(l.put, keep2)
  @markov.max_diff(r1, r2)
}

///|
/// 三律殘差最大值（0 ⇔ 合法）。
pub fn popt_law_max(l : ParamLens) -> Double {
  let x = p_law_getput(l)
  let y = p_law_putget(l)
  let z = p_law_putput(l)
  let m = if x > y { x } else { y }
  if m > z {
    m
  } else {
    z
  }
}

///|
/// 重參數化：u : P≅P′（與其逆），get′ = get∘(id⊗u)、put′ = (id⊗u⁻¹)∘put∘(id⊗u⊗id)。
pub fn repar_popt(
  u : @markov.Kernel,
  uinv : @markov.Kernel,
  l : ParamLens,
) -> ParamLens {
  if !@markov.is_stochastic_iso(u) || u.rows != l.p || u.cols != l.p {
    abort("repar_popt: u must be a permutation of P")
  }
  if @markov.max_diff(@markov.compose(uinv, u), @markov.idn(l.p)) > 1.0e-9 {
    abort("repar_popt: uinv must invert u")
  }
  let pp = l.p
  let get2 = @markov.compose(l.get, @markov.tensor(@markov.idn(l.s), u)) // (s*p')→a
  // pre : (s*p'*a) → (s*p*a)：以 u 推進 p
  let pre = @markov.mk_kernel(l.s * pp * l.a, l.s * pp * l.a, fn(r, c) {
    let s1 = r / (pp * l.a)
    let p1 = r / l.a % pp
    let a1 = r % l.a
    let s2 = c / (pp * l.a)
    let p2 = c / l.a % pp
    let a2 = c % l.a
    if s1 == s2 && a1 == a2 {
      @markov.at(u, p1, p2)
    } else {
      0.0
    }
  })
  let post = @markov.mk_kernel(l.s * pp, l.s * pp, fn(r, c) {
    let s1 = r / pp
    let p1 = r % pp
    let s2 = c / pp
    let p2 = c % pp
    if s1 == s2 {
      @markov.at(uinv, p1, p2)
    } else {
      0.0
    }
  })
  let put2 = @markov.compose(post, @markov.compose(l.put, pre))
  mk_popt(l.s, l.a, pp, get2, put2)
}
