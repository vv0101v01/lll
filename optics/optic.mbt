///|
/// ---------------- 範疇2：單態光學 / 雙向光學 ----------------
/// 單態光學（view/mono optic）：get : S→A（只讀）。
/// 雙向光學 = 範疇1 的 Lens（get + put，三律）。
/// 定理：
///   T2-op-1 單態光學垂直合成結合（函子性）。
///   T2-op-2 雙向光學垂直合成封閉：兩個合法 lens 合成仍合法（get、put 公式如檔頭）。
///   T2-op-3 忘卻函子：lens → mono 保 get、保合成。

///|
pub(all) struct MonoOptic {
  s : Int32
  a : Int32
  get : @markov.Kernel // s→a
}

///|
pub fn mk_mono(s : Int32, a : Int32, get : @markov.Kernel) -> MonoOptic {
  if s < 1 || a < 1 || get.rows != s || get.cols != a {
    abort("mk_mono: get must be s→a")
  }
  MonoOptic::{ s, a, get, }
}

///|
/// 忽卻 put：雙向 → 單態。
pub fn mono_of(l : @markov.Lens) -> MonoOptic {
  mk_mono(l.s, l.a, l.get)
}

///|
/// 單態光學垂直合成：先 p 後 q（p : S→A，q : A→B）。
pub fn comp_mono(p : MonoOptic, q : MonoOptic) -> MonoOptic {
  if p.a != q.s {
    abort("comp_mono: p.a must equal q.s")
  }
  mk_mono(p.s, q.a, @markov.compose(q.get, p.get))
}

///|
/// 雙向光學垂直合成（要求 get 確定，值級公式 well-defined）：
///   get(s) = g₂(g₁(s))
///   put(s, b) = Σ_{a,a'} g₁(s,a)·put₂(a,b,a')·put₁(s,a',s')
/// （確定 get 下即 put₁(s, put₂(g₁(s), b))。）
pub fn comp_lens(l1 : @markov.Lens, l2 : @markov.Lens) -> @markov.Lens {
  if l1.a != l2.s {
    abort("comp_lens: l1.a must equal l2.s")
  }
  if !@markov.is_deterministic(l1.get) || !@markov.is_deterministic(l2.get) {
    abort("comp_lens: both gets must be deterministic")
  }
  let get = @markov.compose(l2.get, l1.get)
  let put = @markov.mk_kernel(l1.s * l2.a, l1.s, fn(r, c) {
    let s = r / l2.a
    let b = r % l2.a
    let mut acc = 0.0
    for a in 0..<l1.a {
      let g1 = @markov.at(l1.get, s, a)
      if g1 > 0.0 {
        for ap in 0..<l1.a {
          let p2 = @markov.at(l2.put, a * l2.a + b, ap)
          if p2 > 0.0 {
            acc = acc + g1 * p2 * @markov.at(l1.put, s * l1.a + ap, c)
          }
        }
      }
    }
    acc
  })
  @markov.mk_lens(l1.s, l2.a, get, put)
}

///|
/// 合成透鏡三律殘差的最大值（0 ⇔ 合法）。
pub fn lens_law_max(l : @markov.Lens) -> Double {
  max3(
    @markov.law_lens_getput(l),
    @markov.law_lens_putget(l),
    @markov.law_lens_putput(l),
  )
}

///|
/// 三殘差取最大（包內共用：lens/dyn/popt 三律彙總）。
fn max3(a : Double, b : Double, c : Double) -> Double {
  let mut m = a
  for x in [b, c] {
    if x > m || x.is_nan() {
      m = x
    }
  }
  m
}

///|
/// π_last：rows → cols，r ↦ r % cols（觀測位/參數位射影核；包內共用）。
fn proj_last(rows : Int32, cols : Int32) -> @markov.Kernel {
  if rows < 1 || cols < 1 || rows % cols != 0 {
    abort("proj_last: rows must be a positive multiple of cols")
  }
  @markov.mk_kernel(rows, cols, fn(r, c) {
    if c == r % cols {
      1.0
    } else {
      0.0
    }
  })
}

///|
/// GetPut 殘差（裸組件版）：put∘⟨id_st, get⟩ = id_st；
/// put : (st×a)→st、get : st→a（dyn/popt 共用）。
fn getput_residual(
  put : @markov.Kernel,
  get : @markov.Kernel,
  st : Int32,
) -> Double {
  if put.rows != st * get.cols || put.cols != st || get.rows != st {
    abort("getput_residual: shape mismatch")
  }
  @markov.max_diff(
    @markov.compose(put, @markov.pair(@markov.idn(st), get)),
    @markov.idn(st),
  )
}

///|
/// PutGet 殘差（裸組件版）：get∘put = π_a。
fn putget_residual(
  put : @markov.Kernel,
  get : @markov.Kernel,
  st : Int32,
  a : Int32,
) -> Double {
  if put.rows != st * a || put.cols != st || get.rows != st || get.cols != a {
    abort("putget_residual: shape mismatch")
  }
  @markov.max_diff(@markov.compose(get, put), proj_last(st * a, a))
}

///|
/// PutPut 殘差（裸 put 核版）：put(put(x,a₁),a₂) = put(x,a₂)，
/// put : (st×a)→st（dyn/reopen/popt 三處共用同一 kernel 組裝式）。
fn putput_residual(put : @markov.Kernel, st : Int32, a : Int32) -> Double {
  if put.rows != st * a || put.cols != st || st < 1 || a < 1 {
    abort("putput_residual: shape mismatch")
  }
  // keep1 : (st×a)×a → st×a（丟 a₂）
  let keep1 = @markov.mk_kernel(st * a * a, st * a, fn(r, c) {
    if c == r / a {
      1.0
    } else {
      0.0
    }
  })
  let m1 = @markov.compose(put, keep1) // ((st×a)×a) → st
  let ga2 = proj_last(st * a * a, a)
  let r1 = @markov.compose(put, @markov.pair(m1, ga2))
  // keep2 : (st×a)×a → st×a（保留 (x, a₂)）
  let keep2 = @markov.mk_kernel(st * a * a, st * a, fn(r, c) {
    if c == r / (a * a) * a + r % a {
      1.0
    } else {
      0.0
    }
  })
  let r2 = @markov.compose(put, keep2)
  @markov.max_diff(r1, r2)
}
