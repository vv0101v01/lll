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
  let a = @markov.law_lens_getput(l)
  let b = @markov.law_lens_putget(l)
  let c = @markov.law_lens_putput(l)
  let m = if a > b { a } else { b }
  if m > c {
    m
  } else {
    c
  }
}
