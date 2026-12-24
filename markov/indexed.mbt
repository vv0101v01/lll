///|
/// 狀態索引範疇（fiberwise / indexed category）與貝氏透鏡。
/// (i)  以有限指標 I 索引的纖維態射：逐點合成；單位、結合律逐纖維化歸 (A1)
///      （T-idx-1：索引範疇函子性）。
/// (ii) 貝氏透鏡 Lens = (get : S→A, put : S×A→S) 與三定律：
///        L1 GetPut  put∘⟨id,get⟩ = id_S
///        L2 PutGet  get∘put = π₂
///        L3 PutPut  put∘⟨put∘π₁₂,π₃⟩ = put∘π₁₃
///      定理：
///        T-lens-1 典範投影透鏡（S = A×R）三律皆成立（良行為透鏡）。
///        T-lens-2 後驗式貝氏透鏡違反 L1（更新遺忘隱狀態，殘差 > 0）。
///        T-lens-3 【更新定理】後驗式透鏡滿足 L2 ⟺ 觀測無噪
///                （無噪時 O∘後驗 = δ_a；有噪時 = 預測分佈 ≠ δ_a）。

///|
pub struct FiberMap {
  ks : Array[Kernel] // ks[i] : A_i → B_i
}

///|
/// 以逐纖維核建構（索引集非空）。
pub fn FiberMap::FiberMap(ks : Array[Kernel]) -> FiberMap {
  if ks.length() < 1 {
    abort("FiberMap: index set must be non-empty")
  }
  { ks, }
}

///|
/// 單位纖維映射（逐點 id）。
pub fn fiber_id(src : Array[Int32]) -> FiberMap {
  FiberMap(Array::makei(src.length(), fn(i) { idn(src[i]) }))
}

///|
/// 逐點合成 g ∘ f（形狀逐纖維檢查）。
pub fn fiber_seq(f : FiberMap, g : FiberMap) -> FiberMap {
  if f.ks.length() != g.ks.length() {
    abort("fiber_seq: index sets must match")
  }
  let ks = Array::makei(f.ks.length(), fn(i) {
    if f.ks[i].cols != g.ks[i].rows {
      abort("fiber_seq: fiber shape mismatch")
    }
    compose(g.ks[i], f.ks[i])
  })
  FiberMap(ks)
}

///|
/// 纖維映射間最大差距（逐纖維 law 殘差的聚合）。
pub fn fiber_max_diff(a : FiberMap, b : FiberMap) -> Double {
  if a.ks.length() != b.ks.length() {
    return 1.0 / 0.0
  }
  let mut d = 0.0
  for i in 0..<a.ks.length() {
    let e = max_diff(a.ks[i], b.ks[i])
    d = max_err(d, e)
  }
  d
}

///|
pub struct Lens {
  s : Int32 // |S|
  a : Int32 // |A|
  get : Kernel // S → A
  put : Kernel // S×A → S
  res : Double // 三律殘差（建構時預計算）
}

///|
pub fn Lens::Lens(get~ : Kernel, put~ : Kernel) -> Lens {
  let s = get.rows
  let a = get.cols
  if put.rows != s * a || put.cols != s {
    abort("Lens: put must be S×A → S for get : S → A")
  }
  let l : Lens = { s, a, get, put, res: 0.0 }
  { ..l, res: lens_res(l), }
}

///|
/// 三律殘差（只讀 s、a、get、put；供建構子預計算與獨立重算）。
fn lens_res(l : Lens) -> Double {
  max_err(
    law_lens_getput(l),
    max_err(law_lens_putget(l), law_lens_putput(l)),
  )
}

///|
/// L1 殘差：‖put∘⟨id,get⟩ − id_S‖。
pub fn law_lens_getput(l : Lens) -> Double {
  max_diff(compose(l.put, pair(idn(l.s), l.get)), idn(l.s))
}

///|
/// L2 殘差：‖get∘put − π₂‖。
pub fn law_lens_putget(l : Lens) -> Double {
  max_diff(compose(l.get, l.put), snd(l.s, l.a))
}

///|
/// L3 殘差：put(put(s,a₁),a₂) 與 put(s,a₂) 之差（於 S×A×A 上）。
pub fn law_lens_putput(l : Lens) -> Double {
  let sa = l.s * l.a
  let saa = sa * l.a
  // π₁₂：保留 (s, a₁)
  let keep1 = Kernel(rows=saa, cols=sa, fn(r, c) {
    if c == r / l.a {
      1.0
    } else {
      0.0
    }
  })
  // π₁₃：保留 (s, a₂)
  let keep2 = Kernel(rows=saa, cols=sa, fn(r, c) {
    if c == r / (l.a * l.a) * l.a + r % l.a {
      1.0
    } else {
      0.0
    }
  })
  // π₃：取 a₂（one-hot）
  let get_a2 = Kernel(rows=saa, cols=l.a, fn(r, c) {
    if c == r % l.a {
      1.0
    } else {
      0.0
    }
  })
  let r1 = compose(l.put, pair(compose(l.put, keep1), get_a2))
  let r2 = compose(l.put, keep2)
  max_diff(r1, r2)
}

///|
/// 典範良行為透鏡：S = A×R，get = π_A，put((a,r),a') = (a',r)。
pub fn projection_lens(a : Int32, r : Int32) -> Lens {
  let s = a * r
  let get = fst(a, r)
  let put = Kernel(rows=s * a, cols=s, fn(row, c) {
    let sa = row / a // s 索引 = a₀·r + r₀
    let a1 = row % a
    let r0 = sa % r
    if c == a1 * r + r0 {
      1.0
    } else {
      0.0
    }
  })
  Lens(get~, put~)
}

///|
/// 貝氏（後驗）透鏡：get = 觀測核 O : S→A；put(s,a) = 後驗 P(·|a)（先驗 μ）。
/// 後驗與 s 無關（忘卻當前狀態）——此結構恰刻畫「貝氏更新非良行為透鏡」。
pub fn bayes_lens(o : Kernel, mu : Dist) -> Lens {
  if mu.rows != 1 || mu.cols != o.rows {
    abort("bayes_lens: prior must be a Dist on S")
  }
  let post = bayes(o, mu) // A → S
  let put = Kernel(rows=o.rows * o.cols, cols=o.rows, fn(row, sp) {
    at(post, row % o.cols, sp)
  })
  Lens(get=o, put~)
}
