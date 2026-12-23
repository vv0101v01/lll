///|
/// ---------------- 範疇2：格羅滕迪克構造與透鏡 ----------------
/// 纖維光學族 {L_i : S_i → A}（值型常值 a）之總空間：
///     ∫L : (Σ_i S_i) → A，put 留在同纖維（射影纖維化）。
/// 定理：
///   T2-gr-1 結構映射：總 get 在纖維 i 上的切片 = L_i.get。
///   T2-gr-2 標籤射影：∫(id 族) = 標籤射影型透鏡（get 投到局部值、put 留同纖維）；
///           合成交換僅於單纖維有定義（合成封閉見 T2-op-2 / T2-sx-1）。
///   T2-gr-3 律保持：∫L 合法 ⟺ 各纖維合法（雙向）。

///|
/// 前綴和：prefix[i] = Σ_{j<i} s[j]，長度 n+1。
pub fn groth_prefix(fl : FiberLens) -> Array[Int32] {
  let n = fl.s.length()
  let out = Array::make(n + 1, 0)
  for i in 0..<n {
    out[i + 1] = out[i] + fl.s[i]
  }
  out
}

///|
fn groth_fiber_of(prefix : Array[Int32], r : Int32) -> Int32 {
  // 最大 i 使 prefix[i] <= r
  let mut i = 0
  while i + 1 < prefix.length() && prefix[i + 1] <= r {
    i = i + 1
  }
  i
}

///|
/// 總空間透鏡 ∫L：Σ S → A（要求各纖維 a 相同）。
pub fn groth_total(fl : FiberLens) -> @markov.Lens {
  let n = fl.s.length()
  let a = fl.a[0]
  for i in 0..<n {
    if fl.a[i] != a {
      abort("groth_total: fiber value types must be constant")
    }
  }
  let prefix = groth_prefix(fl)
  let total = prefix[n]
  let get = @markov.Kernel(rows=total, cols=a, fn(r, c) {
    let i = groth_fiber_of(prefix, r)
    let loc = r - prefix[i]
    @markov.at(fl.ls[i].get, loc, c)
  })
  let put = @markov.Kernel(rows=total * a, cols=total, fn(r, c) {
    let aidx = r % a
    let sidx = r / a
    let i = groth_fiber_of(prefix, sidx)
    let loc = sidx - prefix[i]
    // 目標須在同一纖維
    if c < prefix[i] || c >= prefix[i + 1] {
      0.0
    } else {
      let local2 = c - prefix[i]
      @markov.at(fl.ls[i].put, loc * a + aidx, local2)
    }
  })
  @markov.Lens(get~, put~)
}

///|
/// T2-gr-1：總 get 於纖維 i 切片與 L_i.get 的最大差。
pub fn groth_structure_residual(fl : FiberLens) -> Double {
  let prefix = groth_prefix(fl)
  let g = groth_total(fl)
  let a = fl.a[0]
  let mut d = 0.0
  for i in 0..<fl.s.length() {
    for loc in 0..<fl.s[i] {
      for c in 0..<a {
        let e = (@markov.at(g.get, prefix[i] + loc, c) -
        @markov.at(fl.ls[i].get, loc, c)).abs()
        if e > d || e.is_nan() {
          d = e
        }
      }
    }
  }
  d
}
