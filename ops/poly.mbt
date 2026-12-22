///|
/// ---------------- 範疇5：多項式函子範疇 ----------------
/// 多項式函子（容器）P(y) = Σ_{e∈E} y^{B(e)}：
///   elements E = 0..|B|−1、arity B(e) = 該元素之位置數。
/// 組合：(P∘Q) 之元素 = Σ_e (E_Q)^{B_P(e)}（對每個 e 取 Q 元素之
/// B_P(e)-元組）；新 arity = Σ_i B_Q(t_i)。
/// 涵子作用（容器映射）：對位置值逐點施 f : X → Y。
/// 定理：
///   T5-poly-1 恆等律：P∘1 ≅ P、1∘P ≅ P（arity 數列相等）。
///   T5-poly-2 結合律：P∘(Q∘R) ≅ (P∘Q)∘R（排序後 arity 相等）。
///   T5-poly-3 涵子性：map(id)=id、map(g∘f)=map(g)∘map(f)（殘差 0）。

///|
pub(all) struct Poly {
  arity : Array[Int32] // B(e) ≥ 0
}

///|
pub fn mk_poly(arity : Array[Int32]) -> Poly {
  for b in arity {
    if b < 0 {
      abort("mk_poly: negative arity")
    }
  }
  Poly::{ arity, }
}

///|
/// 單位多項式 1(y) = y：單元素、arity 1。
pub fn poly_unit() -> Poly {
  mk_poly([1])
}

///|
fn poly_ipow(base : Int32, exp : Int32) -> Int32 {
  let mut r = 1
  let mut i = 0
  while i < exp {
    r = r * base
    i = i + 1
  }
  r
}

///|
/// 多項式組合 P∘Q 之 arity 數列（小規模明舉）。
pub fn poly_compose(p : Poly, q : Poly) -> Poly {
  let np = p.arity.length()
  let nq = q.arity.length()
  if np == 0 || nq == 0 {
    abort("poly_compose: empty poly")
  }
  let out = Array::make(0, 0)
  for e in 0..<np {
    let be = p.arity[e]
    if be == 0 {
      // 0-元組：單一元素、arity 0
      out.push(0)
    } else if be <= 6 && poly_ipow(nq, be) <= 4096 {
      // 混基計數器遍歷 E_Q^{be}
      let idx = Array::make(be, 0)
      let mut done = false
      while !done {
        let mut s = 0
        for i in 0..<be {
          s = s + q.arity[idx[i]]
        }
        out.push(s)
        // 進位
        let mut pos = be - 1
        while pos >= 0 {
          idx[pos] = idx[pos] + 1
          if idx[pos] < nq {
            break
          }
          idx[pos] = 0
          pos = pos - 1
        }
        if pos < 0 {
          done = true
        }
      }
    } else {
      abort("poly_compose: too large")
    }
  }
  mk_poly(out)
}

///|
/// arity 數列排序副本（同構判定用）。
pub fn poly_arity_sorted(p : Poly) -> Array[Int32] {
  let a = Array::makei(p.arity.length(), fn(i) { p.arity[i] })
  // 插入排序（小陣列）
  for i in 1..<a.length() {
    let key = a[i]
    let mut j = i - 1
    while j >= 0 && a[j] > key {
      a[j + 1] = a[j]
      j = j - 1
    }
    a[j + 1] = key
  }
  a
}

///|
/// 容器映射（涵子作用）：對每元素之位置值施 f。
pub fn poly_map(
  p : Poly,
  data : Array[Array[Double]],
  f : (Double) -> Double,
) -> Array[Array[Double]] {
  if data.length() != p.arity.length() {
    abort("poly_map: shape mismatch")
  }
  Array::makei(data.length(), fn(e) {
    if data[e].length() != p.arity[e] {
      abort("poly_map: position mismatch")
    }
    Array::makei(p.arity[e], fn(i) { f(data[e][i]) })
  })
}

///|
/// 容器值最大差。
pub fn cmap_max_diff(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Double {
  if a.length() != b.length() {
    return 1.0e300
  }
  let mut mx = 0.0
  for e in 0..<a.length() {
    if a[e].length() != b[e].length() {
      return 1.0e300
    }
    for i in 0..<a[e].length() {
      let d = (a[e][i] - b[e][i]).abs()
      if d > mx || d.is_nan() {
        mx = d
      }
    }
  }
  mx
}

///|
/// T5-poly-3 恆等映射：map(id) = id。
pub fn poly_map_id_residual(p : Poly, data : Array[Array[Double]]) -> Double {
  let idf = fn(x : Double) -> Double { x }
  cmap_max_diff(poly_map(p, data, idf), data)
}

///|
/// T5-poly-3 複合交換：map(g∘f) = map(g)∘map(f)。
pub fn poly_map_compose_residual(
  p : Poly,
  data : Array[Array[Double]],
  f : (Double) -> Double,
  g : (Double) -> Double,
) -> Double {
  let lhs = poly_map(p, data, fn(x : Double) -> Double { g(f(x)) })
  let rhs = poly_map(p, poly_map(p, data, f), g)
  cmap_max_diff(lhs, rhs)
}

///|
/// T5-poly-1/2 同構判定：兩多項式排序後 arity 相等。
pub fn poly_equiv(p : Poly, q : Poly) -> Bool {
  let a = poly_arity_sorted(p)
  let b = poly_arity_sorted(q)
  if a.length() != b.length() {
    return false
  }
  for i in 0..<a.length() {
    if a[i] != b[i] {
      return false
    }
  }
  true
}
