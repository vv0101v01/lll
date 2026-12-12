///|
/// ---------------- 範疇2：動態透鏡 / 開放系統介面 ----------------
/// DynLens：obs = o : X→Y（觀測）、put : X×Y → X（以觀測回寫狀態）、step : X→X′。
/// 定理：
///   T2-dy-1 三律（obs∘put 與 PutGet/GetPut/PutPut）。
///   T2-dy-2 雙模擬不變量：P = {同觀測} ∧ Q = {put 逐點同} 的最大不動點
///           （餘歸納：迭代 ≤ x·x′+1 步收斂）；(s,t) ∈ P ⇒ 軌跡不可區分。
///   T2-dy-3 重新打開：reopen 將狀態標籤化 (s,a)，律保持（介面封閉）。
///   T2-dy-4 深度 k 軌跡可靠：雙模擬對上深度 k 的 obs/next 軌跡一致（有限見證）。

///|
pub(all) struct DynLens {
  x : Int32
  y : Int32
  xp : Int32
  o : @markov.Kernel // x→y
  put : @markov.Kernel // (x*y)→x
  step : @markov.Kernel // x→xp
}

///|
pub fn mk_dyn(
  x : Int32,
  y : Int32,
  xp : Int32,
  o : @markov.Kernel,
  put : @markov.Kernel,
  step : @markov.Kernel,
) -> DynLens {
  if o.rows != x ||
    o.cols != y ||
    put.rows != x * y ||
    put.cols != x ||
    step.rows != x ||
    step.cols != xp {
    abort("mk_dyn: shape mismatch")
  }
  DynLens::{ x, y, xp, o, put, step, }
}

///|
/// T2-dy-1 GetPut 殘差：‖put∘⟨id, obs⟩ − id_X‖。
pub fn dyn_law_getput(l : DynLens) -> Double {
  @markov.max_diff(
    @markov.compose(l.put, @markov.pair(@markov.idn(l.x), l.o)),
    @markov.idn(l.x),
  )
}

///|
fn dyn_pi_y(l : DynLens) -> @markov.Kernel {
  // (x*y) → y：π = r % y
  @markov.mk_kernel(l.x * l.y, l.y, fn(r, c) {
    if c == r % l.y {
      1.0
    } else {
      0.0
    }
  })
}

///|
/// T2-dy-1 PutGet 殘差：‖obs∘put − π_Y‖。
pub fn dyn_law_putget(l : DynLens) -> Double {
  @markov.max_diff(@markov.compose(l.o, l.put), dyn_pi_y(l))
}

///|
/// T2-dy-1 PutPut 殘差：put(put(s,a₁),a₂) = put(s,a₂)。
pub fn dyn_law_putput(l : DynLens) -> Double {
  let x = l.x
  let y = l.y
  // keep1 : (x*y)*y → x*y（丟 a₂）
  let keep1 = @markov.mk_kernel(x * y * y, x * y, fn(r, c) {
    if c == r / y {
      1.0
    } else {
      0.0
    }
  })
  let m1 = @markov.compose(l.put, keep1) // ((x*y)*y) → x
  let get_a2 = @markov.mk_kernel(x * y * y, y, fn(r, c) {
    if c == r % y {
      1.0
    } else {
      0.0
    }
  })
  let r1 = @markov.compose(l.put, @markov.pair(m1, get_a2))
  // keep2 : (x*y)*y → x*y（保留 (s, a₂)）
  let keep2 = @markov.mk_kernel(x * y * y, x * y, fn(r, c) {
    if c == r / (y * y) * y + r % y {
      1.0
    } else {
      0.0
    }
  })
  let r2 = @markov.compose(l.put, keep2)
  @markov.max_diff(r1, r2)
}

///|
/// 三律殘差最大值。
pub fn dyn_law_max(l : DynLens) -> Double {
  let a = dyn_law_getput(l)
  let b = dyn_law_putget(l)
  let c = dyn_law_putput(l)
  let m = if a > b { a } else { b }
  if m > c {
    m
  } else {
    c
  }
}

///|
fn dyn_det_unique(k : @markov.Kernel, r : Int32) -> Int32 {
  // 回傳確定行的唯一支撐（<0 表示非確定）
  let mut hit = -1
  for c in 0..<k.cols {
    if @markov.at(k, r, c) > 0.5 {
      if hit >= 0 {
        return -1
      }
      hit = c
    }
  }
  hit
}

///|
/// 雙模擬最大不動點（餘歸納）：P ⊆ X×X′、Q ⊆ (X×Y)×(X′×Y)。
/// 迭代 P ← P ∧ Q、Q ← Q ∧ (P ∘ put × put)，至不動；界 ≤ x·x′+1。
/// 回傳最終 P（Boolean 矩陣以 Int32 0/1 表示，行主序 x*x′）。
pub fn dyn_bisim(l : DynLens, g : DynLens) -> Array[Int32] {
  if l.x != g.x || l.y != g.y || l.xp != g.xp {
    abort("dyn_bisim: systems must share X, Y, X′")
  }
  let n = l.x
  let m = l.xp
  let p = Array::make(n * m, 0)
  let q = Array::make(n * m * l.y * l.y, 0) // ((s,a),(t,b)) 行主序 ((s*y+a)*m*y + t*y+b)
  // P₀：同觀測；Q₀：put 同（逐 a）
  for s in 0..<n {
    for t in 0..<n {
      let mut same_obs = 1
      for a in 0..<l.y {
        if (@markov.at(l.o, s, a) - @markov.at(g.o, t, a)).abs() > 1.0e-12 {
          same_obs = 0
        }
      }
      p[s * m + t] = same_obs
      for a in 0..<l.y {
        for b in 0..<l.y {
          let mut same = 1
          for c in 0..<n {
            if (@markov.at(l.put, s * l.y + a, c) -
              @markov.at(g.put, t * l.y + b, c)).abs() >
              1.0e-12 {
              same = 0
            }
          }
          q[(s * l.y + a) * (m * l.y) + t * l.y + b] = same
        }
      }
    }
  }
  let bound = n * m + 1
  let mut it = 0
  while it < bound {
    // P' = P ∧ Q（把 Q 對角化到狀態對：Q[(s,a),(t,a)] ∀a）
    let p2 = Array::make(n * m, 0)
    for s in 0..<n {
      for t in 0..<n {
        let mut ok = p[s * m + t]
        for a in 0..<l.y {
          if q[(s * l.y + a) * (m * l.y) + t * l.y + a] == 0 {
            ok = 0
          }
        }
        p2[s * m + t] = ok
      }
    }
    // Q' = Q ∧ ∀a：P[put(s,a), put(t,a)]
    let q2 = Array::make(q.length(), 0)
    for s in 0..<n {
      for t in 0..<n {
        for a in 0..<l.y {
          for b in 0..<l.y {
            let sa = dyn_det_unique(l.put, s * l.y + a)
            let tb = dyn_det_unique(g.put, t * l.y + b)
            let mut ok = q[(s * l.y + a) * (m * l.y) + t * l.y + b]
            if sa >= 0 && tb >= 0 && p2[sa * m + tb] == 0 {
              ok = 0
            }
            q2[(s * l.y + a) * (m * l.y) + t * l.y + b] = ok
          }
        }
      }
    }
    // 收斂判定
    let mut changed = false
    for i in 0..<(n * m) {
      if p[i] != p2[i] {
        changed = true
      }
      p[i] = p2[i]
    }
    for i in 0..<q.length() {
      if q[i] != q2[i] {
        changed = true
      }
      q[i] = q2[i]
    }
    if !changed {
      break
    }
    it = it + 1
  }
  p
}

///|
/// T2-dy-4 深度 k 軌跡不變量：所有雙模擬狀態對，深度 k 的
/// (obs, next-state) 軌跡一致之失配數（0 ⇔ 不變量可靠）。
pub fn dyn_trace_residual(l : DynLens, g : DynLens, k : Int32) -> Double {
  let p = dyn_bisim(l, g)
  let n = l.x
  let m = l.xp
  let mut mismatch = 0.0
  // 枚舉起始對與動作序列（y^k，y 小）
  let mut total = 1
  let mut i = 0
  while i < k {
    total = total * l.y
    i = i + 1
  }
  for s in 0..<n {
    for t in 0..<n {
      if p[s * m + t] == 1 {
        for code in 0..<total {
          // 解碼動作序列
          let mut ok = 1
          let mut cs = s
          let mut ct = t
          let mut cc = code
          let mut j = 0
          while j < k {
            let a = cc % l.y
            cc = cc / l.y
            if (@markov.at(l.o, cs, a) - @markov.at(g.o, ct, a)).abs() > 1.0e-12 {
              ok = 0
            }
            let ns = dyn_det_unique(l.put, cs * l.y + a)
            let nt = dyn_det_unique(g.put, ct * l.y + a)
            if ns < 0 || nt < 0 {
              ok = 0
            } else {
              cs = ns
              ct = nt
            }
            j = j + 1
          }
          if ok == 0 {
            mismatch = mismatch + 1.0
          }
        }
      }
    }
  }
  mismatch
}

///|
/// T2-dy-3 重新打開：狀態標籤化 (s,a)，obs = π_A、put 留標籤。
/// PutGet/PutPut 於全空間驗證；GetPut 於一致子空間 {(s, obs(s))} 驗證
/// （該子空間上的律 ⇔ 原系統律）。
pub fn dyn_reopen_law_max(l : DynLens) -> Double {
  let x = l.x
  let y = l.y
  // 狀態 = x*y：get2 = π_y（末觀測標籤）、put2[(s,a),a'] = (put((s,a),a'), a')
  let get2 = @markov.mk_kernel(x * y, y, fn(r, c) {
    if c == r % y {
      1.0
    } else {
      0.0
    }
  })
  let put2 = @markov.mk_kernel(x * y * y, x * y, fn(r, c) {
    // r = st*y + a2：st = (s,a) 標籤狀態
    let st = r / y
    let a2 = r % y
    let s = st / y
    let ns = dyn_det_unique(l.put, s * y + a2)
    if ns < 0 {
      0.0
    } else {
      let tgt = ns * y + a2
      if c == tgt {
        1.0
      } else {
        0.0
      }
    }
  })
  // GetPut 僅於一致子空間 {(s, obs(s))}：等價於原系統 GetPut
  let gp = dyn_law_getput(l)
  let st = x * y // 標籤狀態空間
  let pi_a = @markov.mk_kernel(st * y, y, fn(r, c) {
    if c == r % y {
      1.0
    } else {
      0.0
    }
  })
  let pg = @markov.max_diff(@markov.compose(get2, put2), pi_a)
  // PutPut
  let keep1 = @markov.mk_kernel(st * y * y, st * y, fn(r, c) {
    if c == r / y {
      1.0
    } else {
      0.0
    }
  })
  let m1 = @markov.compose(put2, keep1)
  let get_a2 = @markov.mk_kernel(st * y * y, y, fn(r, c) {
    if c == r % y {
      1.0
    } else {
      0.0
    }
  })
  let r1 = @markov.compose(put2, @markov.pair(m1, get_a2))
  let keep2 = @markov.mk_kernel(st * y * y, st * y, fn(r, c) {
    if c == r / (y * y) * y + r % y {
      1.0
    } else {
      0.0
    }
  })
  let r2 = @markov.compose(put2, keep2)
  let pp = @markov.max_diff(r1, r2)
  let mm = if gp > pg { gp } else { pg }
  if mm > pp {
    mm
  } else {
    pp
  }
}
