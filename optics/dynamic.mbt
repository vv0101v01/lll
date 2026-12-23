///|
/// ---------------- 範疇2：動態透鏡 / 開放系統介面 ----------------
/// DynLens：obs = o : X→Y（觀測）、put : X×Y → X（以觀測回寫狀態）、step : X→X′。
/// （step 僅為介面宣告，雙模擬與軌跡不變量依 obs/put。）
/// 定理：
///   T2-dy-1 三律（obs∘put 與 PutGet/GetPut/PutPut）。
///   T2-dy-2 雙模擬不變量：P = {同觀測} ∧ Q = {put 分佈逐點同且後繼皆雙模擬}
///           的最大不動點（餘歸納：有限步收斂）；(s,t) ∈ P ⇒ 軌跡不可區分。
///   T2-dy-3 重新打開：reopen 將狀態標籤化 (s,a)，律保持（介面封閉）。
///   T2-dy-4 深度 k 軌跡可靠：雙模擬對上深度 k 的 obs/next 軌跡一致（有限見證）。

///|
pub struct DynLens {
  x : Int32
  y : Int32
  xp : Int32
  o : @markov.Kernel // x→y
  put : @markov.Kernel // (x*y)→x
  step : @markov.Kernel // x→xp
}

///|
pub fn DynLens::DynLens(
  get~ : @markov.Kernel,
  put~ : @markov.Kernel,
  step~ : @markov.Kernel,
) -> DynLens {
  let x = get.rows
  let y = get.cols
  if put.rows != x * y || put.cols != x || step.rows != x {
    abort(
      "DynLens: need put : X×Y → X and step : X → X′ for get : X → Y",
    )
  }
  { x, y, xp: step.cols, o: get, put, step, }
}

///|
/// T2-dy-1 GetPut 殘差：‖put∘⟨id, obs⟩ − id_X‖。
pub fn dyn_law_getput(l : DynLens) -> Double {
  getput_residual(l.put, l.o, l.x)
}

///|
/// T2-dy-1 PutGet 殘差：‖obs∘put − π_Y‖。
pub fn dyn_law_putget(l : DynLens) -> Double {
  putget_residual(l.put, l.o, l.x, l.y)
}

///|
/// T2-dy-1 PutPut 殘差：put(put(s,a₁),a₂) = put(s,a₂)。
pub fn dyn_law_putput(l : DynLens) -> Double {
  putput_residual(l.put, l.x, l.y)
}

///|
/// 三律殘差最大值。
pub fn dyn_law_max(l : DynLens) -> Double {
  max3(dyn_law_getput(l), dyn_law_putget(l), dyn_law_putput(l))
}

///|
/// put 列之支撐檢查：兩列逐點同（同一分佈）時以對角耦合，回傳 false 表不同。
fn dyn_rows_equal(l : DynLens, r1 : Int32, g : DynLens, r2 : Int32) -> Bool {
  for c in 0..<l.x {
    if !((@markov.at(l.put, r1, c) - @markov.at(g.put, r2, c)).abs() <= 1.0e-12) {
      return false
    }
  }
  true
}

///|
/// 雙模擬最大不動點（餘歸納）：P ⊆ X×X（兩系統共享狀態空間 X）、
/// Q ⊆ (X×Y)×(X×Y)。Q = put 分佈逐點同，且其支撐上每個後繼 c 皆 (c,c) ∈ P
/// （同分佈取對角耦合；確定 put 即唯一後繼）。迭代至不動；step 不參與。
/// 回傳最終 P（Boolean 矩陣以 Int32 0/1 表示，行主序 x*x）。
pub fn dyn_bisim(l : DynLens, g : DynLens) -> Array[Int32] {
  if l.x != g.x || l.y != g.y || l.xp != g.xp {
    abort("dyn_bisim: systems must share X, Y, X′")
  }
  let n = l.x
  let y = l.y
  let p = Array::make(n * n, 0)
  let q = Array::make(n * n * y * y, 0) // ((s,a),(t,b)) 行主序 ((s*y+a)*n*y + t*y+b)
  // P₀：同觀測；Q₀：put 同（逐 a）
  for s in 0..<n {
    for t in 0..<n {
      let mut same_obs = 1
      for a in 0..<y {
        if !((@markov.at(l.o, s, a) - @markov.at(g.o, t, a)).abs() <= 1.0e-12) {
          same_obs = 0
        }
      }
      p[s * n + t] = same_obs
      for a in 0..<y {
        for b in 0..<y {
          q[(s * y + a) * (n * y) + t * y + b] = if dyn_rows_equal(
              l,
              s * y + a,
              g,
              t * y + b,
            ) {
            1
          } else {
            0
          }
        }
      }
    }
  }
  // 單調下降鏈長 ≤ |P| + |Q|（每輪 changed 至少移除一元）：界須覆蓋全鏈
  let bound = n * n + q.length() + 1
  let mut it = 0
  while it < bound {
    // P' = P ∧ Q（把 Q 對角化到狀態對：Q[(s,a),(t,a)] ∀a）
    let p2 = Array::make(n * n, 0)
    for s in 0..<n {
      for t in 0..<n {
        let mut ok = p[s * n + t]
        for a in 0..<y {
          if q[(s * y + a) * (n * y) + t * y + a] == 0 {
            ok = 0
          }
        }
        p2[s * n + t] = ok
      }
    }
    // Q' = Q ∧ ∀c ∈ supp：P'[c,c]
    let q2 = Array::make(q.length(), 0)
    for s in 0..<n {
      for t in 0..<n {
        for a in 0..<y {
          for b in 0..<y {
            let mut ok = q[(s * y + a) * (n * y) + t * y + b]
            for c in 0..<n {
              if @markov.at(l.put, s * y + a, c) > 1.0e-12 && p2[c * n + c] == 0 {
                ok = 0
              }
            }
            q2[(s * y + a) * (n * y) + t * y + b] = ok
          }
        }
      }
    }
    // 收斂判定
    let mut changed = false
    for i in 0..<(n * n) {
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
  if k < 0 {
    abort("dyn_trace_residual: k must be >= 0")
  }
  let p = dyn_bisim(l, g)
  let n = l.x
  let mut mismatch = 0.0
  // 枚舉起始對與動作序列（y^k）：上限防溢出
  let mut total = 1
  let mut i = 0
  while i < k {
    if total > 1000000 / l.y {
      abort("dyn_trace_residual: action space too large (y^k)")
    }
    total = total * l.y
    i = i + 1
  }
  for s in 0..<n {
    for t in 0..<n {
      if p[s * n + t] == 1 {
        for code in 0..<total {
          // 解碼動作序列；沿 put 支撐之全部分支前進（起步後皆對角對 (c,c)）
          let mut ok = true
          let mut pairs = [(s, t)]
          let mut cc = code
          let mut j = 0
          while j < k {
            let a = cc % l.y
            cc = cc / l.y
            let next = Array::make(n, false)
            for pr in pairs {
              let (u, v) = pr
              if !((@markov.at(l.o, u, a) - @markov.at(g.o, v, a)).abs() <=
                1.0e-12) ||
                !dyn_rows_equal(l, u * l.y + a, g, v * l.y + a) {
                ok = false
              }
              for c in 0..<n {
                if @markov.at(l.put, u * l.y + a, c) > 1.0e-12 {
                  next[c] = true
                }
              }
            }
            pairs = []
            for c in 0..<n {
              if next[c] {
                pairs.push((c, c))
              }
            }
            j = j + 1
          }
          if !ok {
            mismatch = mismatch + 1.0
          }
        }
      }
    }
  }
  mismatch
}

///|
/// T2-dy-3 重新打開：狀態標籤化 (s,a)，obs = π_A、put 留標籤（put ⊗ id_A）。
/// PutGet/PutPut 於全空間驗證；GetPut 於一致子空間 {(s, obs(s))} 驗證
/// （該子空間上的律 ⇔ 原系統律）。
pub fn dyn_reopen_law_max(l : DynLens) -> Double {
  let x = l.x
  let y = l.y
  // 狀態 = x*y：get2 = π_y（末觀測標籤）、put2[(s,a),a'] = (put((s,a),a'), a')
  let get2 = proj_last(x * y, y)
  let put2 = @markov.Kernel(rows=x * y * y, cols=x * y, fn(r, c) {
    // r = st*y + a2：st = (s,a) 標籤狀態；c = ns*y + 標籤
    let s = r / y / y
    let a2 = r % y
    if c % y == a2 {
      @markov.at(l.put, s * y + a2, c / y)
    } else {
      0.0
    }
  })
  // GetPut 僅於一致子空間 {(s, obs(s))}：等價於原系統 GetPut
  let gp = dyn_law_getput(l)
  let st = x * y // 標籤狀態空間
  let pg = putget_residual(put2, get2, st, y)
  let pp = putput_residual(put2, st, y)
  max3(gp, pg, pp)
}
