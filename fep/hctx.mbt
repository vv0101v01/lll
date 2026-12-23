///|
/// ================================================================
/// T-hctx 層級上下文定理的可執行檢查
/// ---------------------------------------------------------------
/// T-hctx-2 層級 Blackwell 序
/// T-hctx-3 DPI 充分性缺口
/// T-hctx-6 動態形態轉換有界
/// T-hctx-7 同單位 cert.l1 鏈式可加
/// T-hctx-8 驚奇門控遲滯無環
/// T-hctx-10 VFE/EFE 一致性
/// ================================================================

///|
/// T-hctx-2：層級 Blackwell 序
fn t_hctx_2_norm_rows(m : Array[Array[Double]]) -> Array[Array[Double]] {
  Array::makei(m.length(), fn(r) {
    let mut z = 0.0
    for j in 0..<m[r].length() {
      z = z + m[r][j]
    }
    Array::makei(m[r].length(), fn(j) { m[r][j] / z })
  })
}

///|
fn t_hctx_2_matmul(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Array[Array[Double]] {
  let ra = a.length()
  let ca = a[0].length()
  let cb = b[0].length()
  Array::makei(ra, fn(i) {
    Array::makei(cb, fn(j) {
      let mut acc = 0.0
      for k in 0..<ca {
        acc = acc + a[i][k] * b[k][j]
      }
      acc
    })
  })
}

///|
fn t_hctx_2_row_ok(m : Array[Array[Double]]) -> Bool {
  for r in 0..<m.length() {
    let mut z = 0.0
    for j in 0..<m[r].length() {
      z = z + m[r][j]
    }
    if !((z - 1.0).abs() <= 1.0e-12) {
      return false
    }
  }
  true
}

///|
pub fn t_hctx_2_check() -> Bool {
  let e0 = t_hctx_2_norm_rows([
    [3.0, 2.0, 1.0, 1.0, 1.0, 2.0],
    [1.0, 1.0, 2.0, 3.0, 1.0, 2.0],
    [2.0, 1.0, 1.0, 1.0, 3.0, 2.0],
  ])
  let g0 = t_hctx_2_norm_rows([
    [2.0, 1.0, 1.0, 1.0, 1.0],
    [1.0, 3.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 2.0, 1.0, 1.0],
    [1.0, 1.0, 1.0, 3.0, 1.0],
    [1.0, 1.0, 1.0, 1.0, 2.0],
    [2.0, 1.0, 1.0, 1.0, 1.0],
  ])
  let g1 = t_hctx_2_norm_rows([
    [1.0, 2.0, 1.0, 1.0],
    [1.0, 1.0, 3.0, 1.0],
    [2.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 1.0, 2.0],
    [1.0, 3.0, 1.0, 1.0],
  ])
  let g2 = t_hctx_2_norm_rows([
    [2.0, 1.0, 1.0],
    [1.0, 2.0, 1.0],
    [1.0, 1.0, 2.0],
    [3.0, 1.0, 1.0],
  ])
  let e1 = t_hctx_2_matmul(e0, g0)
  let e2 = t_hctx_2_matmul(e1, g1)
  let e3 = t_hctx_2_matmul(e2, g2)
  // 維度遞減：L0 最細 → L3 最粗
  if e0[0].length() != 6 {
    return false
  }
  if e1[0].length() != 5 {
    return false
  }
  if e2[0].length() != 4 {
    return false
  }
  if e3[0].length() != 3 {
    return false
  }
  // 行隨機性保持（E 與 g 皆行隨機）
  if !t_hctx_2_row_ok(e0) ||
    !t_hctx_2_row_ok(e1) ||
    !t_hctx_2_row_ok(e2) ||
    !t_hctx_2_row_ok(e3) {
    return false
  }
  if !t_hctx_2_row_ok(g0) || !t_hctx_2_row_ok(g1) || !t_hctx_2_row_ok(g2) {
    return false
  }
  // 結合律：逐步粗化 ≡ 組合 g 一次粗化
  let g01 = t_hctx_2_matmul(g0, g1)
  let g012 = t_hctx_2_matmul(g01, g2)
  let ec = t_hctx_2_matmul(e0, g012)
  for r in 0..<3 {
    for c in 0..<3 {
      if !((ec[r][c] - e3[r][c]).abs() <= 1.0e-12) {
        return false
      }
    }
  }
  true
}

///|
/// T-hctx-3：DPI 充分性缺口
fn t_hctx_3_coarsen(py_c : Array[Array[Double]]) -> Array[Array[Double]] {
  let yr = py_c.length()
  let cc = py_c[0].length()
  let cn = cc / 2
  Array::makei(yr, fn(r) {
    Array::makei(cn, fn(j) {
      let a = py_c[r][2 * j]
      let b = if 2 * j + 1 < cc { py_c[r][2 * j + 1] } else { 0.0 }
      a + b
    })
  })
}

///|
fn t_hctx_3_hyc(py_c : Array[Array[Double]]) -> Double {
  let yr = py_c.length()
  let cc = py_c[0].length()
  let pc = Array::make(cc, 0.0)
  for r in 0..<yr {
    for j in 0..<cc {
      pc[j] = pc[j] + py_c[r][j]
    }
  }
  let mut h = 0.0
  for r in 0..<yr {
    for j in 0..<cc {
      let p = py_c[r][j]
      if p > 0.0 {
        h = h - p * @math.ln(p / pc[j])
      }
    }
  }
  h
}

///|
pub fn t_hctx_3_check() -> Bool {
  // 聯合 p(y, c0)：|Y|=4、|C0|=8，全正歸一
  let p = [
    [4.0, 3.0, 2.0, 1.0, 1.0, 2.0, 3.0, 4.0],
    [1.0, 2.0, 3.0, 4.0, 4.0, 3.0, 2.0, 1.0],
    [2.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0],
    [3.0, 1.0, 3.0, 1.0, 2.0, 4.0, 2.0, 4.0],
  ]
  let mut tot = 0.0
  for r in 0..<4 {
    for j in 0..<8 {
      tot = tot + p[r][j]
    }
  }
  for r in 0..<4 {
    for j in 0..<8 {
      p[r][j] = p[r][j] / tot
    }
  }
  // C0(8) → C1(4) → C2(2) → C3(1)
  let h0 = t_hctx_3_hyc(p)
  let p1 = t_hctx_3_coarsen(p)
  let h1 = t_hctx_3_hyc(p1)
  let p2 = t_hctx_3_coarsen(p1)
  let h2 = t_hctx_3_hyc(p2)
  let p3 = t_hctx_3_coarsen(p2)
  let h3 = t_hctx_3_hyc(p3)
  let d0 = h0 - h0
  let d1 = h1 - h0
  let d2 = h2 - h0
  let d3 = h3 - h0
  if !(d0.abs() <= 1.0e-12) {
    return false
  }
  if !(d1 >= d0 - 1.0e-12) {
    return false
  }
  if !(d2 >= d1 - 1.0e-12) {
    return false
  }
  if !(d3 >= d2 - 1.0e-12) {
    return false
  }
  true
}

///|
/// T-hctx-6：動態形態轉換有界
pub fn t_hctx_6_check() -> Bool {
  // (1) 子集重歸一的精確恆等式
  let p = [0.4, 0.3, 0.2, 0.05, 0.05]
  let in_s = [true, true, true, false, false]
  let mut m = 0.0
  for i in 0..<5 {
    if in_s[i] {
      m = m + p[i]
    }
  }
  let q = Array::make(5, 0.0)
  for i in 0..<5 {
    if in_s[i] {
      q[i] = p[i] / m
    }
  }
  let mut l1 = 0.0
  for i in 0..<5 {
    l1 = l1 + (p[i] - q[i]).abs()
  }
  if !((l1 - 2.0 * (1.0 - m)).abs() <= 1.0e-12) {
    return false
  }
  if !((l1 * 0.5 - (1.0 - m)).abs() <= 1.0e-12) {
    return false
  }
  // (2) 後驗 L1 ≤ c_l1 = 2
  let prior = [0.4, 0.3, 0.2, 0.1]
  let lik = [0.9, 0.6, 0.3, 0.1]
  let mut z = 0.0
  for x in 0..<4 {
    z = z + prior[x] * lik[x]
  }
  let post = Array::make(4, 0.0)
  for x in 0..<4 {
    post[x] = prior[x] * lik[x] / z
  }
  let c_l1 = 2.0
  let mut l1p = 0.0
  for x in 0..<4 {
    l1p = l1p + (post[x] - prior[x]).abs()
  }
  if l1p > c_l1 {
    return false
  }
  true
}

///|
/// T-hctx-7：同單位 cert.l1 鏈式可加
fn t_hctx_7_l1(a : @markov.Kernel, b : @markov.Kernel) -> Double {
  let mut s = 0.0
  for i in 0..<a.cols {
    s = s + (@markov.at(a, 0, i) - @markov.at(b, 0, i)).abs()
  }
  s
}

///|
pub fn t_hctx_7_check() -> Bool {
  let m3 = [0.5, 0.25, 0.25]
  let n3 = [0.25, 0.5, 0.25]
  let lam = [0.03125, 0.25, 0.71875]
  let mu = @markov.Kernel::dist(3, fn(x) { m3[x] })
  let nu = @markov.Kernel::dist(3, fn(x) { n3[x] })
  let lk = @markov.Kernel::dist(3, fn(x) { lam[x] })
  let f = @markov.Kernel(rows=3, cols=2, fn(x, y) {
    if x == 0 {
      if y == 0 {
        0.5
      } else {
        0.5
      }
    } else if x == 1 {
      if y == 0 {
        0.25
      } else {
        0.75
      }
    } else if y == 0 {
      0.75
    } else {
      0.25
    }
  })
  let pm = @markov.pushforward(mu, f)
  let pn = @markov.pushforward(nu, f)
  let l_mn = t_hctx_7_l1(mu, nu)
  let l_ml = t_hctx_7_l1(mu, lk)
  let l_ln = t_hctx_7_l1(lk, nu)
  let l_pmpn = t_hctx_7_l1(pm, pn)
  // 非擴張：‖f_*μ − f_*ν‖₁ ≤ ‖μ − ν‖₁
  if !(l_pmpn <= l_mn + 1.0e-12) {
    return false
  }
  // 三角（鏈式可加）：cert(μ,ν) ≤ cert(μ,λ) + cert(λ,ν)，僅 L1 單位
  if !(l_mn <= l_ml + l_ln + 1.0e-12) {
    return false
  }
  // L1 憑證範圍 [0, 2]
  if !(l_mn <= 2.0 + 1.0e-12) {
    return false
  }
  // nll（nats）單獨記：可超過 L1 範圍而不參與上式（量綱分離）
  let mut nll = 0.0
  for x in 0..<3 {
    nll = nll - m3[x] * @math.ln(lam[x])
  }
  if !(nll > 2.0) {
    return false
  }
  true
}

///|
/// T-hctx-8：驚奇門控遲滯無環
pub fn t_hctx_8_check() -> Bool {
  let surp : Array[Int32] = [0, 5, 9, 7, 4, 2, 8, 12, 6, 3, 1, 10]
  let lo = 4
  let hi = 8
  let n = surp.length()
  let out = Array::make(n, 0)
  let mut state = 0
  let mut switches = 0
  for t in 0..<n {
    if state == 0 && surp[t] >= hi {
      state = 1
      switches = switches + 1
    } else if state == 1 && surp[t] < lo {
      state = 0
      switches = switches + 1
    }
    out[t] = state
  }
  // 精確 TV（0/1 序列）＝切換次數
  let mut tv = 0
  for t in 1..<n {
    let d = if out[t] > out[t - 1] {
      out[t] - out[t - 1]
    } else {
      out[t - 1] - out[t]
    }
    tv = tv + d
  }
  if tv != switches {
    return false
  }
  // 明確整數界：切換 ≤ 上穿 hi 次數 + 下穿 lo 次數
  let mut n_hi = 0
  let mut n_lo = 0
  for t in 0..<n {
    if surp[t] >= hi {
      n_hi = n_hi + 1
    }
    if surp[t] < lo {
      n_lo = n_lo + 1
    }
  }
  if switches > n_hi + n_lo {
    return false
  }
  if switches < 1 {
    return false
  }
  // 遲滯無環：帶內值永不引起切換
  for t in 1..<n {
    if surp[t] >= lo && surp[t] < hi {
      if out[t] != out[t - 1] {
        return false
      }
    }
  }
  true
}

///|
/// T-hctx-10：VFE/EFE 一致性
fn t_hctx_10_g_efe(b : Fep, a : Int32) -> Double {
  let s = b.s
  let o = b.o
  // Q(o) = Σ_s μ(s)·likes[a][s][o]
  let q = Array::make(o, 0.0)
  for oo in 0..<o {
    let mut acc = 0.0
    for ss in 0..<s {
      acc = acc + @markov.at(b.mu, 0, ss) * @markov.at(b.likes[a], ss, oo)
    }
    q[oo] = acc
  }
  // term1 = Σ_o Q·ln(Q / pref(o))
  let mut t1 = 0.0
  for oo in 0..<o {
    t1 = t1 + q[oo] * (@math.ln(q[oo]) - @math.ln(@markov.at(b.pref, 0, oo)))
  }
  // term2 = Σ_s μ(s)·H_row[s]，H_row[s] = −Σ_o l·ln l
  let mut t2 = 0.0
  for ss in 0..<s {
    let mut h = 0.0
    for oo in 0..<o {
      let p = @markov.at(b.likes[a], ss, oo)
      h = h - p * @math.ln(p)
    }
    t2 = t2 + @markov.at(b.mu, 0, ss) * h
  }
  t1 + t2
}

///|
fn t_hctx_10_argmin(g : Array[Double]) -> Int32 {
  let mut best = 0
  let mut bv = g[0]
  for i in 1..<g.length() {
    if g[i] < bv {
      bv = g[i]
      best = i
    }
  }
  best
}

///|
pub fn t_hctx_10_check() -> Bool {
  // Fep：3 狀態 × 4 結果 × 3 動作；全 dyadic 正值 → 無 0·ln0 且行和精確 1
  let m3 = [0.5, 0.25, 0.25]
  let pf = [0.5, 0.25, 0.125, 0.125]
  let l00 = [0.5, 0.25, 0.125, 0.125]
  let l01 = [0.25, 0.5, 0.125, 0.125]
  let l02 = [0.125, 0.25, 0.5, 0.125]
  let l10 = [0.25, 0.25, 0.25, 0.25]
  let l11 = [0.5, 0.125, 0.125, 0.25]
  let l12 = [0.125, 0.5, 0.25, 0.125]
  let l20 = [0.125, 0.125, 0.5, 0.25]
  let l21 = [0.5, 0.25, 0.125, 0.125]
  let l22 = [0.25, 0.125, 0.125, 0.5]
  let mu = @markov.Kernel::dist(3, fn(x) { m3[x] })
  let pref = @markov.Kernel::dist(4, fn(o) { pf[o] })
  let likes = [
    @markov.Kernel(rows=3, cols=4, fn(s, o) {
      if s == 0 {
        l00[o]
      } else if s == 1 {
        l01[o]
      } else {
        l02[o]
      }
    }),
    @markov.Kernel(rows=3, cols=4, fn(s, o) {
      if s == 0 {
        l10[o]
      } else if s == 1 {
        l11[o]
      } else {
        l12[o]
      }
    }),
    @markov.Kernel(rows=3, cols=4, fn(s, o) {
      if s == 0 {
        l20[o]
      } else if s == 1 {
        l21[o]
      } else {
        l22[o]
      }
    }),
  ]
  let b = Fep(prior=mu, likes~, pref~)
  // (1) 自寫 G_EFE 對拍 −(V_e + V_p) < 1e-8
  for a in 0..<3 {
    let g0 = t_hctx_10_g_efe(b, a)
    let gn = -(epistemic_value(b, a) + pragmatic_value(b, a))
    if !((g0 - gn).abs() < 1.0e-8) {
      return false
    }
  }
  // (2) argmin 平手取小索引（三動作似然全同 → G 全同 → 取 0）
  let likes2 = [likes[0], likes[0], likes[0]]
  let b2 = Fep(prior=mu, likes=likes2, pref~)
  let g2 = Array::make(3, 0.0)
  for a in 0..<3 {
    g2[a] = t_hctx_10_g_efe(b2, a)
  }
  if t_hctx_10_argmin(g2) != 0 {
    return false
  }
  // (3) 感知更新後 VFE 不增（posterior 為 VFE 極小點）
  let o_k = @markov.Kernel(rows=3, cols=4, fn(s, o) {
    if s == 0 {
      l00[o]
    } else if s == 1 {
      l01[o]
    } else {
      l02[o]
    }
  })
  let v = VarFree(prior=mu, likelihood=o_k)
  let f_prior = vfe(v, mu, 1)
  let post = vfe_post(v, 1)
  let f_post = vfe(v, post, 1)
  if !(f_post <= f_prior + 1.0e-9) {
    return false
  }
  true
}
