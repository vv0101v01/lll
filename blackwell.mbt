///|
/// 布萊克威爾序（Blackwell order）。
/// 實驗 e : Ω → Y；e1 ⪯ e2 ⇔ ∃ 馬可夫核 g : Y2 → Y1，e1 = g ∘ e2。
/// 搜尋與證書（嚴格標示完備範圍）：
///   S-push  e2 為隨機同構（含單位）時 g := e1 ∘ e2†（構造，完備於此類）；
///   S-const e1 各列相同時取常數行 g（構造，完備於此類）；
///   S-det   確定映射 g 窮舉（|Y1|^{|Y2|} ≤ 10000；對確定 g 完備；
///           超限時 blackwell_le 不搜，回 None＝未定）；
///   R-pin   證偽：e2 確定時逐纖維釘住矛盾（g(y2) 被迫同時等於兩個不同列）；
///   R-rows  證偽：e2 各列全同而 e1 有相異列（g∘e2 各列必全同）。
/// 所有 Some 皆以殘差 ‖g∘e2 − e1‖ ≤ 1e-9 聲明核驗（可靠性）。
/// 定理：
///   T-bl-1 自反（g = id）與傳遞性（g₁₂ ∘ g₂₃）。
///   T-bl-2 確定實驗：e1 ⪯ e2（任一 g）⟺ fiber(e2) 細化 fiber(e1)。
///   T-bl-3 無噪 ⪯ 有噪；反向由 R-pin 證偽（信息不減）。
///   T-bl-4 非可比對：雙向皆由證書證偽。

///|
/// 殘差 ‖e1 − g∘e2‖（garbling 合法性檢查）。
pub fn garbling_residual(e1 : Kernel, e2 : Kernel, g : Kernel) -> Double {
  if e1.rows != e2.rows || g.rows != e2.cols || g.cols != e1.cols {
    abort("garbling_residual: shape mismatch")
  }
  max_diff(e1, compose(g, e2))
}

///|
/// |Y1|^{|Y2|}，超過窮舉上限 10000 時回 None。
/// 先檢查再乘，避免 Int32 溢位繞回後誤過上限檢查。
fn det_search_space(y1 : Int32, y2 : Int32) -> Int32? {
  let mut total = 1
  for _ in 0..<y2 {
    if total > 10000 / y1 {
      return None
    }
    total = total * y1
  }
  Some(total)
}

///|
/// 確定 garbling 窮舉搜尋（映射 Y2 → Y1；|Y1|^{|Y2|} > 10000 時中止）。
pub fn garbling_det(e1 : Kernel, e2 : Kernel) -> Kernel? {
  if e1.rows != e2.rows {
    abort("garbling_det: experiments must share Ω")
  }
  let y1 = e1.cols
  let y2 = e2.cols
  let total = match det_search_space(y1, y2) {
    Some(t) => t
    None => abort("garbling_det: search space |Y1|^|Y2| exceeds 10000")
  }
  let mut counter = 0
  while counter < total {
    let code = counter
    let g = Kernel(rows=y2, cols=y1, fn(r, c) {
      let mut t = code
      let mut k = 0
      while k < r {
        t = t / y1
        k = k + 1
      }
      if t % y1 == c {
        1.0
      } else {
        0.0
      }
    })
    if garbling_residual(e1, e2, g) <= 1.0e-9 {
      return Some(g)
    }
    counter = counter + 1
  }
  None
}

///|
/// 構造：e2 為隨機同構時 g = e1 ∘ e2†。
pub fn garbling_push(e1 : Kernel, e2 : Kernel) -> Kernel? {
  if e1.rows != e2.rows || !is_stochastic_iso(e2) {
    return None
  }
  let g = compose(e1, dagger_iso(e2))
  if garbling_residual(e1, e2, g) <= 1.0e-9 {
    Some(g)
  } else {
    None
  }
}

///|
/// 構造：e1 各列全同（常數實驗）時取常數行 g（對任意 e2 成立）。
pub fn garbling_const(e1 : Kernel, e2 : Kernel) -> Kernel? {
  if e1.rows != e2.rows {
    return None
  }
  for i in 1..<e1.rows {
    for j in 0..<e1.cols {
      if (at(e1, i, j) - at(e1, 0, j)).abs() > 1.0e-9 {
        return None
      }
    }
  }
  let g = Kernel(rows=e2.cols, cols=e1.cols, fn(_, c) { at(e1, 0, c) })
  if garbling_residual(e1, e2, g) <= 1.0e-9 {
    Some(g)
  } else {
    None
  }
}

///|
/// 證偽證書（音訊：true ⟹ 不存在任何隨機 garbling）。
pub fn certify_no_garbling(e1 : Kernel, e2 : Kernel) -> Bool {
  if e1.rows != e2.rows {
    return false
  }
  // R-pin：e2 確定 → 每個 y2 的纖維上 e1 列必須全同
  if is_deterministic(e2) {
    for y2 in 0..<e2.cols {
      let mut base = -1
      for w in 0..<e1.rows {
        if (at(e2, w, y2) - 1.0).abs() <= 1.0e-9 {
          if base < 0 {
            base = w
          } else {
            for j in 0..<e1.cols {
              if (at(e1, w, j) - at(e1, base, j)).abs() > 1.0e-9 {
                return true
              }
            }
          }
        }
      }
    }
    return false
  }
  // R-rows：e2 各列全同而 e1 列有相異者
  let mut e2_const = true
  for w in 1..<e2.rows {
    for j in 0..<e2.cols {
      if (at(e2, w, j) - at(e2, 0, j)).abs() > 1.0e-9 {
        e2_const = false
      }
    }
  }
  if e2_const {
    for w in 1..<e1.rows {
      for j in 0..<e1.cols {
        if (at(e1, w, j) - at(e1, 0, j)).abs() > 1.0e-9 {
          return true
        }
      }
    }
  }
  false
}

///|
/// 布萊克威爾序判定（Some 皆經殘差核驗；None＝未找到或超出搜尋範圍，
/// 否證另用 certify_no_garbling）。
pub fn blackwell_le(e1 : Kernel, e2 : Kernel) -> Kernel? {
  match garbling_push(e1, e2) {
    Some(g) => return Some(g)
    _ => ()
  }
  match garbling_const(e1, e2) {
    Some(g) => return Some(g)
    _ => ()
  }
  // 不同 Ω 交給 garbling_det 中止；同 Ω 而超出窮舉上限則回未定
  if e1.rows == e2.rows && det_search_space(e1.cols, e2.cols) is None {
    return None
  }
  garbling_det(e1, e2)
}

///|
/// 實驗的纖維類別（依列相等分類；確定實驗即輸出纖維）。
pub fn fiber_class(e : Kernel) -> Array[Int32] {
  let cls = Array::make(e.rows, -1)
  let mut next = 0
  for i in 0..<e.rows {
    if cls[i] < 0 {
      cls[i] = next
      for j in (i + 1)..<e.rows {
        if cls[j] < 0 {
          let mut same = true
          for c in 0..<e.cols {
            if (at(e, i, c) - at(e, j, c)).abs() > 1.0e-9 {
              same = false
            }
          }
          if same {
            cls[j] = next
          }
        }
      }
      next = next + 1
    }
  }
  cls
}

///|
/// 分割細化：class2 的每個纖維都含於 class1 的某纖維
/// （class2[i]=class2[j] ⟹ class1[i]=class1[j]）。
pub fn refines(class2 : Array[Int32], class1 : Array[Int32]) -> Bool {
  if class2.length() != class1.length() {
    return false
  }
  let n = class2.length()
  for i in 0..<n {
    for j in 0..<n {
      if class2[i] == class2[j] && class1[i] != class1[j] {
        return false
      }
    }
  }
  true
}

///|
/// ===== 三空間特化（普適定理置換：T-bl-1..4 → 正交／對偶／商） =====
///   [正交空間] T-bl-5 `bl_orth_check`：確定實驗的拉回 e*（沿纖維求和）
///     之正規化 Π = E Eᵀ/d 為正交投影（對稱冪等）；Blackwell 序
///     ⟺ 投影像包含（e1 ⪯ e2 ⟹ im e2* ⊆ im e1*，交換固定 + 反向見證）。
///   [對偶空間] T-bl-6 `bl_dual_check`：決策價值配對——序 ⇒ 全體有界
///     支付下 V(e1) ≤ V(e2)；嚴格分離支付見證反序失效；經 g 之
///     兩路徑同值（g-中介配對）。
///   [商空間]   T-bl-7 `bl_quot_check`：纖維商第一同構 e = m∘canon
///     （殘差 0）＋ 交換方形 γ∘[e2] = [e1]（商映射良定 ⇔ 纖維細化）。

///|
/// 拉回算子 e*：ℝ^Y → ℝ^Ω（(e*f)(ω) = Σ_y e(y|ω) f(y)）。
fn pullback(e : Kernel, f : Array[Double]) -> Array[Double] {
  Array::makei(e.rows, fn(w) {
    let mut s = 0.0
    for y in 0..<e.cols {
      s = s + at(e, w, y) * f[y]
    }
    s
  })
}

///|
/// 正規化投影 Π = (1/d)·E Eᵀ（d = 平均纖維長；此處以固定點迭代不動性
/// 與對稱性驗證，d 取實測纖維大小）。
fn orth_pull_project(e : Kernel, h : Array[Double]) -> Array[Double] {
  // 同纖維求和：Σ_{ω'∼ω} h(ω')（正規化由呼叫端除以纖維長）
  let out = Array::make(e.rows, 0.0)
  for w in 0..<e.rows {
    let mut s = 0.0
    for w2 in 0..<e.rows {
      //同纖維判定：列相同
      let mut same = true
      for y in 0..<e.cols {
        if (at(e, w, y) - at(e, w2, y)).abs() > 1.0e-9 {
          same = false
        }
      }
      if same {
        s = s + h[w2]
      }
    }
    out[w] = s
  }
  out
}

///|
/// 纖維長（列 i 之同列計數）。
fn fiber_len(e : Kernel, w : Int32) -> Int32 {
  let mut c = 0
  for w2 in 0..<e.rows {
    let mut same = true
    for y in 0..<e.cols {
      if (at(e, w, y) - at(e, w2, y)).abs() > 1.0e-9 {
        same = false
      }
    }
    if same {
      c = c + 1
    }
  }
  c
}

///|
/// 決策價值：V(e) = Σ_y max_a Σ_ω μ(ω)·e(y|ω)·W(a,ω)（支付 W：|A|×|Ω|）。
fn exp_value(
  e : Kernel,
  mu : Array[Double],
  w : Array[Array[Double]],
) -> Double {
  let mut v = 0.0
  for y in 0..<e.cols {
    let mut best = -1.0e300
    for a in 0..<w.length() {
      let mut s = 0.0
      for om in 0..<e.rows {
        s = s + mu[om] * at(e, om, y) * w[a][om]
      }
      if s > best {
        best = s
      }
    }
    v = v + best
  }
  v
}

///|
/// T-bl-5 正交特化：投影對稱冪等 + 序 ⟺ 像包含。
pub fn bl_orth_check() -> Bool {
  let fine = Kernel::det([0, 1, 2, 3], cod=4)
  let coarse = Kernel::det([0, 0, 1, 1], cod=4)
  let h = [1.5, -0.5, 2.0, 0.25]
  let g = [-1.0, 0.75, 0.5, 1.25]
  let mut ok = true
  for e in [fine, coarse] {
    let d = fiber_len(e, 0)
    // 對稱冪等（Π = (1/d)Σ同纖維）
    let ph = orth_pull_project(e, h)
    let phn = Array::makei(e.rows, fn(w) { ph[w] / d.to_double() })
    let pph = Array::makei(e.rows, fn(w) {
      orth_pull_project(e, phn)[w] / d.to_double()
    })
    for w in 0..<e.rows {
      if (pph[w] - phn[w]).abs() > 1.0e-12 {
        ok = false
      }
    }
    let pg = Array::makei(e.rows, fn(w) {
      orth_pull_project(e, g)[w] / d.to_double()
    })
    let mut lhs = 0.0
    let mut rhs = 0.0
    for w in 0..<e.rows {
      lhs = lhs + phn[w] * g[w]
      rhs = rhs + h[w] * pg[w]
    }
    if (lhs - rhs).abs() > 1.0e-12 {
      ok = false
    }
    // 平凡纖維（fine）：Π = id
    if d == 1 {
      for w in 0..<e.rows {
        if (phn[w] - h[w]).abs() > 1.0e-12 {
          ok = false
        }
      }
    }
  }
  // 序 ⟺ 像包含：coarse ⪯ fine ⟹ fine* 之拉回固定 coarse* 之像
  let pc = orth_pull_project(coarse, h)
  let pcf = pullback(fine, pc) // fine* 恆等像（det identity）
  for w in 0..<4 {
    if (pcf[w] - pc[w]).abs() > 1.0e-12 {
      ok = false
    }
  }
  // 反向見證：coarse*∘fine* ≠ fine*（generic）
  let pf = pullback(fine, h) // = h
  let pfp = orth_pull_project(coarse, pf)
  let mut differs = false
  for w in 0..<4 {
    if (pfp[w] - pf[w]).abs() > 1.0e-6 {
      differs = true
    }
  }
  // 序錨
  let ordered = blackwell_le(coarse, fine) is Some(_)
  ok && differs && ordered
}

///|
/// T-bl-6 對偶特化：決策價值配對（序、嚴格分離、g-中介同值）。
pub fn bl_dual_check() -> Bool {
  let fine = Kernel::det([0, 1, 2, 3], cod=4)
  let coarse = Kernel::det([0, 0, 1, 1], cod=4)
  let mu = [0.25, 0.25, 0.25, 0.25]
  let w_id = [
    [1.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0],
    [0.0, 0.0, 0.0, 1.0],
  ]
  let w_blk = Array::makei(4, fn(a) {
    Array::makei(4, fn(om) { if (a < 2) == (om < 2) { 1.0 } else { 0.0 } })
  })
  let w_rnd = Array::makei(4, fn(a) {
    Array::makei(4, fn(om) { ((a * 3 + om * 5) % 4).to_double() * 0.3 })
  })
  let mut ok = true
  for w in [w_id, w_blk, w_rnd] {
    let vf = exp_value(fine, mu, w)
    let vc = exp_value(coarse, mu, w)
    if vc > vf + 1.0e-12 {
      ok = false
    }
  }
  // 嚴格分離：identity 支付下 fine 嚴格優於 coarse（反序失效之對偶證書）
  let strict = exp_value(fine, mu, w_id) - exp_value(coarse, mu, w_id)
  if strict <= 1.0e-6 {
    ok = false
  }
  // g-中介同值：coarse = g∘fine 之兩路徑價值一致
  match blackwell_le(coarse, fine) {
    Some(gg) => {
      let e1b = compose(gg, fine)
      let d0 = (exp_value(e1b, mu, w_id) - exp_value(coarse, mu, w_id)).abs()
      if d0 > 1.0e-12 {
        ok = false
      }
    }
    None => ok = false
  }
  ok
}

///|
/// T-bl-7 商特化：纖維商第一同構 + 交換方形。
pub fn bl_quot_check() -> Bool {
  let mut ok = true
  for case in 0..<3 {
    let table = if case == 0 {
      [0, 2, 0, 2]
    } else if case == 1 {
      [0, 0, 1, 1]
    } else {
      [0, 1, 2, 3]
    }
    let e = Kernel::det(table, cod=if case == 2 { 4 } else { 3 })
    let cls = fiber_class(e)
    let nc = n_fiber_classes(cls)
    // 滿射 canon：Ω → 類；單射 m：類 → 像
    let canon = Kernel::det(cls, cod=nc)
    let ys = Array::make(nc, -1)
    for w in 0..<e.rows {
      ys[cls[w]] = at_e_y(e, w)
    }
    let m = Kernel(rows=nc, cols=e.cols, fn(c, y) {
      if ys[c] == y {
        1.0
      } else {
        0.0
      }
    })
    // e = m∘canon（第一同構）
    if max_diff(e, compose(m, canon)) > 1.0e-12 {
      ok = false
    }
    // 單射見證：m 各列 one-hot、無重複像
    for c in 0..<nc {
      let mut ones = 0
      for y in 0..<e.cols {
        if (at(m, c, y) - 1.0).abs() <= 1.0e-12 {
          ones = ones + 1
        }
      }
      if ones != 1 {
        ok = false
      }
    }
  }
  // 交換方形：fine → coarse（序方向）
  let fine = Kernel::det([0, 1, 2, 3], cod=4)
  let coarse = Kernel::det([0, 0, 1, 1], cod=4)
  let cf = fiber_class(fine)
  let cc = fiber_class(coarse)
  if !refines(cf, cc) {
    return false // 前提：fine 纖維細化 coarse
  }
  let nf = n_fiber_classes(cf)
  let nc2 = n_fiber_classes(cc)
  let canon_f = Kernel::det(cf, cod=nf)
  let canon_c = Kernel::det(cc, cod=nc2)
  // γ：fine 類 → coarse 類（良定：細化保證單值）
  let gamma = Kernel(rows=nf, cols=nc2, fn(a, b) {
    let mut hit = false
    for w in 0..<4 {
      if cf[w] == a && cc[w] == b {
        hit = true
      }
    }
    if hit {
      1.0
    } else {
      0.0
    }
  })
  if max_diff(compose(gamma, canon_f), canon_c) > 1.0e-12 {
    ok = false
  }
  // 反向：非細化 → 無單值 γ（功能障礙見證）
  if refines(cc, cf) {
    // coarse 與 fine 同細化（僅當同分割；此夾具不同）→ 不應發生
    ok = false
  }
  ok
}

///|
/// 類別數（fiber_class 之壓縮類數）。
fn n_fiber_classes(cls : Array[Int32]) -> Int32 {
  let mut k = 0
  for c in cls {
    if c + 1 > k {
      k = c + 1
    }
  }
  k
}

///|
/// 確定實驗第 w 列之輸出（列 one-hot：取唯一 y）。
fn at_e_y(e : Kernel, w : Int32) -> Int32 {
  for y in 0..<e.cols {
    if (at(e, w, y) - 1.0).abs() <= 1.0e-9 {
      return y
    }
  }
  abort("at_e_y: not deterministic")
}
