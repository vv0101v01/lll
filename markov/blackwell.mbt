///|
/// 布萊克威爾序（Blackwell order）。
/// 實驗 e : Ω → Y；e1 ⪯ e2 ⇔ ∃ 馬可夫核 g : Y2 → Y1，e1 = g ∘ e2。
/// g 的存在是線性可行性問題，故以 `farkas` 完整判定，兩種答案都附可獨立
/// 檢查的憑證：
///   可粗化   粗化核 g，核驗 ‖g∘e2 − e1‖ ≤ 1e-9；
///   不可粗化 決策問題 w(ω, a)：均勻先驗下用 e1 的最優收益嚴格高於用 e2。
/// 定理：
///   T-bl-1 自反（g = id）與傳遞性（g₁₂ ∘ g₂₃）。
///   T-bl-2 確定實驗：e1 ⪯ e2（任一 g）⟺ fiber(e2) 細化 fiber(e1)。
///   T-bl-3 無噪 ⪯ 有噪；反向由決策問題證偽（信息不減）。
///   T-bl-4 非可比對：兩個方向各有一個決策問題證偽。
///   T-bl-5 【Blackwell–Sherman–Stein】e1 ⪯̸ e2 ⟺ 存在 w 使 V(e1;w) > V(e2;w)，
///          V(e;w) = Σ_y max_a Σ_ω w(ω,a)·e(ω,y)。
///          法卡斯憑證 (w, v) 滿足 Σ_ω w(ω,a)e2(ω,y) + v(y) ≤ 0 與
///          ⟨w, e1⟩ + Σv > 0，故 V(e1;w) ≥ ⟨w, e1⟩ > −Σv ≥ V(e2;w)。

///|
/// 殘差 ‖e1 − g∘e2‖（garbling 合法性檢查）。
pub fn garbling_residual(e1 : Kernel, e2 : Kernel, g : Kernel) -> Double {
  if e1.rows != e2.rows || g.rows != e2.cols || g.cols != e1.cols {
    abort("garbling_residual: shape mismatch")
  }
  max_diff(e1, compose(g, e2))
}

///|
/// 決策值 V(e;w) = Σ_y max_a Σ_ω w(ω,a)·e(ω,y)：看到 y 後選最優行動的收益。
pub fn decision_value(e : Kernel, w : Kernel) -> Double {
  guard e.rows == w.rows else {
    abort("decision_value: experiment and payoff must share Ω")
  }
  let score = matmul(transpose(e), w)
  let mut v = 0.0
  for y in 0..<score.rows {
    let mut best = at(score, y, 0)
    for a in 1..<score.cols {
      best = max_err(best, at(score, y, a))
    }
    v = v + best
  }
  v
}

///|
/// e1 ⪯ e2 的判定結果與憑證。
pub enum Comparison {
  Garbled(Kernel) // e1 = g ∘ e2
  Separated(Kernel) // 收益 w：V(e1;w) > V(e2;w)
}

///|
/// T-bl-5 完整判定。
pub fn blackwell(e1 : Kernel, e2 : Kernel) -> Comparison {
  guard e1.rows == e2.rows else {
    abort("blackwell: experiments must share Ω")
  }
  let (n, y1, y2) = (e1.rows, e1.cols, e2.cols)
  // 未知 g(y, a) ≥ 0。列：Σ_y e2(ω,y)·g(y,a) = e1(ω,a)；Σ_a g(y,a) = 1
  let system = Kernel(rows=n * y1 + y2, cols=y2 * y1, (r, c) => {
    let (y, a) = (c / y1, c % y1)
    if r < n * y1 {
      if r % y1 == a {
        at(e2, r / y1, y)
      } else {
        0.0
      }
    } else if r - n * y1 == y {
      1.0
    } else {
      0.0
    }
  })
  let rhs = Array::makei(n * y1 + y2, r => {
    if r < n * y1 {
      at(e1, r / y1, r % y1)
    } else {
      1.0
    }
  })
  match farkas(system, rhs) {
    Point(x) => Garbled(normalize_rows(Kernel::flat(rows=y2, cols=y1, x)))
    Refuted(y) => {
      // 收益只在正比例下有意義：縮放到最大絕對值 1
      let top = y.fold(init=1.0e-300, (m, x) => max_err(m, x.abs()))
      Separated(Kernel(rows=n, cols=y1, (w, a) => y[w * y1 + a] / top))
    }
  }
}

///|
/// 粗化見證；`None` 表示不可粗化（憑證另由 `certify_no_garbling` 給出）。
pub fn blackwell_le(e1 : Kernel, e2 : Kernel) -> Kernel? {
  match blackwell(e1, e2) {
    Garbled(g) if garbling_residual(e1, e2, g) <= 1.0e-9 => Some(g)
    _ => None
  }
}

///|
/// 證偽憑證：使 e1 嚴格優於 e2 的收益；存在即不可能有任何隨機 garbling。
pub fn certify_no_garbling(e1 : Kernel, e2 : Kernel) -> Kernel? {
  match blackwell(e1, e2) {
    Separated(w) if decision_value(e1, w) > decision_value(e2, w) + 1.0e-9 =>
      Some(w)
    _ => None
  }
}

///|
/// 第 i、j 兩列是否相同（容差 1e-9；含 NaN 的列不與任何列相同）。
fn same_row(e : Kernel, i : Int32, j : Int32) -> Bool {
  for c in 0..<e.cols {
    if !((at(e, i, c) - at(e, j, c)).abs() <= 1.0e-9) {
      return false
    }
  }
  true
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
          if same_row(e, i, j) {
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
