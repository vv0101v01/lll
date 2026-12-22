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
    let g = mk_kernel(y2, y1, fn(r, c) {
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
  let g = mk_kernel(e2.cols, e1.cols, fn(_, c) { at(e1, 0, c) })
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
