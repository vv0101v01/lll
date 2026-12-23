///|
/// 確定性態射（deterministic morphisms）：f: X→Y 每行恰一個 1、餘為 0。
/// 定理（本檔測試驗證）：
///   T-det-1  確定態射對 ∘、⊗、⟨·,·⟩ 封閉（確定性子範疇為單範疇）。
///   T-det-2  copy 與 discard 皆確定（Δ,! ∈ Det）。
///   T-det-3  【特徵定理】f 保 copy（law_copy_naturality = 0）⟺ f 確定。
///            證明要點：Δ∘f 之第 x 列為 f(x) 的對角耦合；(f⊗f)∘Δ 為 f(x)⊗f(x)；
///            兩者相等 ⟺ f(x) 為點質量（對角測度 = 乘積測度 ⟺ 單點）。
///   T-det-4  確定態射的合成仍是確定態射（矩陣論：單行 0/1 矩陣乘法封閉）。

///|
/// 由映射表建構確定態射：table[x] ∈ [0, y) 指定唯一像。
pub fn Kernel::det(table : Array[Int32], cod~ : Int32) -> Kernel {
  let x = table.length()
  if x < 1 || cod < 1 {
    abort("Kernel::det: empty object")
  }
  for t in table {
    if t < 0 || t >= cod {
      abort("Kernel::det: table entry out of range")
    }
  }
  Kernel(rows=x, cols=cod, (i, j) => if table[i] == j { 1.0 } else { 0.0 })
}

///|
/// 確定性判定：每行恰有一個 ≈1、其餘 ≈0（每個輸入狀態有唯一像）。
pub fn is_deterministic(f : Kernel) -> Bool {
  for i in 0..<f.rows {
    let mut ones = 0
    for j in 0..<f.cols {
      let x = at(f, i, j)
      if (x - 1.0).abs() <= 1.0e-9 {
        ones = ones + 1
      } else if !(x.abs() <= 1.0e-9) {
        return false
      }
    }
    if ones != 1 {
      return false
    }
  }
  true
}
