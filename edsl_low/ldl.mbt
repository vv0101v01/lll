///|
/// ================================================================
/// 對稱正定稀疏矩陣的 LDLᵀ 分解（最小度消去序）
/// ---------------------------------------------------------------
/// 與離散側的變數消去是同一個圖論過程：消去頂點 k 使其鄰居兩兩相連，
/// 成本 Σ_k deg(k)²，只取決於消去序的誘導寬度。樹狀結構無填充，為線性時間。
/// 定理：
///   T-low-ldl-1 PAPᵀ = LDLᵀ；解的後向誤差為 O(ε‖A‖)，不隨條件數增長。
///   T-low-ldl-2 樹（含路徑）的最小度序每步消去葉節點，填充為 0。

///|
/// 分解結果：依消去序的主元與 L 的各行（只存非零列）。
struct Ldl {
  order : Array[Int32]
  pivot : Array[Double]
  cols : Array[Array[(Int32, Double)]]
}

///|
/// rows[i] 為第 i 列的非零元（行號 → 值），須對稱且含對角。主元非正時中止。
pub fn Ldl::Ldl(rows : Array[Map[Int32, Double]]) -> Ldl {
  let n = rows.length()
  let a = rows.map(r => r.copy())
  let live = Array::make(n, true)
  let order = []
  let pivot = []
  let cols = []
  for _ in 0..<n {
    let mut k = -1
    for i in 0..<n {
      if live[i] && (k < 0 || a[i].length() < a[k].length()) {
        k = i
      }
    }
    live[k] = false
    let p = a[k].get(k).unwrap_or(0.0)
    guard p > 0.0 else { abort("Ldl: matrix is not positive definite") }
    let near = [ for e in a[k].to_array() if e.0 != k => e ]
    for e in near {
      let (i, w) = e
      let row = a[i]
      row.remove(k)
      for f in near {
        let (j, x) = f
        row[j] = row.get(j).unwrap_or(0.0) - w * x / p
      }
    }
    order.push(k)
    pivot.push(p)
    cols.push(near.map(e => (e.0, e.1 / p)))
  }
  { order, pivot, cols, }
}

///|
/// 解 A·x = b。
pub fn Ldl::solve(self : Ldl, b : Array[Double]) -> Array[Double] {
  guard b.length() == self.order.length() else {
    abort("Ldl::solve: rhs length mismatch")
  }
  let x = b.copy()
  for t, k in self.order {
    for e in self.cols[t] {
      x[e.0] -= e.1 * x[k]
    }
  }
  for t in self.order.length()>..0 {
    let k = self.order[t]
    let mut s = x[k] / self.pivot[t]
    for e in self.cols[t] {
      s -= e.1 * x[e.0]
    }
    x[k] = s
  }
  x
}

///|
/// L 嚴格下三角部分的非零數；減去 A 的即為填充。
pub fn Ldl::stored(self : Ldl) -> Int32 {
  self.cols.fold(init=0, (s, c) => s + c.length())
}
