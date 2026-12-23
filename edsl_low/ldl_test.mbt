// 稀疏 LDLᵀ：與稠密乘積對照、樹無填充、極端條件數

///|
/// 帶權圖拉普拉斯加對角 shift。
fn laplace(
  n : Int32,
  edges : Array[(Int32, Int32, Double)],
  shift : Double,
) -> Array[Map[Int32, Double]] {
  let rows = Array::makei(n, i => Map([(i, shift)]))
  for e in edges {
    let (u, v, w) = e
    for p in [(u, v), (v, u)] {
      let (i, j) = p
      rows[i][i] = rows[i].get(i).unwrap_or(0.0) + w
      rows[i][j] = rows[i].get(j).unwrap_or(0.0) - w
    }
  }
  rows
}

///|
fn apply(a : Array[Map[Int32, Double]], x : Array[Double]) -> Array[Double] {
  a.map(row => {
    let mut s = 0.0
    for j, w in row {
      s += w * x[j]
    }
    s
  })
}

///|
test "T-low-ldl-1 解代回等於右端：隨機圖" {
  let draw = @markov.random_kernel(20, 20, 818)
  let edges = []
  for i in 0..<20 {
    for j in 0..<i {
      let w = @markov.at(draw, i, j) * 40.0
      if w > 2.4 {
        edges.push((i, j, w))
      }
    }
  }
  let a = laplace(20, edges, 0.5)
  let b = Array::makei(20, i => (i * 7 % 5).to_double() - 2.0)
  let x = @edsl_low.Ldl(a).solve(b)
  for i, y in apply(a, x) {
    assert_true((y - b[i]).abs() <= 1.0e-12)
  }
}

///|
test "T-low-ldl-2 樹無填充；環只多 n−3 個非零元" {
  let n = 200
  let tree = [ for v in 1..<n => (v, (v - 1) / 3, 1.0) ]
  assert_eq(@edsl_low.Ldl(laplace(n, tree, 1.0)).stored(), n - 1)
  let ring = [ for v in 0..<n => (v, (v + 1) % n, 1.0) ]
  assert_eq(@edsl_low.Ldl(laplace(n, ring, 1.0)).stored(), 2 * n - 3)
}

///|
test "T-low-ldl-1 權重比 1e6：串聯電阻的電位有閉式" {
  // 路徑兩端接地（強度 1e3），權重在 1e-3 與 1e3 之間交替，中點注入單位電流
  let n = 101
  let w = v => if v % 2 == 0 { 1.0e-3 } else { 1.0e3 }
  let a = laplace(n, [ for v in 0..<(n - 1) => (v, v + 1, w(v)) ], 0.0)
  for v in [0, n - 1] {
    a[v][v] = a[v].get(v).unwrap() + 1.0e3
  }
  let b = Array::makei(n, i => if i == 50 { 1.0 } else { 0.0 })
  let x = @edsl_low.Ldl(a).solve(b)
  // 兩側總電阻（含接地）相同，並聯得其半。組裝對角元時已有
  // 1e3·ε/1e-3 ≈ 1e-10 的相對捨入，此為資料精度的下限
  let side = 25.0 * (1.0e3 + 1.0e-3) + 1.0e-3
  assert_true((x[50] / (side / 2.0) - 1.0).abs() <= 1.0e-8, msg="\{x[50]}")
}

///|
test "panic Ldl 拒絕不定矩陣" {
  ignore(@edsl_low.Ldl([Map([(0, 1.0), (1, 2.0)]), Map([(0, 2.0), (1, 1.0)])]))
}
