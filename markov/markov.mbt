///|
/// ================================================================
/// 公理層：馬可夫範疇（Markov category）
/// ---------------------------------------------------------------
/// 宣告方式（謹慎區分）：本庫採「局部公理 + 可執行定律」而非全域假設——
/// 對象為有限狀態空間（以 Int ≥ 1 表示），態射為列隨機核（CSR 表示）；
/// 每條範疇論公理以 `law_*` 函式給出殘差（0 = 成立），由測試與
/// `standard.axiom_report` 執行驗證。此為可計算模型（FinStoch）上
/// 的局部公理宣告，不宣稱任意馬可夫範疇皆可如此表示。
///
/// 公理組：
///   (A1) 範疇：id 為單位、∘ 結合（law_id_*, law_assoc）
///   (A2) 對稱單範疇：swap 對合、reassoc 互逆、⊗ 函子性（law_swap_*, law_tensor_*）
///   (A3) 交換餘代數（comonoid）：Δ 結合/餘交換、! 餘單位（law_copy_*）
///   (A4) 單位終結：恰有一個 X → 1 態射（law_discard_unique）
///   (A5) Δ 的自然性【不成立為公理】：law_copy_naturality(f) = 0 ⟺ f 確定；
///        於 Stoch 中一般態射不保 copy，故馬可夫範疇【不可】宣告 copy 自然性
///        （那會塌縮為全確定性範疇）。此處謹慎宣告：copy 僅為餘代數結構，
///        其自然性是【定理】且等價於確定性（見 det.mbt 測試）。
pub struct Kernel {
  rows : Int32 // |X| 定義域
  cols : Int32 // |Y| 值域
  buf : Array[Double] // 底層緩衝（可與其他核共享）
  off : Int32 // 元素 (0,0) 在緩衝中的偏移
  rs : Int32 // 列距（row stride；一般 = 緩衝行寬，切片時保留外層行寬）
  cs : Int32 // 行距（col stride；一般 = 1）
  tag : Int32 // 編碼標籤（EncodingTag：0 未標記、1 主序乘積、2 緊密 rank、3 步長、4 雙生序、5 競技場）
}

///|
/// 分佈 Dist X = 態射 1 → X，即單列列隨機核（type alias，結構性不變量
/// 由建構子保證）。
type Dist = Kernel

///|
pub fn at(k : Kernel, i : Int32, j : Int32) -> Double {
  k.buf[k.off + i * k.rs + j * k.cs]
}

///|
/// 以元素函式建構核（分配新緩衝）。
pub fn Kernel::Kernel(
  rows~ : Int32,
  cols~ : Int32,
  f : (Int32, Int32) -> Double,
) -> Kernel {
  if rows < 1 || cols < 1 {
    abort("Kernel: empty object (sizes must be >= 1)")
  }
  let buf = Array::make(rows * cols, 0.0)
  for i in 0..<rows {
    for j in 0..<cols {
      buf[i * cols + j] = f(i, j)
    }
  }
  { rows, cols, buf, off: 0, rs: cols, cs: 1, tag: 0, }
}

///|
/// 零複製建構：直接採用呼叫者緩衝（不複製資料）。
pub fn Kernel::flat(
  rows~ : Int32,
  cols~ : Int32,
  buf : Array[Double],
) -> Kernel {
  if buf.length() != rows * cols {
    abort("Kernel::flat: buffer length mismatch")
  }
  Kernel::view(rows~, cols~, buf)
}

///|
/// 零複製切片：以既有核之緩衝與偏移構造子核（ℝ^{r×c} 子空間之包含，
/// 帶偏移 t = off）。資料不搬移——寫入切片即寫入原核（別名語意）。
/// 範圍檢查：rows ≤ r、cols ≤ c、off + (rows−1)·c + cols ≤ buf.length。
pub fn subkernel(
  k : Kernel,
  r0 : Int32,
  c0 : Int32,
  rows : Int32,
  cols : Int32,
) -> Kernel {
  if r0 < 0 ||
    c0 < 0 ||
    rows < 1 ||
    cols < 1 ||
    r0 + rows > k.rows ||
    c0 + cols > k.cols {
    abort("subkernel: slice out of range")
  }
  Kernel::{
    rows,
    cols,
    buf: k.buf,
    off: k.off + r0 * k.rs + c0 * k.cs,
    rs: k.rs,
    cs: k.cs,
    tag: k.tag,
  }
}

///|
/// 零複製視圖建構：以外部共享緩衝 + 偏移構造核（不複製資料）。
pub fn Kernel::view(
  rows~ : Int32,
  cols~ : Int32,
  off~ : Int32 = 0,
  buf : Array[Double],
) -> Kernel {
  if rows < 1 || cols < 1 {
    abort("Kernel::view: empty object (sizes must be >= 1)")
  }
  if off < 0 || off + rows * cols > buf.length() {
    abort("Kernel::view: buffer range mismatch")
  }
  { rows, cols, buf, off, rs: cols, cs: 1, tag: 0, }
}

///|
/// 零複製步長視圖：元素 (i, j) 位於 buf[off + i·rs + j·cs]。
/// 每個元素都須落在緩衝內，故越界的佈局無法建構。
pub fn Kernel::strided(
  rows~ : Int32,
  cols~ : Int32,
  rs~ : Int32,
  cs~ : Int32,
  off~ : Int32 = 0,
  tag~ : Int32 = 0,
  buf : Array[Double],
) -> Kernel {
  if rows < 1 || cols < 1 || rs < 1 || cs < 1 || off < 0 {
    abort("Kernel::strided: shape and strides must be positive")
  }
  if off + (rows - 1) * rs + (cols - 1) * cs >= buf.length() {
    abort("Kernel::strided: layout out of range")
  }
  { rows, cols, buf, off, rs, cs, tag, }
}

///|
/// 連續佈局判定：rs = cols 且 cs = 1（列主序無跨距，可直接平面讀寫）。
pub fn is_contiguous(k : Kernel) -> Bool {
  k.cs == 1 && k.rs == k.cols
}

///|
/// 取得緊湊的 row-major 載荷陣列：可共享則【零拷貝】回傳原緩衝
/// （off = 0 且長度恰為 rows·cols）；否則才配置緊湊副本。
pub fn contiguous_buf(k : Kernel) -> Array[Double] {
  if is_contiguous(k) && k.off == 0 && k.buf.length() == k.rows * k.cols {
    k.buf
  } else {
    Array::makei(k.rows * k.cols, fn(t) { at(k, t / k.cols, t % k.cols) })
  }
}

///|
/// 列隨機校驗：所有元素 ≥ 0、每行（固定定義域狀態）之元素和 ≈ 1、無 NaN。
pub fn is_stochastic(k : Kernel) -> Bool {
  for i in 0..<k.rows {
    let mut s = 0.0
    for j in 0..<k.cols {
      let x = at(k, i, j)
      if x.is_nan() || x < 0.0 {
        return false
      }
      s = s + x
    }
    if !((s - 1.0).abs() <= 1.0e-9) {
      return false
    }
  }
  true
}

///|
pub fn max_diff(a : Kernel, b : Kernel) -> Double {
  if a.rows != b.rows || a.cols != b.cols {
    abort("max_diff: shape mismatch")
  }
  let mut d = 0.0
  for i in 0..<a.rows {
    for j in 0..<a.cols {
      let e = (at(a, i, j) - at(b, i, j)).abs()
      d = max_err(d, e)
    }
  }
  d
}

///|
/// 兩個誤差取較大者；任一為 NaN 就回傳 NaN，不讓算壞的殘差冒充 0。
pub fn max_err(a : Double, b : Double) -> Double {
  if a.is_nan() || a > b {
    a
  } else {
    b
  }
}

///|
/// 單位態射 id_X。
pub fn idn(n : Int32) -> Kernel {
  Kernel(rows=n, cols=n, fn(i, j) { if i == j { 1.0 } else { 0.0 } })
}

///|
/// 合成 g ∘ f（先 f 後 g）。形状不合即中止（型別層不變量）。
pub fn compose(g : Kernel, f : Kernel) -> Kernel {
  if f.cols != g.rows {
    abort("compose: shape mismatch f.cols != g.rows")
  }
  Kernel(rows=f.rows, cols=g.cols, fn(i, j) {
    let mut acc = 0.0
    for m in 0..<f.cols {
      acc = acc + at(f, i, m) * at(g, m, j)
    }
    acc
  })
}

///|
/// 推前分佈（pushforward）：μ: 1→X 沿 f: X→Y 得 f_*μ = f ∘ μ。
pub fn pushforward(mu : Kernel, f : Kernel) -> Kernel {
  if mu.rows != 1 {
    abort("pushforward: mu must be a Dist (single row)")
  }
  compose(f, mu)
}

///|
/// 單列分佈建構（校驗非負與歸一）。
pub fn Kernel::dist(cols : Int32, f : (Int32) -> Double) -> Dist {
  let k = Kernel(rows=1, cols~, (_, j) => f(j))
  if !is_stochastic(k) {
    abort("Kernel::dist: not a probability distribution")
  }
  k
}

///|
/// Dirac 分佈 δ_i（支援集恰為 {i}）。I：單元對象上的唯一態射 1→1。
pub fn dirac(cols : Int32, i : Int32) -> Dist {
  if i < 0 || i >= cols {
    abort("dirac: point out of range")
  }
  Kernel(rows=1, cols~, fn(_, j) { if j == i { 1.0 } else { 0.0 } })
}

///|
/// 均勻分佈。
pub fn uniform(cols : Int32) -> Dist {
  Kernel(rows=1, cols~, fn(_, _) { 1.0 / cols.to_double() })
}

///|
/// 張量 f ⊗ g：(X1×X2) → (Y1×Y2)；行/列編碼為主序（X1/Y1 主導）。
pub fn tensor(f : Kernel, g : Kernel) -> Kernel {
  Kernel(rows=f.rows * g.rows, cols=f.cols * g.cols, fn(r, c) {
    let i1 = r / g.rows
    let i2 = r % g.rows
    let j1 = c / g.cols
    let j2 = c % g.cols
    at(f, i1, j1) * at(g, i2, j2)
  })
}

///|
/// 編織 swap：X×Y → Y×X。
pub fn swap(x : Int32, y : Int32) -> Kernel {
  Kernel(rows=x * y, cols=y * x, fn(r, c) {
    let a = r / y
    let b = r % y
    if c == b * x + a {
      1.0
    } else {
      0.0
    }
  })
}

///|
/// 結合子 α：(X×Y)×Z → X×(Y×Z)。
pub fn assoc_l(x : Int32, y : Int32, z : Int32) -> Kernel {
  Kernel(rows=x * y * z, cols=x * y * z, fn(r, c) {
    let a = r / (y * z)
    let b = r / z % y
    let cc = r % z
    if c == a * (y * z) + b * z + cc {
      1.0
    } else {
      0.0
    }
  })
}

///|
/// 逆結合子 α⁻¹：X×(Y×Z) → (X×Y)×Z。
pub fn assoc_r(x : Int32, y : Int32, z : Int32) -> Kernel {
  Kernel(rows=x * y * z, cols=x * y * z, fn(r, c) {
    let a = r / (y * z)
    let b = r / z % y
    let cc = r % z
    if c == (a * y + b) * z + cc {
      1.0
    } else {
      0.0
    }
  })
}

///|
/// 投影 π₁：X×Y → X（one-hot 核）。
pub fn fst(x : Int32, y : Int32) -> Kernel {
  Kernel(rows=x * y, cols=x, fn(r, c) { if c == r / y { 1.0 } else { 0.0 } })
}

///|
/// 投影 π₂：X×Y → Y（one-hot 核）。
pub fn snd(x : Int32, y : Int32) -> Kernel {
  Kernel(rows=x * y, cols=y, fn(r, c) { if c == r % y { 1.0 } else { 0.0 } })
}

///|
/// 配對 ⟨f,g⟩（共輸入 fork）：X → A×B，兩輸出條件獨立。
pub fn pair(f : Kernel, g : Kernel) -> Kernel {
  if f.rows != g.rows {
    abort("pair: common input required")
  }
  Kernel(rows=f.rows, cols=f.cols * g.cols, fn(r, c) {
    let a = c / g.cols
    let b = c % g.cols
    at(f, r, a) * at(g, r, b)
  })
}

///|
/// 複製 Δ_X：X → X×X（餘代數結構；非自然——見 law_copy_naturality）。
pub fn copy(x : Int32) -> Kernel {
  Kernel(rows=x, cols=x * x, fn(r, c) { if c == r * x + r { 1.0 } else { 0.0 } })
}

///|
/// 捨棄 !_X：X → 1（單位對象終結，唯一態射）。
pub fn discard(x : Int32) -> Kernel {
  Kernel(rows=x, cols=1, fn(_, _) { 1.0 })
}

///|
/// 確定性態射保 copy 的殘差：‖Δ∘f − (f⊗f)∘Δ‖。
/// 定理（FinStoch）：殘差 = 0 ⟺ f 確定（測試見 det_test）。
pub fn law_copy_naturality(f : Kernel) -> Double {
  let lhs = compose(copy(f.cols), f)
  let rhs = compose(tensor(f, f), copy(f.rows))
  max_diff(lhs, rhs)
}

///|
/// 確定性態射保持 Δ 的判定。
pub fn preserves_copy(f : Kernel) -> Bool {
  law_copy_naturality(f) <= 1.0e-9
}

///|
/// ---------------------- (A1) 範疇公理 ----------------------
pub fn law_id_left(f : Kernel) -> Double {
  max_diff(compose(idn(f.cols), f), f)
}

///|
pub fn law_id_right(f : Kernel) -> Double {
  max_diff(compose(f, idn(f.rows)), f)
}

///|
/// h∘(g∘f) 與 (h∘g)∘f 之殘差（f:X→Y, g:Y→Z, h:Z→W）。
pub fn law_assoc(f : Kernel, g : Kernel, h : Kernel) -> Double {
  max_diff(compose(h, compose(g, f)), compose(compose(h, g), f))
}

///|
/// ---------------------- (A2) 單範疇公理 ----------------------
pub fn law_swap_involute(x : Int32, y : Int32) -> Double {
  let s = swap(x, y)
  max_diff(compose(swap(y, x), s), idn(x * y))
}

///|
pub fn law_reassoc(x : Int32, y : Int32, z : Int32) -> Double {
  max_diff(compose(assoc_r(x, y, z), assoc_l(x, y, z)), idn(x * y * z))
}

///|
/// (g1∘f1)⊗(g2∘f2) = (g1⊗g2)∘(f1⊗f2)。
pub fn law_tensor_functorial(
  f1 : Kernel,
  g1 : Kernel,
  f2 : Kernel,
  g2 : Kernel,
) -> Double {
  let lhs = compose(g1, f1)
  let rhs = compose(g2, f2)
  max_diff(tensor(lhs, rhs), compose(tensor(g1, g2), tensor(f1, f2)))
}

///|
/// 張量單位：I = 1 為單位對象，f ⊗ id_1 = f = id_1 ⊗ f。
pub fn law_tensor_unit(f : Kernel) -> Double {
  let a = max_diff(tensor(f, idn(1)), f)
  let b = max_diff(tensor(idn(1), f), f)
  max_err(a, b)
}

///|
/// ---------------------- (A3)(A4) 餘代數公理 ----------------------
/// 結合性：α∘(Δ⊗id)∘Δ = (id⊗Δ)∘Δ。
pub fn law_copy_coassoc(x : Int32) -> Double {
  let lhs = compose(tensor(idn(x), copy(x)), copy(x))
  let rhs = compose(tensor(copy(x), idn(x)), copy(x))
  max_diff(compose(assoc_l(x, x, x), rhs), lhs)
}

///|
/// 餘單位：(!⊗id)∘Δ = id。
pub fn law_copy_counit(x : Int32) -> Double {
  max_diff(compose(tensor(discard(x), idn(x)), copy(x)), idn(x))
}

///|
/// 餘交換：swap∘Δ = Δ。
pub fn law_copy_swap(x : Int32) -> Double {
  max_diff(compose(swap(x, x), copy(x)), copy(x))
}

///|
/// 單位終結：X → 1 態射必為 !_X（行和歸一保證）。
pub fn law_discard_unique(f : Kernel) -> Double {
  if f.cols != 1 {
    abort("law_discard_unique: codomain must be the unit")
  }
  max_diff(f, discard(f.rows))
}

///|
/// SplitMix64 的輸出函數（雙射、雪崩）：把序號打散成 64 位元。
fn mix64(x : UInt64) -> UInt64 {
  let x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9
  let x = (x ^ (x >> 27)) * 0x94D049BB133111EB
  x ^ (x >> 31)
}

///|
/// ---------------------- 可重現性質測試用發生器 ----------------------
/// 確定性擬隨機核：各格由 (seed, i, j) 獨立打散後逐列歸一；無外部狀態。
/// 項值在 1..97，故全為正；一般位置下滿秩。
pub fn random_kernel(rows : Int32, cols : Int32, seed : Int32) -> Kernel {
  let stream = mix64(seed.to_int64().reinterpret_as_uint64())
  Kernel(rows~, cols~, (i, j) => {
    let cell = (i * cols + j + 1).to_int64().reinterpret_as_uint64()
    let bits = mix64(stream + cell * 0x9E3779B97F4A7C15)
    (bits % 97 + 1).to_double()
  })
  |> normalize_rows
}

///|
/// 逐列歸一（使任意非負表成為列隨機核）。
pub fn normalize_rows(k : Kernel) -> Kernel {
  Kernel(rows=k.rows, cols=k.cols, fn(i, j) {
    let mut s = 0.0
    for m in 0..<k.cols {
      s = s + at(k, i, m)
    }
    if s > 0.0 {
      at(k, i, j) / s
    } else {
      1.0 / k.cols.to_double()
    }
  })
}
