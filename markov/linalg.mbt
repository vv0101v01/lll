///|
/// ================================================================
/// 線性代數層：第一同構定理及其三種空間特化（正交／對偶／商）
/// ---------------------------------------------------------------
/// 載體：Kernel（rows×cols 稠密矩陣，可帶 offset 視圖）。矩陣視為列空間
/// 上的線性映射：u ↦ u·F（u 為 1×rows 列向量）。馬可夫合成
/// compose(g, f) = F·G（矩陣積，f 在左）與此一致。
///
/// 普適定理【第一同構定理】：
///   任意 f : X → Y 有典範分解 f = m ∘ e，其中
///     e : X → R 為滿（epi，rank R = |X/ker f|），m : R → Y 為單（mono），
///   且分解在「商空間 R ≅ X/ker f」意義下唯一（RREF 構造性證明）。
/// 三種特化算法（各自可計算、各有殘差定理）：
///   [正交空間] orth_factor：Gram–Schmidt 正交分解 f = C·Q（Q 行正交），
///            投影 P = QᵀQ 對稱冪等；orth_solve 給出相容系統的極小範數解。
///   [對偶空間] dual_adjoint：伴隨 F†（內積對偶），滿足配對恆等式、
///            反同態 (F·G)† = G†·F†、對合 F†† = F。
///   [商空間]   quot_compress：以行化簡左變換 V（R = V·F 為 RREF）直接讀出
///             商映射 e = V[:, :r] 與單射 m = R[:r, :]；rank-nullity 見證。
/// 定理：
///   T-lin-1 RREF 分解：‖m∘e − f‖ = 0，rank(e) = rank(m) = r。
///   T-lin-2 正交特化：‖C·Q − f‖ = 0、‖Q Qᵀ − I‖ = 0、P² = P、Pᵀ = P。
///   T-lin-3 對偶特化：配對恆等式、反同態、對合三殘差 = 0。
///   T-lin-4 商特化：V·R = f（精確）、rank-nullity（|X| = r + dim ker）。
///   T-lin-5 正交解：相容系統 uF = v 之 orth_solve 殘差 0 且為極小範數。

///|
/// 行化簡於工作緩衝上的主元消去（Gauss–Jordan）：回傳 (rank, rref, V, 主元行)，
/// 其中 rref = V·f（V 為 X×X 可逆左變換）。f 不被修改。
/// 主元門檻相對於 max|f|，秩判定不隨整體縮放改變。
fn rref_core(f : Kernel) -> (Int32, Kernel, Kernel, Array[Int32]) {
  let x = f.rows
  let y = f.cols
  let r0 = Array::makei(x * y, fn(t) { at(f, t / y, t % y) })
  let mut amax = 0.0
  for a in r0 {
    if a.abs() > amax {
      amax = a.abs()
    }
  }
  let tol = 1.0e-12 * amax
  let piv : Array[Int32] = []
  let v0 = Array::makei(x * x, fn(t) { if t / x == t % x { 1.0 } else { 0.0 } })
  let mut rk = 0
  for c in 0..<y {
    if rk >= x {
      break
    }
    let mut pi = -1
    let mut best = tol
    for i in rk..<x {
      let a = r0[i * y + c].abs()
      if a > best {
        best = a
        pi = i
      }
    }
    if pi < 0 {
      continue
    }
    if pi != rk {
      for j in 0..<y {
        let t = r0[rk * y + j]
        r0[rk * y + j] = r0[pi * y + j]
        r0[pi * y + j] = t
      }
      for j in 0..<x {
        let t = v0[rk * x + j]
        v0[rk * x + j] = v0[pi * x + j]
        v0[pi * x + j] = t
      }
    }
    let d = r0[rk * y + c]
    for j in 0..<y {
      r0[rk * y + j] = r0[rk * y + j] / d
    }
    for j in 0..<x {
      v0[rk * x + j] = v0[rk * x + j] / d
    }
    for i in 0..<x {
      if i != rk {
        let fac = r0[i * y + c]
        if fac != 0.0 {
          for j in 0..<y {
            r0[i * y + j] = r0[i * y + j] - fac * r0[rk * y + j]
          }
          for j in 0..<x {
            v0[i * x + j] = v0[i * x + j] - fac * v0[rk * x + j]
          }
        }
      }
    }
    piv.push(c)
    rk = rk + 1
  }
  (rk, Kernel::flat(rows=x, cols=y, r0), Kernel::flat(rows=x, cols=x, v0), piv)
}

///|
/// 矩陣秩（RREF 主元計數）。
pub fn rank_k(f : Kernel) -> Int32 {
  let (r, _, _, _) = rref_core(f)
  r
}

///|
/// 高斯–約旦求逆（方陣；奇異即中止）。
pub fn invert_square(a : Kernel) -> Kernel {
  let n = a.rows
  if a.cols != n || n < 1 {
    abort("invert_square: need square nonempty matrix")
  }
  let m = Array::makei(n * 2 * n, fn(t) {
    let i = t / (2 * n)
    let j = t % (2 * n)
    if j < n {
      at(a, i, j)
    } else if j - n == i {
      1.0
    } else {
      0.0
    }
  })
  let w = 2 * n
  // 奇異判定相對於各列原尺度（整體或逐列縮放不改變結論）
  let scale = Array::makei(n, fn(i) {
    let mut s = 0.0
    for j in 0..<n {
      if at(a, i, j).abs() > s {
        s = at(a, i, j).abs()
      }
    }
    s
  })
  for c in 0..<n {
    let mut pi = -1
    let mut best = 0.0
    for i in c..<n {
      let v = m[i * w + c].abs()
      if v > best && v > 1.0e-12 * scale[i] {
        best = v
        pi = i
      }
    }
    if pi < 0 {
      abort("invert_square: singular matrix")
    }
    if pi != c {
      for j in 0..<w {
        let t = m[c * w + j]
        m[c * w + j] = m[pi * w + j]
        m[pi * w + j] = t
      }
      let t = scale[c]
      scale[c] = scale[pi]
      scale[pi] = t
    }
    let d = m[c * w + c]
    for j in 0..<w {
      m[c * w + j] = m[c * w + j] / d
    }
    for i in 0..<n {
      if i != c {
        let fac = m[i * w + c]
        if fac != 0.0 {
          for j in 0..<w {
            m[i * w + j] = m[i * w + j] - fac * m[c * w + j]
          }
        }
      }
    }
  }
  Kernel(rows=n, cols=n, fn(i, j) { m[i * w + n + j] })
}

///|
/// 標準矩陣積 A·B（a: r×m、b: m×c）。列觀點：與馬可夫合成互為轉置方向
/// （compose(b, a) 即 a 在左的矩陣積，此處直接委派）。
pub fn matmul(a : Kernel, b : Kernel) -> Kernel {
  if a.cols != b.rows {
    abort("matmul: shape mismatch")
  }
  compose(b, a)
}

///|
/// 第一同構分解 f = mono ∘ epi（epi: X→r 滿、mono: r→Y 單、r = rank f）。
pub struct Factor {
  epi : Kernel // X → r（商投影）
  mono : Kernel // r → Y（單射）
  rank : Int32
}

///|
/// 第一同構定理（RREF 構造）：V·f = [R₁; 0] ⟹ f = V⁻¹[:, :r]·R₁ = epi·mono。
/// epi、mono 為 V⁻¹、R 緩衝上的零複製子核切片（subkernel）。
pub fn first_iso(f : Kernel) -> Factor {
  let (r, rr, _, piv) = rref_core(f)
  // f = V⁻¹·R 且 R 之主元行為單位行 ⟹ V⁻¹ 之前 r 行 = f 之主元行（免求逆）
  let epi = if r == 0 {
    Kernel(rows=f.rows, cols=1, fn(i, _) { if i == 0 { 1.0 } else { 0.0 } })
  } else {
    Kernel(rows=f.rows, cols=r, fn(i, k) { at(f, i, piv[k]) })
  }
  let mono = subkernel(rr, 0, 0, if r == 0 { 1 } else { r }, f.cols)
  Factor::{ epi, mono, rank: r, }
}

///|
/// T-lin-1 殘差：‖mono∘epi − f‖（rank = 0 時 mono 為零矩陣，殘差即 ‖f‖）。
pub fn first_iso_residual(f : Kernel) -> Double {
  let fa = first_iso(f)
  max_diff(matmul(fa.epi, fa.mono), f)
}

///|
/// epi 判定：rank = cols（滿列秩；ℝ^rows → ℝ^cols 滿射）。
pub fn is_epi(f : Kernel) -> Bool {
  rank_k(f) == f.cols
}

///|
/// mono 判定：rank = rows（滿行秩；ℝ^rows → ℝ^cols 單射）。
pub fn is_mono(f : Kernel) -> Bool {
  rank_k(f) == f.rows
}

///|
/// 伴隨（對偶空間特化）：F† = Fᵀ，即態射 Y → X。
pub fn dual_adjoint(f : Kernel) -> Kernel {
  transpose(f)
}

///|
/// T-lin-3(a) 配對恆等式殘差：|⟨uF, v⟩ − ⟨u, F†v⟩|（u: 1×X、v: 1×Y）。
pub fn dual_pairing_residual(
  f : Kernel,
  u : Array[Double],
  v : Array[Double],
) -> Double {
  if u.length() != f.rows || v.length() != f.cols {
    abort("dual_pairing_residual: shape mismatch")
  }
  // ⟨uF, v⟩
  let mut lhs = 0.0
  for j in 0..<f.cols {
    let mut acc = 0.0
    for i in 0..<f.rows {
      acc = acc + u[i] * at(f, i, j)
    }
    lhs = lhs + acc * v[j]
  }
  // ⟨u, F†v⟩： (F†v)_i = Σ_j F[i,j]·v[j]
  let mut rhs = 0.0
  for i in 0..<f.rows {
    let mut acc = 0.0
    for j in 0..<f.cols {
      acc = acc + at(f, i, j) * v[j]
    }
    rhs = rhs + u[i] * acc
  }
  (lhs - rhs).abs()
}

///|
/// T-lin-3(b,c) 反同態與對合殘差：max(‖(F·G)† − G†·F†‖, ‖F†† − F‖)。
pub fn dual_chain_residual(f : Kernel, g : Kernel) -> Double {
  let lhs = dual_adjoint(matmul(f, g))
  let rhs = matmul(dual_adjoint(g), dual_adjoint(f))
  let a = max_diff(lhs, rhs)
  let b = max_diff(dual_adjoint(dual_adjoint(f)), f)
  max_err(a, b)
}

///|
/// 正交空間特化：修正 Gram–Schmidt 對 f 之各列正交化。
/// 回傳 (C : X→r 座標、Q : r→Y 行正交基、r)：f ≈ C·Q，Q·Qᵀ = I_r。
/// r = 0（零算子）時 C、Q 為 1 行／1 列之零佔位（核不可為空），由 r 判別。
/// 秩門檻相對於最大列範數，不隨整體縮放改變。
fn orth_core(f : Kernel) -> (Kernel, Kernel, Int32) {
  let x = f.rows
  let y = f.cols
  let mut maxn = 0.0
  for i in 0..<x {
    let mut s = 0.0
    for j in 0..<y {
      s = s + at(f, i, j) * at(f, i, j)
    }
    if s.sqrt() > maxn {
      maxn = s.sqrt()
    }
  }
  let q = Array::make(0, 0.0) // 依序堆放 r 條正交行，每行長 y
  let mut r = 0
  for i in 0..<x {
    let v = Array::makei(y, fn(j) { at(f, i, j) })
    // 兩輪正交化（古典 + 修正）以抑制浮點漂移
    for _round in 0..<2 {
      for k in 0..<r {
        let mut d = 0.0
        for j in 0..<y {
          d = d + v[j] * q[k * y + j]
        }
        for j in 0..<y {
          v[j] = v[j] - d * q[k * y + j]
        }
      }
    }
    let mut nrm = 0.0
    for j in 0..<y {
      nrm = nrm + v[j] * v[j]
    }
    nrm = nrm.sqrt()
    if nrm > 1.0e-10 * maxn {
      for j in 0..<y {
        q.push(v[j] / nrm)
      }
      r = r + 1
    }
  }
  if r == 0 {
    let c0 = Kernel(rows=x, cols=1, fn(_, _) { 0.0 })
    let q0 = Kernel(rows=1, cols=y, fn(_, _) { 0.0 })
    return (c0, q0, 0)
  }
  let coords = Kernel(rows=x, cols=r, fn(i, k) {
    let mut d = 0.0
    for j in 0..<y {
      d = d + at(f, i, j) * q[k * y + j]
    }
    d
  })
  (coords, Kernel::flat(rows=r, cols=y, q), r)
}

///|
/// 正交分解 f = C·Q（Q 行正交）。回傳 (C, Q)；零算子回傳零佔位。
pub fn orth_factor(f : Kernel) -> (Kernel, Kernel) {
  let (c, q, _) = orth_core(f)
  (c, q)
}

///|
/// T-lin-2 殘差：max(‖C·Q − f‖, ‖Q Qᵀ − I‖, ‖P²−P‖, ‖Pᵀ−P‖)，P = QᵀQ。
pub fn orth_residual(f : Kernel) -> Double {
  let (c, q, r) = orth_core(f)
  let mut d = max_diff(matmul(c, q), f)
  if r == 0 {
    return d // Q 為空：QQᵀ = I₀、P = 0 自然成立
  }
  // Q·Qᵀ = I_r
  let qqt = matmul(q, transpose(q))
  let ident = Kernel(rows=r, cols=r, fn(i, j) { if i == j { 1.0 } else { 0.0 } })
  let e1 = max_diff(qqt, ident)
  d = max_err(d, e1)
  // P = Qᵀ·Q（Y×Y 正交投影）
  let p = matmul(transpose(q), q)
  let e2 = max_diff(matmul(p, p), p)
  d = max_err(d, e2)
  let e3 = max_diff(transpose(p), p)
  d = max_err(d, e3)
  d
}

///|
/// T-lin-5 正交解：解 u·F = v（u: 1×X 未知、v: 1×Y 已知，要求 v 在 F 之列空間）。
/// 正規方程 u = w·(CᵀC)⁻¹·Cᵀ（w = v·Qᵀ），為極小範數解（u ⊥ ker）。
pub fn orth_solve(f : Kernel, v : Array[Double]) -> Array[Double] {
  if v.length() != f.cols {
    abort("orth_solve: rhs length mismatch")
  }
  let (c, q, r) = orth_core(f)
  let x = f.rows
  if r == 0 {
    abort("orth_solve: zero operator")
  }
  // w = v·Qᵀ（1×r）
  let w = Array::makei(r, fn(k) {
    let mut d = 0.0
    for j in 0..<f.cols {
      d = d + v[j] * at(q, k, j)
    }
    d
  })
  // CᵀC（r×r）
  let ctc = matmul(transpose(c), c)
  let ctc_inv = invert_square(ctc)
  // u = w · ctc_inv · Cᵀ（1×X）
  Array::makei(x, fn(i) {
    let mut s = 0.0
    for k in 0..<r {
      let mut acc = 0.0
      for l in 0..<r {
        acc = acc + w[l] * at(ctc_inv, l, k)
      }
      s = s + acc * at(c, i, k)
    }
    s
  })
}

///|
/// 商空間特化：以左變換直接讀出商座標（f = mono∘epi 之 epi 即商投影）。
/// 與 first_iso 同源但語意強調：epi 為 coequalizer（核對之餘等化子）。
pub fn quot_compress(f : Kernel) -> Factor {
  first_iso(f)
}

///|
/// T-lin-4 殘差：max(‖mono∘epi − f‖, ‖V·f − R‖) 皆以商構造核對；
/// 並核對行秩 = 列秩（rank fᵀ 獨立重算）。
pub fn quot_residual(f : Kernel) -> Double {
  let (r, rr, v, _) = rref_core(f)
  let d = first_iso_residual(f)
  let e = max_diff(matmul(v, f), rr)
  let n3 = if rank_k(transpose(f)) == r { 0.0 } else { 1.0 }
  let mut mx = d
  mx = max_err(mx, e)
  mx = max_err(mx, n3)
  mx
}

///|
/// Frobenius 平方範數 ‖K‖²_F = Σ_ij K_ij²。
pub fn fro2(k : Kernel) -> Double {
  let mut s = 0.0
  for i in 0..<k.rows {
    for j in 0..<k.cols {
      let v = at(k, i, j)
      s = s + v * v
    }
  }
  s
}

///|
/// 兩矩陣之元素內積 ⟨A, B⟩ = Σ_ij A_ij·B_ij（形狀須相同）。
pub fn inner_m(a : Kernel, b : Kernel) -> Double {
  if a.rows != b.rows || a.cols != b.cols {
    abort("inner_m: shape mismatch")
  }
  let mut s = 0.0
  for i in 0..<a.rows {
    for j in 0..<a.cols {
      s = s + at(a, i, j) * at(b, i, j)
    }
  }
  s
}
