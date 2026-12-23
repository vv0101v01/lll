///|
/// 貝氏反演 / 匕首態射（Bayesian inversion / dagger）。
/// 給定 f: X→Y 與先驗 μ: 1→X，定義 f†: Y→X：
///   f†(y)(x) = μ(x)·f(x)(y) / ν(y)，ν = f_*μ；ν(y)=0 處以均勻填補（零測任意）。
/// 定理：
///   T-bayes-1 【貝氏恆等式】μ(x)·f(x)(y) = ν(y)·f†(y)(x)（聯合測度兩種分解相等）。
///   T-bayes-2 【往返】prior 全支援時 (f†)† = f（精確成立）；有零元時 a.e. 成立（接 ae.mbt）。
///   T-bayes-3 隨機同構（雙射 0/1 核）之匕首為轉置，且滿足匕首三律：
///             id† = id、(f†)† = f、(g∘f)† = f†∘g†。
///   T-bayes-4 【群定理】列隨機且具有列隨機逆者必為置換矩陣
///             （本庫以「行列皆 one-hot」刻畫，轉置即雙側逆）。

///|
/// 貝氏反演 f†: Y→X（給定先驗 μ）。
pub fn bayes(f : Kernel, mu : Kernel) -> Kernel {
  if mu.rows != 1 || mu.cols != f.rows {
    abort("bayes: prior must be Dist on the domain of f")
  }
  let nu = pushforward(mu, f)
  Kernel(rows=f.cols, cols=f.rows, fn(y, x) {
    let den = at(nu, 0, y)
    if den > 1.0e-12 {
      at(mu, 0, x) * at(f, x, y) / den
    } else {
      1.0 / f.rows.to_double() // y ∈ null(ν)：任意（均勻）約定
    }
  })
}

///|
/// 轉置（僅對 0/1 型核保持隨機性；一般核僅作線性代數工具）。
pub fn transpose(f : Kernel) -> Kernel {
  Kernel(rows=f.cols, cols=f.rows, fn(i, j) { at(f, j, i) })
}

///|
/// 隨機同構判定：方陣、列 one-hot、行 one-hot（= 置換矩陣）。
pub fn is_stochastic_iso(f : Kernel) -> Bool {
  if f.rows != f.cols || !is_deterministic(f) {
    return false
  }
  for j in 0..<f.cols {
    let mut ones = 0
    for i in 0..<f.rows {
      if (at(f, i, j) - 1.0).abs() <= 1.0e-9 {
        ones = ones + 1
      }
    }
    if ones != 1 {
      return false
    }
  }
  true
}

///|
/// 隨機同構的匕首（= 轉置；與先驗無關，故為真正的範疇論 †）。
pub fn dagger_iso(f : Kernel) -> Kernel {
  if !is_stochastic_iso(f) {
    abort("dagger_iso: not a stochastic isomorphism")
  }
  transpose(f)
}
