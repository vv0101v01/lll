///|
/// 柯爾莫哥洛夫乘積與資訊論（Kolmogorov product measure）。
/// 編碼：
///   (a) 主序乘積編碼（kproduct/marginal/mutual_info）：col = x·|Y| + y。
///   (b) 緊密 rank 打包（cond_mi/collect_marg 與 presheaf/blanket）：
///       變數集 m 之邊緣表索引 = rank_of(key, m)（升序變數序、無洞、
///       大小 = 2^{|m|} = mask_size(m)）；滿變數宇宙之聯合其
///       打包索引即位元序 col = Σ a_v·2^v（主序乘積 [2]^n）。
/// 定理：
///   T-kp-1 乘積邊緣：π_X(μ⊗ν) = μ、π_Y(μ⊗ν) = ν。
///   T-kp-2 KL 可加性：KL(μ⊗ν ‖ ρ⊗σ) = KL(μ‖ρ) + KL(ν‖σ)。
///   T-kp-3 鏈式法則：KL(p ‖ μ⊗ν) = KL(p_X ‖ μ) + KL(p ‖ p_X⊗ν)。
///   T-kp-4 獨立刻畫：I(X;Y) = 0 ⟺ p 為乘積測度。
///   T-kp-5 條件獨立刻畫：I(A;B|C) = 0 ⟺ A ⊥ B | C（遮罩版）。

///|
/// 獨立乘積 μ⊗ν: 1→X×Y（主序編碼 col = x·|Y| + y）。
pub fn kproduct(mu : Kernel, nu : Kernel) -> Kernel {
  if mu.rows != 1 || nu.rows != 1 {
    abort("kproduct: both inputs must be Dist")
  }
  Kernel(rows=1, cols=mu.cols * nu.cols, fn(_, c) {
    at(mu, 0, c / nu.cols) * at(nu, 0, c % nu.cols)
  })
}

///|
/// 邊緣化 j : 1→X×Y（x_size = |X|），which=0 取 X、which=1 取 Y。
pub fn marginal(j : Kernel, x_size : Int32, which : Int32) -> Kernel {
  if j.rows != 1 || x_size < 1 || j.cols % x_size != 0 {
    abort("marginal: shape mismatch")
  }
  let y_size = j.cols / x_size
  if which == 0 {
    Kernel(rows=1, cols=x_size, fn(_, a) {
      let mut s = 0.0
      for b in 0..<y_size {
        s = s + at(j, 0, a * y_size + b)
      }
      s
    })
  } else if which == 1 {
    Kernel(rows=1, cols=y_size, fn(_, b) {
      let mut s = 0.0
      for a in 0..<x_size {
        s = s + at(j, 0, a * y_size + b)
      }
      s
    })
  } else {
    abort("marginal: which must be 0 or 1")
  }
}

///|
/// KL 散度（0·log 0 = 0；p>0 而 q=0 時為 +∞）。
pub fn kl(p : Kernel, q : Kernel) -> Double {
  if p.rows != 1 || q.rows != 1 || p.cols != q.cols {
    abort("kl: shape mismatch")
  }
  let mut acc = 0.0
  for i in 0..<p.cols {
    let pi = at(p, 0, i)
    let qi = at(q, 0, i)
    if pi > 0.0 || pi.is_nan() {
      if qi <= 0.0 {
        return @double.infinity
      }
      acc = acc + pi * @math.ln(pi / qi)
    }
  }
  acc
}

///|
/// 熵 H(p) = −Σ p log p（自然對數；單位為奈特）。
pub fn entropy(p : Kernel) -> Double {
  if p.rows != 1 {
    abort("entropy: Dist required")
  }
  let mut acc = 0.0
  for i in 0..<p.cols {
    let pi = at(p, 0, i)
    if pi > 0.0 || pi.is_nan() {
      acc = acc - pi * @math.ln(pi)
    }
  }
  acc
}

///|
/// 互信息 I(X;Y) = KL(p ‖ p_X ⊗ p_Y)（j : 1→X×Y，x_size = |X|）。
pub fn mutual_info(j : Kernel, x_size : Int32) -> Double {
  let mx = marginal(j, x_size, 0)
  let my = marginal(j, x_size, 1)
  kl(j, kproduct(mx, my))
}

///|
/// 遮罩 m 的位元列表（升序）。
pub fn mask_bits(m : Int32) -> Array[Int32] {
  let out = Array::make(0, 0)
  let mut b = 0
  while b < 32 {
    if ((m >> b) & 1) == 1 {
      out.push(b)
    }
    b = b + 1
  }
  out
}

///|
/// `mask_bits` 的逆：編號列 → 遮罩（可亂序、可重複）。遮罩只容編號 0..30，
/// 越界即中止；`1 << v` 會無聲繞回成另一個編號。
pub fn mask_of(items : Array[Int32]) -> Int32 {
  items.fold(init=0, (m, v) => {
    guard v >= 0 && v <= 30 else { abort("mask_of: index must be in 0..30") }
    m | (1 << v)
  })
}

///|
/// 將遮罩 key（全局位元）轉為遮罩內 rank 打包索引
/// （供核/CPD 之 rank 編碼：rows/cols = 2^{|mask|}）。
pub fn rank_of(key : Int32, mask : Int32) -> Int32 {
  let mut r = 0
  let mut acc = 0
  let mut b = 0
  while b < 32 {
    if ((mask >> b) & 1) == 1 {
      if ((key >> b) & 1) == 1 {
        acc = acc + (1 << r)
      }
      r = r + 1
    }
    b = b + 1
  }
  acc
}

///|
/// 變數集遮罩 m 之緊密表大小：2^{|m|}（rank 打包；非全域位元編碼）。
pub fn mask_size(m : Int32) -> Int32 {
  if m < 0 {
    abort("mask_size: negative mask")
  }
  let k = m.popcnt()
  if k > 30 {
    abort("mask_size: too many variables")
  }
  1 << k
}

///|
/// 打包索引 t → 變數集遮罩 key（rank_of 之逆；升序變數序）。
pub fn expand_key(t : Int32, mask : Int32) -> Int32 {
  let mut key = 0
  let mut r = 0
  let mut b = 0
  while b < 32 {
    if ((mask >> b) & 1) == 1 {
      if ((t >> r) & 1) == 1 {
        key = key | (1 << b)
      }
      r = r + 1
    }
    b = b + 1
  }
  key
}

///|
/// 收集變數集 m 下的邊緣分佈（緊密 rank 打包：索引 = rank_of(col & m, m)）。
/// 要求 j 為 (低階變數宇宙) 主序乘積聯合：j.cols = 2^k、變數 = 位元 0..k−1。
pub fn collect_marg(j : Kernel, m : Int32) -> Array[Double] {
  if j.rows != 1 || m >= j.cols {
    abort("collect_marg: joint must cover the mask")
  }
  contiguous_buf(restrict(j, j.cols - 1, m))
}

///|
/// 條件互信息 I(A;B|C)（遮罩互斥；j 須為覆蓋 union 之全域位元編碼聯合）。
pub fn cond_mi(
  j : Kernel,
  set_a : Int32,
  set_b : Int32,
  set_c : Int32,
) -> Double {
  if (set_a & set_b) != 0 || (set_a & set_c) != 0 || (set_b & set_c) != 0 {
    abort("cond_mi: masks must be disjoint")
  }
  if j.rows != 1 || (set_a | set_b | set_c) >= j.cols {
    abort("cond_mi: joint must cover the masks")
  }
  let mut p2 = 1
  while p2 < j.cols {
    p2 = p2 * 2
  }
  if p2 != j.cols {
    abort("cond_mi: cols must be a power of two")
  }
  let union = set_a | set_b | set_c
  let m_ac = set_a | set_c
  let m_bc = set_b | set_c
  let abc = collect_marg(j, union)
  let ac = collect_marg(j, m_ac)
  let bc = collect_marg(j, m_bc)
  let c_only = collect_marg(j, set_c)
  let mut acc = 0.0
  for idx in 0..<abc.length() {
    let pabc = abc[idx]
    if pabc > 0.0 || pabc.is_nan() {
      let key = expand_key(idx, union)
      let pac = tab_at(ac, rank_of(key & m_ac, m_ac))
      let pbc = tab_at(bc, rank_of(key & m_bc, m_bc))
      let pc = tab_at(c_only, rank_of(key & set_c, set_c))
      if pac <= 0.0 || pbc <= 0.0 || pc <= 0.0 {
        return @double.infinity
      }
      acc = acc + pabc * @math.ln(pabc * pc / (pac * pbc))
    }
  }
  acc
}

///|
fn tab_at(tab : Array[Double], key : Int32) -> Double {
  if key < 0 || key >= tab.length() {
    0.0
  } else {
    tab[key]
  }
}
