///|
/// 參數化範疇（parameterized morphisms / Kleisli 視角）。
/// 內容：
///   (i)  參數族 Family：P 索引的態射族 {f_p : X→Y}，逐點合成 = 族範疇。
///   (ii) 分佈單子 D 之 Kleisli 結構：FinStoch ≅ Kl(D)（bind = ∘，η = Dirac）；
///        單位律與結合律化歸為 (A1) 與 Dirac 單位性（T-par-1）。
///   (iii) 強制子 strength : (X×P → Y×P)，P 逐點保留（T-par-2）。
///   (iv) 【共享參數定理】先驗抽 p ~ ν 後以 f_p、g_p 獨立產生輸出：
///        (a) 聯合 = 混合 Σ_p ν(p)·(f_p⊗g_p)（T-par-3）；
///        (b) 輸出條件獨立於 P：I(Y;Y'|P) = 0（T-par-4，接 kproduct/blanket）。

///|
pub(all) struct Family {
  p : Int32 // |P|
  ks : Array[Kernel] // ks[p] : X → Y（所有 p 形狀相同）
}

///|
pub fn mk_family(p : Int32, ks : Array[Kernel]) -> Family {
  if ks.length() != p || p < 1 {
    abort("mk_family: need exactly |P| kernels")
  }
  let r = ks[0].rows
  let c = ks[0].cols
  for k in ks {
    if k.rows != r || k.cols != c {
      abort("mk_family: kernels must share shape")
    }
  }
  Family::{ p, ks, }
}

///|
/// 逐點合成 g ∘ f（參數保留）。
pub fn fam_seq(f : Family, g : Family) -> Family {
  if f.p != g.p {
    abort("fam_seq: parameter spaces must match")
  }
  let ks = Array::makei(f.p, fn(i) { compose(g.ks[i], f.ks[i]) })
  Family::{ p: f.p, ks, }
}

///|
/// 單位族（逐點 id）。
pub fn fam_id(p : Int32, x : Int32) -> Family {
  Family::{ p, ks: Array::makei(p, fn(_) { idn(x) }), }
}

///|
/// 強制子 strength_f : X×P → Y×P，(x,p) ↦ (f(x), p)。
pub fn strength(f : Kernel, nu_p : Dist) -> Kernel {
  if nu_p.rows != 1 {
    abort("strength: parameter prior must be a Dist")
  }
  let pp = nu_p.cols
  mk_kernel(f.rows * pp, f.cols * pp, fn(r, c) {
    let x = r / pp
    let p = r % pp
    let y = c / pp
    let q = c % pp
    if p == q {
      at(f, x, y)
    } else {
      0.0
    }
  })
}

///|
/// 共享參數核：輸入 X×X'×P，輸出 Y×Y'；
/// K[(x,x',p)][(y,y')] = f_p(x)·g_p(x')（給定 p 兩輸出獨立）。
pub fn shared_param(f : Family, g : Family) -> Kernel {
  if f.p != g.p {
    abort("shared_param: parameter spaces must match")
  }
  let pp = f.p
  let xs = f.ks[0].rows
  let xs2 = g.ks[0].rows
  let ys = f.ks[0].cols
  let ys2 = g.ks[0].cols
  mk_kernel(xs * xs2 * pp, ys * ys2, fn(r, c) {
    let x = r / (xs2 * pp)
    let t = r % (xs2 * pp)
    let x2 = t / pp
    let p = t % pp
    let y = c / ys2
    let y2 = c % ys2
    at(f.ks[p], x, y) * at(g.ks[p], x2, y2)
  })
}
