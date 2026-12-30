///|
using @markov {trait Notation, trait Syntax}

///|
/// 五範疇黏合的執行層與描述值 `Glue`（設計見 docs/edsl.md §3 跨範疇黏合）。
///
/// 給定 k 個（2 ≤ k ≤ 5）在共同邊界 A 上相容的局部截面
/// (overlap_c : ΔA, fiber_c : A ⇝ B_c)，其黏合是 A × ∏_{c∈S} B_c 上的聯合
///     P(a, (b_c)) = μ(a) · ∏_{c∈S} f_c(a, b_c)
/// （μ = overlap_0；條件於共同交集的獨立黏合，即 @markov.Glue 的 k 翼推廣）。
/// 主張包含：Čech 交集一致、原生不變量、列隨機、逐補丁限制復原、
/// 以及跨 arity 投影協調律 G(S)|_T = G(T)。

///|
/// 翼寬度序列的步長（第 j 翼之後各翼寬度之積）；大端位元組編碼唯一實作。
fn fiber_strides(widths : Array[Int32]) -> Array[Int32] {
  Array::makei(widths.length(), j => {
    let mut s = 1
    for l in (j + 1)..<widths.length() {
      s = s * widths[l]
    }
    s
  })
}

///|
/// 由黏合聯合邊緣化出第 j 個補丁 A×B_j（|A|×|B_j| 隨機核）。
/// `repro_residual` 與 `Glue::patch` 共用此唯一實作。
fn marginal_patch(
  joint : @markov.Kernel,
  n : Int32,
  widths : Array[Int32],
  strides : Array[Int32],
  j : Int32,
) -> @markov.Kernel {
  let w = widths.fold(init=1, (acc, x) => acc * x)
  let wj = widths[j]
  let sj = strides[j]
  @markov.Kernel(rows=n, cols=wj, fn(a, b) {
    let mut got = 0.0
    for off in 0..<w {
      if off / sj % wj == b {
        got = got + @markov.at(joint, 0, a * w + off)
      }
    }
    got
  })
}

///|
/// 交集相容殘差：各單位的 overlap 須與首個一致（尺寸不合即 1.0，不中止）。
/// 空族不視為恆真（回 1.0）。
pub fn overlap_residual(comps : Array[Component]) -> Double {
  if comps.length() == 0 {
    return 1.0
  }
  let mut gap = 0.0
  let base = comps[0].overlap.kernel()
  for c in comps {
    let k = c.overlap.kernel()
    if k.rows != base.rows || k.cols != base.cols {
      gap = @markov.max_err(gap, 1.0)
    } else {
      gap = @markov.max_err(gap, @markov.max_diff(k, base))
    }
  }
  gap
}

///|
/// 各範疇原生不變數的最大殘差（NaN 由 `@markov.max_err` 傳播）。
/// 空族不視為恆真（回 1.0）。
pub fn native_residual(comps : Array[Component]) -> Double {
  if comps.length() == 0 {
    return 1.0
  }
  comps.fold(init=0.0, (g, c) => @markov.max_err(g, c.native_gap))
}

///|
/// k 翼黏合聯合的執行層：1 × (|A| · ∏_c |B_c|)，大端位元組編碼。
pub fn glue_joint(
  overlap : @markov.Kernel,
  fibers : Array[@markov.Kernel],
) -> @markov.Kernel {
  let n = overlap.cols
  let widths = fibers.map(f => f.cols)
  let w = widths.fold(init=1, (acc, x) => acc * x)
  let strides = fiber_strides(widths)
  @markov.Kernel(rows=1, cols=n * w, fn(_, col) {
    let a = col / w
    let mut off = col % w
    let mut p = @markov.at(overlap, 0, a)
    for j, f in fibers {
      let b = off / strides[j]
      off = off % strides[j]
      p = p * @markov.at(f, a, b)
    }
    p
  })
}

///|
/// 聯合分佈的歸一與非負缺陷：|ΣP − 1| 與負項取大；僅裁決 1×m 聯合。
pub fn norm_residual(p : @markov.Kernel) -> Double {
  if p.rows != 1 {
    return 1.0
  }
  let mut sum = 0.0
  let mut gap = 0.0
  for c in 0..<p.cols {
    let v = @markov.at(p, 0, c)
    sum = sum + v
    if v < 0.0 {
      gap = @markov.max_err(gap, -v)
    }
  }
  @markov.max_err(gap, (sum - 1.0).abs())
}

///|
/// 限制—黏合律（逐補丁）：joint 邊緣化到 A×B_c 須等於 μ_c(a)·f_c(a,b)。
pub fn repro_residual(
  comps : Array[Component],
  joint : @markov.Kernel,
) -> Double {
  if comps.length() == 0 {
    return 1.0
  }
  let n = comps[0].overlap.size()
  let widths = comps.map(c => c.fiber.cod())
  let w = widths.fold(init=1, (acc, x) => acc * x)
  if joint.rows != 1 || joint.cols != n * w {
    return 1.0
  }
  let strides = fiber_strides(widths)
  let mut gap = 0.0
  for j, c in comps {
    let f = c.fiber.kernel()
    let mu = c.overlap.kernel()
    let want = @markov.Kernel(rows=n, cols=widths[j], fn(a, b) {
      @markov.at(mu, 0, a) * @markov.at(f, a, b)
    })
    gap = @markov.max_err(
      gap,
      @markov.max_diff(marginal_patch(joint, n, widths, strides, j), want),
    )
  }
  gap
}

///|
/// 描述值內預計算的 k 翼黏合：僅存預計算結果（不冗餘快取可重算的診斷殘差），
/// 並強制 |A|·∏|B_c| ≤ 4096。
pub struct Glue {
  cats : Array[@markov.Cat]
  comps : Array[Component]
  overlap : @markov.Law
  fibers : Array[@markov.Kernel]
  joint : @markov.Kernel
  width : Int32
  strides : Array[Int32]
}

///|
/// 依 `Cat::index` 遞增排序（插入排序，k ≤ 5）。
fn sort_comps(comps : Array[Component]) -> Array[Component] {
  let out = comps.copy()
  for i in 1..<out.length() {
    let x = out[i]
    let mut j = i - 1
    while j >= 0 && out[j].cat.index() > x.cat.index() {
      out[j + 1] = out[j]
      j -= 1
    }
    out[j + 1] = x
  }
  out
}

///|
/// 建構：檢查 arity、互斥範疇、定義域對齊，並完成預計算。
/// 交集／原生缺陷不在此拒絕，留給 `strict` 與 `judge` 裁決（可證偽）。
pub fn Glue::Glue(comps : Array[Component]) -> Glue raise @markov.IllFormed {
  let by = "glue"
  @markov.require(
    comps.length() >= 2 && comps.length() <= 5,
    by~,
    "黏合 arity 須在 2..5",
  )
  let cs = sort_comps(comps)
  for i, c in cs {
    @markov.require(c.overlap.size() >= 1, by~, "共同邊界非空")
    @markov.require(
      c.fiber.dom() == cs[0].overlap.size(),
      by~,
      "所有局部翼須以共同邊界為定義域",
    )
    if i > 0 {
      @markov.require(
        c.cat != cs[i - 1].cat,
        by~,
        "同一範疇不得重複黏合",
      )
    }
  }
  let n = cs[0].overlap.size()
  let w = cs.fold(init=1, (acc, c) => acc * c.fiber.cod())
  @markov.require(
    w <= 4096 && n <= 4096 && n * w <= 4096,
    by~,
    "黏合表規模上限 4096",
  )
  let overlap = cs[0].overlap
  let fibers = cs.map(c => c.kernel())
  let strides = fiber_strides(fibers.map(f => f.cols))
  {
    cats: cs.map(c => c.cat),
    comps: cs,
    overlap,
    fibers,
    joint: glue_joint(overlap.kernel(), fibers),
    width: w,
    strides,
  }
}

///|
/// 嚴格建構：交集、原生不變量、限制復原與歸一全部合格才回傳描述值。
pub fn Glue::strict(comps : Array[Component]) -> Glue raise @markov.IllFormed {
  let g = Glue::Glue(comps)
  let tol = 1.0e-9
  @markov.require(
    overlap_residual(g.comps) <= tol &&
    native_residual(g.comps) <= tol &&
    repro_residual(g.comps, g.joint) <= tol &&
    norm_residual(g.joint) <= tol,
    by="glue",
    "相容族須滿足 Čech 交集一致、原生不變量、限制復原與歸一",
  )
  g
}

///|
/// 黏合的範疇子集（嚴格遞增，1..5）。
pub fn Glue::cats(self : Glue) -> Array[@markov.Cat] {
  self.cats.copy()
}

///|
/// 執行：回傳已預計算的黏合聯合分佈（1 × (|A|·∏|B_c|)）。
pub fn Glue::run(self : Glue) -> @markov.Kernel {
  self.joint
}

///|
/// 共同邊界上的先驗 μ。
pub fn Glue::overlap(self : Glue) -> @markov.Law {
  self.overlap
}

///|
/// 取黏合聯合在補丁 A×B_c 上的限制（|A|×|B_c| 隨機核）。
/// 由 joint 逐格邊緣化求得，與局部 `overlap·fiber` 獨立對照。
pub fn Glue::patch(self : Glue, cat : @markov.Cat) -> @markov.Kernel {
  match self.cats.search(cat) {
    None => abort("Glue::patch: category not in this glue")
    Some(j) =>
      marginal_patch(
        self.joint,
        self.overlap.size(),
        self.fibers.map(f => f.cols),
        self.strides,
        j,
      )
  }
}

///|
/// 投影到子覆蓋 T ⊆ S：把 S\T 的翼邊緣化，得 1 × (|A|·∏_{c∈T}|B_c|) 聯合。
/// 協調律：G(S)|_T 須逐格等於 G(T).run()。
pub fn Glue::project(self : Glue, cats : Array[@markov.Cat]) -> @markov.Kernel {
  let idx = cats.map(fn(c) {
    match self.cats.search(c) {
      None => abort("Glue::project: category not in this glue")
      Some(j) => j
    }
  })
  let n = self.overlap.size()
  let w = self.width
  let widths = self.fibers.map(f => f.cols)
  let strides = self.strides
  let keep_w = idx.fold(init=1, (acc, j) => acc * widths[j])
  let keep_strides = fiber_strides(idx.map(j => widths[j]))
  @markov.Kernel(rows=1, cols=n * keep_w, fn(_, col) {
    let a = col / keep_w
    let mut code = col % keep_w
    let want = Array::make(idx.length(), 0)
    for t in 0..<idx.length() {
      want[t] = code / keep_strides[t]
      code = code % keep_strides[t]
    }
    let mut got = 0.0
    for off in 0..<w {
      let mut ok = true
      for t, j in idx {
        if off / strides[j] % widths[j] != want[t] {
          ok = false
          break
        }
      }
      if ok {
        got = got + @markov.at(self.joint, 0, a * w + off)
      }
    }
    got
  })
}

///|
/// 協調律殘差：whole 投影到 sub 的範疇集後，須與 sub 的聯合及所有補丁一致。
pub fn coherence_residual(whole : Glue, sub : Glue) -> Double {
  let ok = sub.cats.all(c => whole.cats.contains(c))
  if !ok {
    return 1.0
  }
  let d = @markov.max_diff(whole.project(sub.cats), sub.run())
  sub.cats.fold(init=d, (acc, c) => {
    @markov.max_err(acc, @markov.max_diff(whole.patch(c), sub.patch(c)))
  })
}

///|
/// 記號：⟨1 ⊞ 2 ⊞ …⟩；插值一律走 `Notation`。
pub impl Notation for Glue with fn notate(g, s) {
  s <+ "⟨"
  for i, c in g.cats {
    if i > 0 {
      s <+ " ⊞ "
    }
    s <+ "\{c.index()}"
  }
  s <+ "⟩"
}

///|
/// 靜態簽名：五範疇皆在馬可夫範疇的共同隨機通道上黏合，故 `cat = Markov`。
pub impl Syntax for Glue with fn sign(g) {
  let ns = g.cats.map(c => c.index().to_string()).join(",")
  @markov.Sign(
    "glue[\{ns}]",
    cat=@markov.Markov,
    home="glue",
    theorems="T-glue-\{g.cats.length()}",
  )
}

///|
/// 主張裁決：由執行層獨立重算交集、原生、歸一、限制復原與預計算一致性殘差。
pub impl Syntax for Glue with fn judge(g) {
  let joint = glue_joint(g.overlap.kernel(), g.fibers)
  let a = @markov.Verdict::within(overlap_residual(g.comps))
  let b = @markov.Verdict::within(native_residual(g.comps))
  let c = @markov.Verdict::within(norm_residual(joint))
  let d = @markov.Verdict::within(repro_residual(g.comps, joint))
  let e = @markov.Verdict::within(@markov.max_diff(joint, g.joint))
  a & b & c & d & e
}

///|
/// 具體型別上也可用 `g.sign()` / `g.judge()`（MoonBit 1.0 顯式方法宣傳）。
pub extend Glue with @markov.Syntax::{sign, judge}
