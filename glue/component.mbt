///|
/// 五範疇的共同邊界與局部截面（`Component`）。
///
/// 黏合的數學基底是馬可夫範疇：每個範疇的原生物件經由中立載荷 `Envelope`
/// 的 `iface_release` / `iface_glue` 投影成一對
///   - `overlap : Law`（覆蓋交集 A 上的限制，1×|A|）
///   - `fiber : Stoch`（局部翼 A ⇝ B_c，在交集上以 overlap 加權）
/// 並記錄該範疇原生定理的可證偽殘差 `native_gap`。
/// 因此 26 種兩兩／三三／四四／五全黏合皆是「共同交集上的 Čech 相容族」。

///|
/// 共同邊界 A = {0,1} 上的先驗 μ = [0.4, 0.6]。
pub fn default_overlap() -> @markov.Law raise @markov.IllFormed {
  @markov.Law::of([0.4, 0.6])
}

///|
/// 一個範疇在共同邊界上的局部資料。
pub struct Component {
  cat : @markov.Cat
  overlap : @markov.Law
  fiber : @markov.Stoch
  native_gap : Double
}

///|
/// 核的列隨機 defect（手動逐格，NaN 不會被 `@markov.max_err` 吞掉）。
fn stoch_defect(k : @markov.Kernel) -> Double {
  let mut gap = 0.0
  for i in 0..<k.rows {
    let mut sum = 0.0
    for j in 0..<k.cols {
      let v = @markov.at(k, i, j)
      if v < 0.0 {
        gap = @markov.max_err(gap, -v)
      }
      sum = sum + v
    }
    gap = @markov.max_err(gap, (sum - 1.0).abs())
  }
  gap
}

///|
/// 範疇1（馬可夫）：直接以 `Stoch` 精化型別承載局部翼。
pub fn Component::of_markov(
  f : @markov.Stoch,
  overlap~ : @markov.Law = default_overlap(),
) -> Component raise @markov.IllFormed {
  let by = "glue.component.markov"
  @markov.require(
    f.dom() == overlap.size(),
    by~,
    "局部翼的定義域須等於共同邊界",
  )
  {
    cat: @markov.Markov,
    overlap,
    fiber: f,
    native_gap: stoch_defect(f.kernel()),
  }
}

///|
/// 範疇2（雙向光學）：`MonoOptic` → `Envelope` → `MonoOptic` 零拷貝往返；
/// 以 `Ctx` 的全概率與貝氏恆等式裁決原生不變量。
pub fn Component::of_optics(
  o : @optics.MonoOptic,
  overlap~ : @markov.Law = default_overlap(),
) -> Component raise @markov.IllFormed {
  let by = "glue.component.optics"
  let back = @optics.iface_glue(@optics.iface_release(o))
  @markov.require(
    back.get.rows == overlap.size(),
    by~,
    "光學 get 的定義域須等於共同邊界",
  )
  let f = @markov.Stoch(back.get)
  let ctx = @optics.Ctx(f.kernel(), prior=overlap.kernel())
  let gap = @markov.max_err(
    @optics.total_probability_residual(ctx),
    @optics.bayes_identity_residual(ctx),
  )
  { cat: @markov.Optics, overlap, fiber: f, native_gap: gap, }
}

///|
/// 範疇3（自由能）：`VarFree(prior, likelihood)` 的先驗即共同邊界、
/// 似然即局部翼；以精確後驗處的 VFE 下界等式裁決。
pub fn Component::of_fep(
  v : @fep.VarFree,
  obs~ : Int32 = 0,
  overlap~ : @markov.Law = default_overlap(),
) -> Component raise @markov.IllFormed {
  let by = "glue.component.fep"
  let prior = v.prior()
  let post = @fep.vfe_post(v, obs)
  @markov.require(
    post.cols == overlap.size(),
    by~,
    "生成模型的狀態空間須等於共同邊界",
  )
  let likelihood = @fep.iface_glue(@fep.iface_release(v)).o
  let f = @markov.Stoch(likelihood)
  // 先驗須與共同邊界一致；此項此前若忽略，會讓 VarFree 的私先驗悄悄偏離 overlap
  let gap = @markov.max_err(
    @fep.vfe_bound_residual(v, post, obs),
    @markov.max_diff(prior, overlap.kernel()),
  )
  { cat: @markov.Fep, overlap, fiber: f, native_gap: gap, }
}

///|
/// 範疇4（層論）：補丁 U = A ∪ B（|A| = |B| = 2）上的局部截面（1×4 聯合）
/// 經 `ZView → Envelope → ZView` 零拷貝往返；以 `glue_marginals`／`bell_violation`
/// 判定三語境可黏合，以 `ipfp_marginal_residual` 與交集限制檢查數值一致。
/// 局部翼由條件化 f(a,b) = s(a,b)/s_A(a) 給出。
pub fn Component::of_sheaf(
  patch : @markov.Kernel,
  overlap~ : @markov.Law = default_overlap(),
) -> Component raise @markov.IllFormed {
  let by = "glue.component.sheaf"
  let n = overlap.size()
  @markov.require(
    n == 2 && patch.rows == 1 && patch.cols == n * 2,
    by~,
    "補丁截面須為 1×4 分佈（|A| = |B| = 2）",
  )
  // Envelope 的 Dense(mask, len) 以核視圖 (mask × len) 驗證零拷貝；
  // 補丁 4 格對應有限點集 0..3，故遮罩為 0b1111（而非僅 0b0011），
  // 共享緩衝須有 mask·len 格，前 len 格為補丁截面，其餘為對齊填充。
  let mask = (1 << patch.cols) - 1
  let tab = Array::makei(mask * patch.cols, i => {
    if i < patch.cols {
      @markov.at(patch, 0, i)
    } else {
      0.0
    }
  })
  let view = @edsl_low.ZView(tab, off=0, len=patch.cols)
  let (back, got_mask) = @sheaf.iface_glue(@sheaf.iface_release(view, mask))
  @markov.require(
    got_mask == mask && back.len == patch.cols,
    by~,
    "Envelope 往返須保留補丁遮罩與截面長度",
  )
  let got = Array::makei(back.len, i => @edsl_low.zget(back, i))
  let marg_a = Array::makei(n, a => got[2 * a] + got[2 * a + 1])
  let marg_b = [got[0] + got[2], got[1] + got[3]]
  // 覆蓋的兩個語境：補丁 {0,1} 與交集的兩側邊緣 {0}、{1}；
  // Voroběv 完整判定三者是否可同時黏合，IPFP 給出數值殘差。
  // Potential 以位元 0 ↔ 變數 0 (B)、位元 1 ↔ 變數 1 (A) 打包，
  // 故 A 的邊緣在遮罩 0b10、B 的邊緣在遮罩 0b01。
  let margs = [
    @markov.Potential::of_mask(3, got),
    @markov.Potential::of_mask(2, marg_a),
    @markov.Potential::of_mask(1, marg_b),
  ]
  let g = @sheaf.ipfp(margs, n=2, sweeps=10)
  let realizable = match @sheaf.glue_marginals(margs) {
    Joint(_) => 0.0
    Contextual(y) => @sheaf.bell_violation(margs, y)
  }
  let gap = @markov.max_err(
    @sheaf.ipfp_marginal_residual(g, margs),
    @markov.max_err(
      realizable,
      @markov.max_diff(
        @markov.Kernel::flat(rows=1, cols=n, marg_a),
        overlap.kernel(),
      ),
    ),
  )
  // 條件化需要成長邊緣；退化補丁直接以 glue.component.sheaf 名義拒絕，
  // 不讓 NaN 流入 Stoch 而偽裝成 Stoch 層的錯誤。
  @markov.require(
    marg_a.all(x => x > 0.0),
    by~,
    "補丁的 A 邊緣須嚴格為正以定義條件翼",
  )
  let vals = Array::makei(n * 2, c => got[c] / marg_a[c / 2])
  let f = @markov.Stoch(@markov.Kernel::flat(rows=n, cols=2, vals))
  { cat: @markov.Sheaf, overlap, fiber: f, native_gap: gap, }
}

///|
/// 範疇5（操作元）：`TypedOp → Envelope → TypedOp` 零拷貝往返，
/// 以 `op_to_markov` 取回列隨機核；以 Cat 1↔5 函子性與 Envelope 往返裁決。
pub fn Component::of_ops(
  op : @ops.TypedOp,
  overlap~ : @markov.Law = default_overlap(),
) -> Component raise @markov.IllFormed {
  let by = "glue.component.ops"
  let back = @ops.iface_glue(@ops.iface_release(op))
  let k = @ops.op_to_markov(back)
  @markov.require(
    k.rows == overlap.size() && k.rows == k.cols,
    by~,
    "操作元須為共同邊界上的方陣",
  )
  let f = @markov.Stoch(k)
  // 以 k 自己當第二個態射，避免只測單位律的弱化-instance
  let gap = @markov.max_err(
    @ops.op_markov_functor_residual(k, k),
    @ops.iface_roundtrip_residual(op),
  )
  { cat: @markov.Ops, overlap, fiber: f, native_gap: gap, }
}

///|
/// 取局部翼的核。
pub fn Component::kernel(self : Component) -> @markov.Kernel {
  self.fiber.kernel()
}
