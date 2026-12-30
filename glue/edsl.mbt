///|
/// 跨範疇黏合 eDSL（決策表見 docs/edsl.md §3「跨範疇黏合」）。
/// 五範疇各給出一份原生局部截面，對所有
///   C(5,2) + C(5,3) + C(5,4) + C(5,5) = 26 個非空子集（|S| ≥ 2）
/// 提供一個可稽核的描述值：`Glue::strict` 建構時即驗證 Čech 相容，
/// `judge` 以獨立路徑重算五項殘差，`run` 回傳黏合後的聯合分佈。

///|
/// 五個範疇的標準局部截面：共同先驗 μ = [0.4, 0.6]，
/// 局部翼皆為嚴格正項的 2×2 列隨機核，由各範疇原生物件經 Envelope 投影而得。
pub fn default_components() -> Array[Component] raise @markov.IllFormed {
  let mu = default_overlap()
  let k1 = @markov.Kernel::flat(rows=2, cols=2, [0.7, 0.3, 0.2, 0.8])
  let k2 = @markov.Kernel::flat(rows=2, cols=2, [0.6, 0.4, 0.3, 0.7])
  let k3 = @markov.Kernel::flat(rows=2, cols=2, [0.8, 0.2, 0.4, 0.6])
  // 補丁 s(a,b) = μ(a)·K4(a,b)，K4 = [0.7, 0.3; 0.25, 0.75]
  let s4 = @markov.Kernel::flat(rows=1, cols=4, [0.28, 0.12, 0.15, 0.45])
  let k5 = @markov.Kernel::flat(rows=2, cols=2, [0.9, 0.1, 0.35, 0.65])
  [
    Component::of_markov(@markov.Stoch(k1), overlap=mu),
    Component::of_optics(@optics.MonoOptic(k2), overlap=mu),
    Component::of_fep(
      @fep.VarFree(prior=mu.kernel(), likelihood=k3),
      obs=0,
      overlap=mu,
    ),
    Component::of_sheaf(s4, overlap=mu),
    Component::of_ops(@ops.op_from_markov(k5), overlap=mu),
  ]
}

///|
/// 位元遮罩 m ∈ 1..31 所選的範疇子集（位元 i ↔ `Cat::all()[i]`；越界位元忽略）。
pub fn combo_cats(mask : Int32) -> Array[@markov.Cat] {
  let cs = @markov.Cat::all()
  let out = []
  for i, c in cs {
    if ((mask >> i) & 1) == 1 {
      out.push(c)
    }
  }
  out
}

///|
/// 所有 26 個黏合遮罩：先按 arity 2..5、同 arity 內按遮罩升冪（決定序）。
pub fn all_masks() -> Array[Int32] {
  let out = []
  for k in 2..<=5 {
    for m in 1..<32 {
      if combo_cats(m).length() == k {
        out.push(m)
      }
    }
  }
  out
}

///|
/// 依給定範疇子集建構嚴格黏合描述；未知範疇或重複子集會被拒絕。
pub fn glue_of(cats : Array[@markov.Cat]) -> Glue raise @markov.IllFormed {
  let by = "glue"
  @markov.require(
    cats.all(c => @markov.Cat::all().contains(c)),
    by~,
    "子集只可含五範疇",
  )
  @markov.require(
    cats.length() >= 2 && cats.length() <= 5,
    by~,
    "子集須含 2..5 個範疇",
  )
  for i, c in cats {
    @markov.require(!cats[:i].contains(c), by~, "子集不得重複")
  }
  let all = default_components()
  Glue::strict(all.filter(c => cats.contains(c.cat)))
}

///|
/// 依位元遮罩建構嚴格黏合描述。
pub fn glue_of_mask(mask : Int32) -> Glue raise @markov.IllFormed {
  glue_of(combo_cats(mask))
}

///|
/// 本範疇 26 種語法的樣本集；`cmd/catalog` 逐一裁決並出表。
pub fn gallery() -> Array[&@markov.Syntax] raise @markov.IllFormed {
  let out : Array[&@markov.Syntax] = []
  for m in all_masks() {
    let g : &@markov.Syntax = glue_of_mask(m)
    out.push(g)
  }
  out
}

///|
/// 黏合範疇 1, 2 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_2() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Optics])
}

///|
/// 黏合範疇 1, 3 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_3() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Fep])
}

///|
/// 黏合範疇 1, 4 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_4() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Sheaf])
}

///|
/// 黏合範疇 1, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Ops])
}

///|
/// 黏合範疇 2, 3 的便捷入口（等價於 `glue_of`）。
pub fn glue_2_3() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Optics, @markov.Fep])
}

///|
/// 黏合範疇 2, 4 的便捷入口（等價於 `glue_of`）。
pub fn glue_2_4() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Optics, @markov.Sheaf])
}

///|
/// 黏合範疇 2, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_2_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Optics, @markov.Ops])
}

///|
/// 黏合範疇 3, 4 的便捷入口（等價於 `glue_of`）。
pub fn glue_3_4() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Fep, @markov.Sheaf])
}

///|
/// 黏合範疇 3, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_3_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Fep, @markov.Ops])
}

///|
/// 黏合範疇 4, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_4_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Sheaf, @markov.Ops])
}

///|
/// 黏合範疇 1, 2, 3 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_2_3() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Optics, @markov.Fep])
}

///|
/// 黏合範疇 1, 2, 4 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_2_4() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Optics, @markov.Sheaf])
}

///|
/// 黏合範疇 1, 2, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_2_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Optics, @markov.Ops])
}

///|
/// 黏合範疇 1, 3, 4 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_3_4() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Fep, @markov.Sheaf])
}

///|
/// 黏合範疇 1, 3, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_3_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Fep, @markov.Ops])
}

///|
/// 黏合範疇 1, 4, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_4_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Sheaf, @markov.Ops])
}

///|
/// 黏合範疇 2, 3, 4 的便捷入口（等價於 `glue_of`）。
pub fn glue_2_3_4() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Optics, @markov.Fep, @markov.Sheaf])
}

///|
/// 黏合範疇 2, 3, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_2_3_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Optics, @markov.Fep, @markov.Ops])
}

///|
/// 黏合範疇 2, 4, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_2_4_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Optics, @markov.Sheaf, @markov.Ops])
}

///|
/// 黏合範疇 3, 4, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_3_4_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Fep, @markov.Sheaf, @markov.Ops])
}

///|
/// 黏合範疇 1, 2, 3, 4 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_2_3_4() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Optics, @markov.Fep, @markov.Sheaf])
}

///|
/// 黏合範疇 1, 2, 3, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_2_3_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Optics, @markov.Fep, @markov.Ops])
}

///|
/// 黏合範疇 1, 2, 4, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_2_4_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Optics, @markov.Sheaf, @markov.Ops])
}

///|
/// 黏合範疇 1, 3, 4, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_3_4_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Markov, @markov.Fep, @markov.Sheaf, @markov.Ops])
}

///|
/// 黏合範疇 2, 3, 4, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_2_3_4_5() -> Glue raise @markov.IllFormed {
  glue_of([@markov.Optics, @markov.Fep, @markov.Sheaf, @markov.Ops])
}

///|
/// 黏合範疇 1, 2, 3, 4, 5 的便捷入口（等價於 `glue_of`）。
pub fn glue_1_2_3_4_5() -> Glue raise @markov.IllFormed {
  glue_of([
    @markov.Markov,
    @markov.Optics,
    @markov.Fep,
    @markov.Sheaf,
    @markov.Ops,
  ])
}
