// 五範疇黏合：26 種組合、跨 arity 協調律、可證偽負見證與中立載荷往返。

///|
fn refused(build : () -> Unit raise @markov.IllFormed) -> String {
  let mut by = ""
  build() catch {
    @markov.IllFormed(by=who, ..) => by = who
  }
  by
}

///|
fn expect(ok : Bool, msg~ : String) -> Unit raise {
  assert_true(ok, msg~)
}

///|
test "T-glue-env 五範疇 Envelope 零拷貝往返與原生不變量" {
  let cs = @glue.default_components()
  expect(cs.length() == 5, msg="五範疇各一份局部截面")
  let want = [
    @markov.Markov,
    @markov.Optics,
    @markov.Fep,
    @markov.Sheaf,
    @markov.Ops,
  ]
  for i, c in cs {
    expect(c.cat == want[i], msg="名錄次序")
    expect(!c.native_gap.is_nan(), msg="原生缺陷非 NaN")
    expect(c.native_gap <= 1.0e-9, msg="原生不變量成立")
  }
  // 範疇1 中立載荷：零拷貝且數值逐格一致
  let k = cs[0].kernel()
  let env = @edsl_low.iface_release(k)
  let back = @edsl_low.iface_glue(env)
  expect(@edsl_low.zshare_witness(env), msg="共享緩衝零拷貝契約")
  expect(@markov.max_diff(k, back) <= 1.0e-12, msg="Envelope 數值一致")
  // 範疇5 中立載荷：TypedOp ↔ Envelope ↔ TypedOp
  let op = @ops.op_from_markov(
    @markov.Kernel::flat(rows=2, cols=2, [0.8, 0.2, 0.3, 0.7]),
  )
  expect(
    @ops.iface_roundtrip_residual(op) <= 1.0e-12,
    msg="ops Envelope 往返",
  )
  // 非單位 law：以 k 自身為第二態射，Cat 1↔5 函子性仍須成立
  let kk = cs[4].kernel()
  expect(
    @ops.op_markov_functor_residual(kk, kk) <= 1.0e-12,
    msg="ops 非單位函子性",
  )
  // FEP 先驗偏離共同邊界時，原生缺陷必須暴露（不可被 overlap_residual 掩蓋）
  let mu_bad = @markov.Law::of([0.5, 0.5])
  let v_bad = @fep.VarFree(prior=mu_bad.kernel(), likelihood=cs[2].kernel())
  let c_bad = @glue.Component::of_fep(v_bad, obs=0, overlap=cs[2].overlap)
  expect(
    c_bad.native_gap > 1.0e-3,
    msg="FEP 先驗與共同邊界不一致被偵測",
  )
}

///|
test "T-glue-gallery 26 種黏合語法全部成立且名稱相異" {
  let rows = @markov.audit(@glue.gallery())
  expect(rows.length() == 26, msg="10+10+5+1 = 26")
  let names = []
  for r in rows {
    expect(
      r.verdict.ok,
      msg="\{r.sign.name} 主張成立，缺口=\{r.verdict.gap}",
    )
    expect(!names.contains(r.sign.name), msg="名稱不重複")
    names.push(r.sign.name)
    expect(r.sign.home == "glue", msg="模組為 glue")
    expect(r.sign.cat == @markov.Markov, msg="共同基底為馬可夫範疇")
    expect(r.text.contains("⊞"), msg="記號含黏合運算子")
  }
  expect(names[0] == "glue[1,2]", msg="首個兩兩黏合")
  expect(names[25] == "glue[1,2,3,4,5]", msg="末個五全黏合")
}

///|
test "T-glue-2/3/4/5 各 arity 的黏合聯合逐格等於獨立乘積公式" {
  let cs = @glue.default_components()
  for m in @glue.all_masks() {
    let chosen = cs.filter(c => @glue.combo_cats(m).contains(c.cat))
    let g = @glue.glue_of_mask(m)
    let joint = g.run()
    let n = chosen[0].overlap.size()
    let w = chosen.fold(init=1, (acc, c) => acc * c.fiber.cod())
    expect(joint.rows == 1 && joint.cols == n * w, msg="聯合維度")
    expect(@markov.is_stochastic(joint), msg="黏合聯合列隨機")
    // 獨立路徑：直接以 a 與各翼的 b 逐格相乘，不呼叫 @glue.glue_joint
    let strides = Array::makei(chosen.length(), j => {
      let mut s = 1
      for l in (j + 1)..<chosen.length() {
        s = s * chosen[l].fiber.cod()
      }
      s
    })
    for col in 0..<joint.cols {
      let a = col / w
      let mut off = col % w
      let mut want = @markov.at(chosen[0].overlap.kernel(), 0, a)
      for j, c in chosen {
        let b = off / strides[j]
        off = off % strides[j]
        want = want * @markov.at(c.kernel(), a, b)
      }
      expect(
        (@markov.at(joint, 0, col) - want).abs() <= 1.0e-12,
        msg="逐格乘積公式",
      )
    }
    expect(g.judge().ok, msg="主張成立")
  }
}

///|
test "T-glue-coh 26 組跨 arity 投影協調律 G(S)|_T = G(T)" {
  for s in @glue.all_masks() {
    let gs = @glue.glue_of_mask(s)
    for t in @glue.all_masks() {
      if (s & t) == t {
        let gt = @glue.glue_of_mask(t)
        expect(
          @glue.coherence_residual(gs, gt) <= 1.0e-9,
          msg="\{gs.sign().name} → \{gt.sign().name} 協調",
        )
      }
    }
  }
  // 負見證：把子覆蓋的 overlap 改掉，協調律必須失效
  let full = @glue.glue_1_2_3_4_5()
  let broken = @glue.default_components()
  let mu_bad = @markov.Law::of([0.5, 0.5])
  broken[0] = @glue.Component::of_markov(
    @markov.Stoch(@markov.Kernel::flat(rows=2, cols=2, [0.7, 0.3, 0.2, 0.8])),
    overlap=mu_bad,
  )
  let gt_bad = @glue.Glue::Glue([broken[0], broken[1]])
  expect(
    @glue.coherence_residual(full, gt_bad) > 1.0e-3,
    msg="不一致子覆蓋破壞協調律",
  )
}

///|
test "T-glue-neg 交集不一致、重複範疇與 arity 皆為可證偽失敗" {
  let cs = @glue.default_components()
  // 交集不一致：overlap 改為 [0.5, 0.5]，strict 須拒絕、judge 須不成立
  let mu_bad = @markov.Law::of([0.5, 0.5])
  let bad = [
    @glue.Component::of_markov(@markov.Stoch(cs[0].kernel()), overlap=mu_bad),
    cs[1],
    cs[2],
  ]
  let g = @glue.Glue::Glue(bad)
  let verdict = g.judge()
  expect(!verdict.ok, msg="交集不一致 → 主張不成立")
  expect(verdict.gap > 1.0e-3, msg="缺口非恆零")
  expect(
    refused(() => {
      let _ = @glue.Glue::strict(bad)
    }) ==
    "glue",
    msg="strict 拒絕",
  )
  // 負見證：非列隨機核寫不出 Stoch
  expect(
    refused(() => {
      let _ = @markov.Stoch(
        @markov.Kernel::flat(rows=2, cols=2, [1.2, -0.2, 0.2, 0.8]),
      )
    }) ==
    "Stoch",
    msg="Stoch 拒絕非隨機核",
  )
  // 重複範疇、arity 越界
  expect(
    refused(() => {
      let _ = @glue.Glue::Glue([cs[0], cs[0]])
    }) ==
    "glue",
    msg="重複範疇被拒",
  )
  expect(
    refused(() => {
      let _ = @glue.Glue::Glue([cs[0]])
    }) ==
    "glue",
    msg="arity < 2 被拒",
  )
  // 空族／非單列核不得恆真（防呆）
  expect(@glue.overlap_residual([]) == 1.0, msg="空族交集不恆真")
  expect(@glue.native_residual([]) == 1.0, msg="空族原生不恆真")
  expect(
    @glue.norm_residual(@markov.idn(2)) == 1.0,
    msg="非單列核不視為聯合分佈",
  )
  // 層論補丁的 A 邊緣偏離共同邊界時，原生缺陷須大於容差
  let patch_bad = @markov.Kernel::flat(rows=1, cols=4, [0.20, 0.10, 0.23, 0.47])
  let s_bad = @glue.Component::of_sheaf(patch_bad, overlap=cs[3].overlap)
  expect(s_bad.native_gap > 1.0e-3, msg="層論交集限制不一致被偵測")
}

///|
test "T-glue-named 26 個具名入口與 gallery 逐一對應" {
  let entries : Array[(String, () -> @glue.Glue raise @markov.IllFormed)] = [
    ("glue[1,2]", @glue.glue_1_2),
    ("glue[1,3]", @glue.glue_1_3),
    ("glue[2,3]", @glue.glue_2_3),
    ("glue[1,4]", @glue.glue_1_4),
    ("glue[2,4]", @glue.glue_2_4),
    ("glue[3,4]", @glue.glue_3_4),
    ("glue[1,5]", @glue.glue_1_5),
    ("glue[2,5]", @glue.glue_2_5),
    ("glue[3,5]", @glue.glue_3_5),
    ("glue[4,5]", @glue.glue_4_5),
    ("glue[1,2,3]", @glue.glue_1_2_3),
    ("glue[1,2,4]", @glue.glue_1_2_4),
    ("glue[1,3,4]", @glue.glue_1_3_4),
    ("glue[2,3,4]", @glue.glue_2_3_4),
    ("glue[1,2,5]", @glue.glue_1_2_5),
    ("glue[1,3,5]", @glue.glue_1_3_5),
    ("glue[2,3,5]", @glue.glue_2_3_5),
    ("glue[1,4,5]", @glue.glue_1_4_5),
    ("glue[2,4,5]", @glue.glue_2_4_5),
    ("glue[3,4,5]", @glue.glue_3_4_5),
    ("glue[1,2,3,4]", @glue.glue_1_2_3_4),
    ("glue[1,2,3,5]", @glue.glue_1_2_3_5),
    ("glue[1,2,4,5]", @glue.glue_1_2_4_5),
    ("glue[1,3,4,5]", @glue.glue_1_3_4_5),
    ("glue[2,3,4,5]", @glue.glue_2_3_4_5),
    ("glue[1,2,3,4,5]", @glue.glue_1_2_3_4_5),
  ]
  let rows = @markov.audit(@glue.gallery())
  expect(entries.length() == rows.length(), msg="26 個入口")
  for i, e in entries {
    let g = (e.1)()
    expect(g.sign().name == e.0, msg="名稱對應")
    expect(g.sign().name == rows[i].sign.name, msg="與 gallery 次序一致")
    expect(g.judge().ok, msg="主張成立")
  }
}
