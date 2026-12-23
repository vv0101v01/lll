// ⑤′ 投影頭（第四輪）：截斷嶺迴歸＋自然梯度校準（T-lm-head2-1..3）

///|
/// 小合成模型（同 head_test 的 toy：H=2、V=4、d=2）＋head2 預設設定。
fn toy_head2_cfg() -> @lm.Head2Cfg {
  @lm.Head2Cfg::{
    topk: 4,
    ridge_frac: 0.05,
    n_cal: 2,
    cal_iters: 2,
    cal_kf: 4,
    cal_lr: 0.3,
    cal_damp: 0.05,
  }
}

///|
fn toy_head2() -> @lm.Head {
  let cnt = [[10.0, 5.0, 2.0, 0.5], [0.5, 2.0, 5.0, 10.0]]
  let p1 = [0.4, 0.3, 0.2, 0.1]
  let e = @markov.Kernel::flat(rows=4, cols=2, [1.0, 0.0, 0.8, 0.2, 0.2, 0.8, 0.0, 1.0])
  @lm.head_new2(cnt, p1, e, 0.5, toy_head2_cfg())
}

///|
test "T-lm-head2-1 截斷嶺：權重有限、每列 softmax 行和 1、投影似然為分佈" {
  let hd = toy_head2()
  assert_eq(hd.hsz, 2)
  assert_eq(hd.vocab, 4)
  assert_eq(hd.d, 2)
  for i in 0..<hd.w.length() {
    assert_true(!hd.w[i].is_nan() && hd.w[i].abs() < 1.0e6, msg="finite weight")
  }
  for h in 0..<2 {
    assert_true(@markov.is_stochastic(hd.likes[h]), msg="likes stochastic")
    assert_true(@markov.is_stochastic(hd.likes_proj[h]), msg="proj stochastic")
    // 投影排序保序：狀態 0 最高機率仍是輸出 0；狀態 1 是輸出 3
    let mut b0 = 0
    let mut bv0 = -1.0
    for o in 0..<4 {
      let v = @markov.at(hd.likes_proj[h], 0, o)
      if v > bv0 {
        bv0 = v
        b0 = o
      }
    }
    // NG 校準可移動 argmax 於前二名之內：h=0 → 0；h=1 → 2 或 3
    if h == 0 {
      assert_eq(b0, 0)
    } else {
      assert_true(b0 == 2 || b0 == 3, msg="state1 argmax in top-2")
    }
  }
}

///|
test "T-lm-head2-2 自然梯度：校準後受訓狀態的 NLL 不升" {
  // 造一個略微失配的投影（以較小嶺擬合），校準後應改善或不變
  let cnt = [[6.0, 3.0, 1.0, 0.5, 0.2, 0.1], [0.1, 0.2, 0.5, 1.0, 3.0, 6.0]]
  let p1 = [0.35, 0.25, 0.15, 0.1, 0.08, 0.07]
  let e = @markov.Kernel::flat(rows=6, cols=3, [
    1.0, 0.0, 0.0, 0.7, 0.7, 0.0, 0.6, 0.3, 0.7, 0.3, 0.6, 0.7, 0.0, 0.7, 0.7, 0.0,
    0.0, 1.0,
  ])
  let cfg0 = @lm.Head2Cfg::{
    topk: 6,
    ridge_frac: 0.02,
    n_cal: 0,
    cal_iters: 0,
    cal_kf: 6,
    cal_lr: 0.0,
    cal_damp: 0.05,
  }
  let hd0 = @lm.head_new2(cnt, p1, e, 0.5, cfg0)
  let cfg1 = @lm.Head2Cfg::{
    topk: 6,
    ridge_frac: 0.02,
    n_cal: 2,
    cal_iters: 2,
    cal_kf: 6,
    cal_lr: 0.3,
    cal_damp: 0.05,
  }
  let hd1 = @lm.head_new2(cnt, p1, e, 0.5, cfg1)
  // 以計數似然為目標的交叉熵（mu 為單位向量於狀態 0/1）
  let mut ce0 = 0.0
  let mut ce1 = 0.0
  for h in 0..<2 {
    for o in 0..<6 {
      let pt = @markov.at(hd0.likes[h], 0, o)
      let pp0 = @markov.at(hd0.likes_proj[h], 0, o)
      let pp1 = @markov.at(hd1.likes_proj[h], 0, o)
      ce0 = ce0 + pt * -@math.ln(if pp0 > 1.0e-300 { pp0 } else { 1.0e-300 })
      ce1 = ce1 + pt * -@math.ln(if pp1 > 1.0e-300 { pp1 } else { 1.0e-300 })
    }
  }
  // 校準後不應變差（數值上穩健：允許 1e-9 誤差帶）
  assert_true(ce1 <= ce0 + 1.0e-9, msg="NG calibration non-worsening")
  // 投影忠實度仍接近計數似然
  assert_true(@lm.head_proj_fidelity(hd1) < 0.05, msg="projection fidelity")
}

///|
test "T-lm-head2-3 packed CG：上三角打包 matvec 等價全矩陣；CG 解殘差小" {
  // 3×3 對稱正定 F
  let f = @markov.Kernel::flat(rows=3, cols=3, [4.0, 1.0, 0.5, 1.0, 3.0, 0.2, 0.5, 0.2, 2.0])
  let full = Array::make(9, 0.0)
  for i in 0..<3 {
    for j in 0..<3 {
      full[i * 3 + j] = @markov.at(f, i, j)
    }
  }
  let packed = @fep.sypack_pack(full, 3)
  let x = [1.0, -2.0, 0.5]
  let y = @fep.e_sypack(packed, 3, x)
  for i in 0..<3 {
    let mut acc = 0.0
    for j in 0..<3 {
      acc = acc + full[i * 3 + j] * x[j]
    }
    assert_true((y[i] - acc).abs() < 1.0e-12, msg="packed matvec = full")
  }
  // CG 解 F Δ = b（b = [1,2,3]）
  let b = [1.0, 2.0, 3.0]
  let dlt = @lm.head2_cg_solve(packed, 3, b, 20)
  for i in 0..<3 {
    let mut acc = 0.0
    for j in 0..<3 {
      acc = acc + full[i * 3 + j] * dlt[j]
    }
    assert_true((acc - b[i]).abs() < 1.0e-8, msg="CG residual")
  }
}
