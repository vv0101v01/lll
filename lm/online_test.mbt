// ⑩ 推理期線上自然梯度（T-lm-online-1..4）

///|
/// 小模型 fixture（H=2、V=4、d=2）＋ 嵌入二維。
fn online_fixture() -> (@lm.OnlineNg, @lm.Head) {
  let hd = toy_head()
  let e2 = [[1.0, 0.0], [0.8, 0.2], [0.2, 0.8], [0.0, 1.0]]
  let ol = @lm.online_new(2, 2, 4, e2, 4, 0.5, 0.05, 8, 2)
  (ol, hd)
}

///|
test "T-lm-online-1 適應下降：重複序列上 NLL_after ≤ NLL_before（3 步內）" {
  let (ol, hd) = online_fixture()
  // 上下文：狀態 0 → token 1 主導；狀態 1 → token 2 主導
  let mus = [0.9, 0.1, 0.9, 0.1, 0.1, 0.9, 0.1, 0.9]
  let tgts = [1, 1, 2, 2]
  let (l0, l1, resid) = @lm.online_adapt(ol, hd, mus, 4, tgts, 3)
  assert_true(l1 <= l0 + 1.0e-9, msg="NLL not increased")
  assert_true(l1 < l0, msg="NLL strictly decreased")
  assert_true(resid < 1.0e-6, msg="CG residual small")
  assert_eq(ol.steps_done, 3)
}

///|
test "T-lm-online-2 sypack/CG：packed matvec 與稠密等值（@fep 見證）；CG 殘差小" {
  // 對稱 F 打包 → @fep.sypack_matvec_residual 應 ≈ 0
  let n = 4
  let full = Array::make(n * n, 0.0)
  for i in 0..<n {
    for j in 0..<n {
      full[i * n + j] = if i == j {
        2.0 + i.to_double()
      } else {
        0.1 / (1 + i + j).to_double()
      }
    }
  }
  // 對稱化
  for i in 0..<n {
    for j in 0..<(i + 1) {
      let avg = 0.5 * (full[i * n + j] + full[j * n + i])
      full[i * n + j] = avg
      full[j * n + i] = avg
    }
  }
  let x = [1.0, -0.5, 0.25, 0.75]
  let r = @fep.sypack_matvec_residual(full, n, x)
  assert_true(r < 1.0e-12, msg="packed = dense matvec")
  // 經 online 的 CG：F 打包後解 FΔ=g 殘差小
  let (ol, hd) = online_fixture()
  let mus = [0.5, 0.5, 0.5, 0.5]
  let tgts = [0, 3]
  let (_l0, _l1, resid) = @lm.online_adapt(ol, hd, mus, 2, tgts, 1)
  assert_true(resid < 1.0e-6, msg="CG solve residual small")
  assert_true(ol.last_resid < 1.0e-6, msg="last_resid recorded")
}

///|
test "T-lm-online-3 零步不動：steps=0 ⇒ ΔW 全零、NLL 不變" {
  let (ol, hd) = online_fixture()
  let mus = [0.7, 0.3, 0.2, 0.8]
  let tgts = [1, 2]
  let (l0, l1, _r) = @lm.online_adapt(ol, hd, mus, 2, tgts, 0)
  assert_eq(l0, l1)
  for i in 0..<ol.dw.length() {
    assert_eq(ol.dw[i], 0.0)
  }
  assert_eq(ol.steps_done, 0)
  // 靜態極限：無 ΔW 之 p_h = Head 原投影，逐位等於 head likes_proj
  let p0 = @lm.online_row_prob(ol, hd, 0)
  for o in 0..<4 {
    let refv = @markov.at(hd.likes_proj[0], 0, o)
    assert_true(
      (p0[o] - refv).abs() < 1.0e-9,
      msg="static proj = head likes_proj",
    )
  }
}

///|
test "T-lm-online-4 上下文編碼：反覆適應 A→B 後 p_online(1|μ) 上升" {
  let (ol, hd) = online_fixture()
  let mus = [1.0, 0.0, 1.0, 0.0, 1.0, 0.0]
  let tgts = [1, 1, 1]
  let p_before = @lm.online_row_prob(ol, hd, 0)[1]
  let (_l0, l1, _r) = @lm.online_adapt(ol, hd, mus, 3, tgts, 3)
  let p_after = @lm.online_row_prob(ol, hd, 0)[1]
  assert_true(p_after > p_before, msg="context token probability rises")
  assert_true(ol.steps_done == 3, msg="steps counted")
  let _ = l1
  // reset 回到靜態（ΔW 歸零）
  @lm.online_reset(ol)
  let p_reset = @lm.online_row_prob(ol, hd, 0)[1]
  assert_true((p_reset - p_before).abs() < 1.0e-12, msg="reset = static")
}

///|
test "T-lm-online 回歸：logit 含 NaN 時投影分佈整列為 NaN（不得部分未歸一）" {
  let e2 = [[1.0, 0.0], [0.0 / 0.0, 0.0], [0.2, 0.8], [0.0, 1.0]]
  let hd = toy_head()
  let ol = @lm.online_new(2, 2, 4, e2, 4, 0.5, 0.05, 8, 2)
  let p = @lm.online_row_prob(ol, hd, 0)
  for x in p {
    assert_true(x.is_nan(), msg="row must be NaN")
  }
}

///|
/// T-lkri-1（應用級）：w_loss 梯度隔離——真實線上 NG 管線。
/// 感知序列以真實 `state_step` 遞推（與 w 無關，感知不受遮）；
/// loss 與梯度層乘 w_loss：全遮精確 0、可加、隔離段數據改動不改 ΔW 一位；
/// 全管線（lm5 真實模型）w≡1 ≡ 非加權路徑位元恆等。
test "T-lkri-1 w_loss 梯度隔離（真實線上 NG 管線）" {
  let n = 8
  // 感知：真實狀態遞推建 mu（交替輸入；builder 不讀 w）
  let sd = @lm.state_dyn_plain(2, 0.1, 0.1)
  let mus = Array::make(n * 2, 0.0)
  for i in 0..<n {
    let u = if i % 2 == 0 { [0.8, 0.2] } else { [0.2, 0.8] }
    let mu = @lm.state_step(sd, u)
    mus[i * 2] = mu[0]
    mus[i * 2 + 1] = mu[1]
  }
  let tgts = [1, 1, 2, 2, 1, 2, 1, 2]
  assert_true(
    mus[4] > 0.0 && mus[6] > 0.0,
    msg="遮罩段狀態照樣前進（感知不受遮）",
  )
  assert_true(mus[0] != mus[6], msg="狀態隨序演化（真實軌跡）")

  let ones = Array::make(n, 1.0)
  let mask = [1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
  let comp = Array::make(n, 0.0)
  for i in 0..<n {
    comp[i] = 1.0 - mask[i]
  }

  // loss 層可加性：s(ones) = s(comp) + s(mask)（1e-12）、權重和精確
  let (ol0, hd0) = online_fixture()
  let (s1, w1) = @lm.online_nll_w(ol0, hd0, mus, n, tgts, ones)
  let (sm, wm) = @lm.online_nll_w(ol0, hd0, mus, n, tgts, mask)
  let (sc, wc) = @lm.online_nll_w(ol0, hd0, mus, n, tgts, comp)
  assert_true((s1 - sc - sm).abs() <= 1.0e-12, msg="loss 可加")
  assert_true(w1 == 8.0 && wm == 6.0 && wc == 2.0, msg="權重和")

  // 全遮 → 梯度精確 0（mass/tbar 全 0 → 無狀態更新）
  let (olz, hdz) = online_fixture()
  let zeros = Array::make(n, 0.0)
  let (lz0, lz1, _) = @lm.online_adapt_w(olz, hdz, mus, n, tgts, zeros, 2)
  assert_true(lz0 == 0.0 && lz1 == 0.0, msg="全遮 loss 精確 0")
  for k in 0..<olz.dw.length() {
    assert_true(olz.dw[k] == 0.0, msg="全遮 dw 精確 0")
  }

  // 隔離（精確）：mask 遮罩（遮段 w=0）下，遮段 mu/targets 改動不改 ΔW 一位
  let (olA, hdA) = online_fixture()
  let (la0, la1, _) = @lm.online_adapt_w(olA, hdA, mus, n, tgts, mask, 2)
  let mus2 = Array::make(n * 2, 0.0)
  for i in 0..<(n * 2) {
    mus2[i] = mus[i]
  }
  let tg2 = [1, 1, 2, 2, 1, 2, 1, 2]
  for i in 2..<4 {
    mus2[i * 2] = 999.0
    mus2[i * 2 + 1] = 999.0
    tg2[i] = 3
  }
  let (olB, hdB) = online_fixture()
  let (lb0, lb1, _) = @lm.online_adapt_w(olB, hdB, mus2, n, tg2, mask, 2)
  for k in 0..<olA.dw.length() {
    assert_true(
      olA.dw[k] == olB.dw[k],
      msg="隔離段數據改動不改 ΔW 一位",
    )
  }
  assert_true(la0 == lb0 && la1 == lb1, msg="隔離段 loss 不變")

  // 全管線（真實 lm5 模型）：w≡1 與非加權路徑位元恆等；遮罩改變梯度
  let arena = @markov.Arena(1 << 16)
  let m = @lm.lm5_pretrain(@lm.sample_text(60), tiny5_cfg(), arena)
  let nv = m.tokens.length() - m.train_n
  assert_true(nv >= 40, msg="val 段足夠 ctx=32")
  let ctx = Array::makei(32, fn(i) { m.tokens[m.train_n + i] })
  let ones2 = Array::make(31, 1.0)
  let mask2 = Array::make(31, 1.0)
  for i in 10..<16 {
    mask2[i] = 0.0
  }
  let olA5 = @lm.online_new_for_model5(m)
  let (a0, a1, _) = @lm.lm5_online_context_adapt_w(m, olA5, ctx, 2, ones2)
  let olB5 = @lm.online_new_for_model5(m)
  let (b0, b1, _) = @lm.lm5_online_context_adapt(m, olB5, ctx, 2)
  assert_true(a0 == b0 && a1 == b1, msg="w≡1 ≡ 非加權（loss 位元）")
  for k in 0..<olA5.dw.length() {
    assert_true(olA5.dw[k] == olB5.dw[k], msg="w≡1 梯度位元恆等")
  }
  let olC5 = @lm.online_new_for_model5(m)
  let (c0, _, _) = @lm.lm5_online_context_adapt_w(m, olC5, ctx, 2, mask2)
  let mut diff = false
  for k in 0..<olA5.dw.length() {
    if olA5.dw[k] != olC5.dw[k] {
      diff = true
    }
  }
  assert_true(diff, msg="遮罩段改變梯度（非空算子）")
  assert_true(c0 != a0, msg="遮罩 loss ≠ 全量 loss")
}
