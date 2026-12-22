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
  let p0 = @lm.online_likes(ol, hd, 0)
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
  let p_before = @lm.online_likes(ol, hd, 0)[1]
  let (_l0, l1, _r) = @lm.online_adapt(ol, hd, mus, 3, tgts, 3)
  let p_after = @lm.online_likes(ol, hd, 0)[1]
  assert_true(p_after > p_before, msg="context token probability rises")
  assert_true(ol.steps_done == 3, msg="steps counted")
  let _ = l1
  // reset 回到靜態（ΔW 歸零）
  @lm.online_reset(ol)
  let p_reset = @lm.online_likes(ol, hd, 0)[1]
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
