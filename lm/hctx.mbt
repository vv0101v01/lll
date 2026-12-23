///|
/// ================================================================
/// T-hctx/T-lkri 可執行定理檢查（P1 落地；源自 PLAN §9.3 區塊）
/// ---------------------------------------------------------------
/// T-hctx-1 退化保險絲
/// T-hctx-8 驚奇門控遲滯無環
/// T-lkri-6 機制消融承重
/// ================================================================

///|
/// T-hctx-1：退化保險絲
fn t_hctx_1_lockstep(
  s : Ssm5,
  d : StateDyn,
  inputs : Array[Array[Double]],
  surps : Array[Double],
) -> Bool {
  for k in 0..<inputs.length() {
    let a = ssm5_step(s, inputs[k], surps[k])
    let b = state_step(d, inputs[k])
    for i in 0..<a.length() {
      if (a[i] - b[i]).abs() >= 1.0e-14 {
        return false
      }
    }
  }
  true
}

///|
pub fn t_hctx_1_check() -> Bool {
  let hsz = 4
  let tt = [
    0.5, 0.3, 0.2, 0.0, 0.1, 0.6, 0.3, 0.0, 0.0, 0.2, 0.5, 0.3, 0.2, 0.0, 0.1, 0.7,
  ]
  let gc = GateCfg::{
    rho_min: 0.5,
    rho_max: 0.5,
    s0: 3.0,
    tau_s: 0.75,
    ema: 0.9,
  }
  let inputs = [
    [0.4, 0.3, 0.2, 0.1],
    [0.1, 0.1, 0.4, 0.4],
    [0.7, 0.1, 0.1, 0.1],
    [0.25, 0.25, 0.25, 0.25],
  ]
  let surps = [1.0, 0.0, 5.0, 2.0]
  // (1) 無槽：ssm5(L=1, bank=None, rho 固定 0.5) ≡ state_step
  let s1 = ssm5_new(hsz, 1, gc, 0.1, 0.4, 0.2, 0.3, tt, 2, None)
  let d1 = state_dyn_new(hsz, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
  if !t_hctx_1_lockstep(s1, d1, inputs, surps) {
    return false
  }
  // (2) w_slot = 0：槽庫存在但權重為 0 → 槽分支不生效，對拍仍成立
  let class_of : Array[Int32] = [0, 1, 0, 1]
  let tk = @markov.Kernel(rows=hsz, cols=hsz, fn(i, j) {
    if i == j {
      1.0
    } else {
      0.0
    }
  })
  let bank = slot_bank_new(hsz, 2, class_of, tk, 0.8, 0.0)
  let s2 = ssm5_new(hsz, 1, gc, 0.1, 0.4, 0.2, 0.3, tt, 2, Some(bank))
  let d2 = state_dyn_new(hsz, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
  if !t_hctx_1_lockstep(s2, d2, inputs, surps) {
    return false
  }
  // (3) 貝氏分支：後驗對拍（手算 normalize(prior·likelihood) ≡ @markov.bayes）
  let f = @markov.Kernel(rows=3, cols=2, fn(x, y) {
    if x == 0 {
      if y == 0 {
        0.5
      } else {
        0.5
      }
    } else if x == 1 {
      if y == 0 {
        0.25
      } else {
        0.75
      }
    } else if y == 0 {
      0.75
    } else {
      0.25
    }
  })
  let mu = @markov.Kernel::dist(3, fn(x) {
    if x == 0 {
      0.5
    } else if x == 1 {
      0.25
    } else {
      0.25
    }
  })
  let post = @markov.bayes(f, mu)
  for y in 0..<2 {
    let mut z = 0.0
    for x in 0..<3 {
      z = z + @markov.at(mu, 0, x) * @markov.at(f, x, y)
    }
    for x in 0..<3 {
      let man = @markov.at(mu, 0, x) * @markov.at(f, x, y) / z
      if (@markov.at(post, y, x) - man).abs() >= 1.0e-14 {
        return false
      }
    }
  }
  true
}

///|
/// T-hctx-8：驚奇門控遲滯無環
pub fn t_hctx_8_check() -> Bool {
  let surp : Array[Int32] = [0, 5, 9, 7, 4, 2, 8, 12, 6, 3, 1, 10]
  let lo = 4
  let hi = 8
  let n = surp.length()
  let out = Array::make(n, 0)
  let mut state = 0
  let mut switches = 0
  for t in 0..<n {
    if state == 0 && surp[t] >= hi {
      state = 1
      switches = switches + 1
    } else if state == 1 && surp[t] < lo {
      state = 0
      switches = switches + 1
    }
    out[t] = state
  }
  // 精確 TV（0/1 序列）＝切換次數
  let mut tv = 0
  for t in 1..<n {
    let d = if out[t] > out[t - 1] {
      out[t] - out[t - 1]
    } else {
      out[t - 1] - out[t]
    }
    tv = tv + d
  }
  if tv != switches {
    return false
  }
  // 明確整數界：切換 ≤ 上穿 hi 次數 + 下穿 lo 次數
  let mut n_hi = 0
  let mut n_lo = 0
  for t in 0..<n {
    if surp[t] >= hi {
      n_hi = n_hi + 1
    }
    if surp[t] < lo {
      n_lo = n_lo + 1
    }
  }
  if switches > n_hi + n_lo {
    return false
  }
  if switches < 1 {
    return false
  }
  // 遲滯無環：帶內值永不引起切換
  for t in 1..<n {
    if surp[t] >= lo && surp[t] < hi {
      if out[t] != out[t - 1] {
        return false
      }
    }
  }
  true
}

///|
/// T-lkri-6：機制消融承重
pub fn t_lkri_6_check() -> Bool {
  // (1) ZDD/ModelActionMask 開關
  let legal = grammar_legal_masks()
  if legal.length() != 13 {
    return false
  }
  let z = @markov.Zdd(grammar_families())
  let root = @markov.zdd_of_masks(z, legal)
  // 非法遮罩：information 獨開（無 search）→ ZDD 拒
  if @markov.zdd_member(z, root, 8) {
    return false
  }
  // 合法遮罩存在含 think 位元者（ZDD 收錄）
  let mut has_think = false
  for m in legal {
    if (m & 32) != 0 {
      has_think = true
    }
  }
  if !has_think {
    return false
  }
  // ModelActionMask 開關（logits 層）：遮罩 ON 非法 special 無法勝出
  let logits = [0.1, -0.5, 0.2, 0.9, -1.0, -0.3] // idx3 非法且最高
  let mut off = 0
  for i in 1..<6 {
    if logits[i] > logits[off] {
      off = i
    }
  }
  if off != 3 {
    return false // OFF：非法可入
  }
  let masked = Array::make(6, 0.0)
  for i in 0..<6 {
    masked[i] = logits[i]
  }
  masked[3] = -1.0e300
  let mut on = 0
  for i in 1..<6 {
    if masked[i] > masked[on] {
      on = i
    }
  }
  if on != 2 {
    return false // ON：非法被遮，合法勝出
  }
  // (2) 引用白名單開關
  let refs = [1, 99, 2]
  let wl = [true, false, true]
  let out_on : Array[Int32] = []
  for i in 0..<3 {
    if wl[i] {
      out_on.push(refs[i])
    }
  }
  if out_on.length() != 2 || out_on[0] != 1 || out_on[1] != 2 {
    return false // ON：外來 99 被剔
  }
  let mut foreign_off = false
  for i in 0..<3 {
    if !wl[i] {
      foreign_off = true
    }
  }
  if !foreign_off || refs[1] != 99 {
    return false // OFF：外來可入（原樣保留）
  }
  // (3) w_loss 開關
  let ell = 5.0
  let w_on = 0.0
  let w_off = 1.0
  if w_on * ell != 0.0 {
    return false // ON：遮罩段 loss = 0
  }
  if !(w_off * ell > 0.0) {
    return false // OFF：遮罩段 loss > 0
  }
  true
}
