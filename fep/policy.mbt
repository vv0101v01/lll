///|
/// ---------------- 範疇3：預期自由能與認知／實用價值 ----------------
/// 活動推論離散實例（bandit 型）：狀態 s、動作 a、結果 o；
///   預測分佈 Q(o|a) = μ∘likes[a]；後驗 post(·|o,a) ∝ μ·likes[a](·,o)。
/// 預期自由能（期望變分自由能）：
///     G(a) = Σ_o Q(o|a)·F(post_o; o) = E_Q[complexity] − E_Q[accuracy]
/// 精確推斷下塌縮為 G(a) = E_Q[−ln ν_a(o)]（期望驚奇度）。
/// 認知價值 V_e = I(S;O|a)（資訊增益）；實用價值 V_p = E_Q[ln pref(o)]。
/// 定理：
///   T3-ef-1 G 恆等式：G = E[C] − E[A]，且精確 q 下 G = E_Q[−ln ν]。
///   T3-val-1 V_e = H(Q(O)) − E_s[H(likes_a(s,·))]（資訊增益身分）；
///           V_e ≥ 0（非負）；結果與狀態獨立 ⇔ V_e = 0（見證）。

///|
pub struct Fep {
  s : Int32 // 狀態數
  o : Int32 // 結果數
  na : Int32 // 動作數
  mu : @markov.Kernel // 1×S 先驗
  likes : Array[@markov.Kernel] // likes[a] : S→O
  pref : @markov.Kernel // 1×O 偏好（可含零）
}

///|
pub fn Fep::Fep(
  prior~ : @markov.Kernel,
  likes~ : Array[@markov.Kernel],
  pref~ : @markov.Kernel,
) -> Fep {
  if prior.rows != 1 || likes.length() < 1 || pref.rows != 1 {
    abort("Fep: need Dist prior, Dist pref and at least one action")
  }
  for k in likes {
    if k.rows != prior.cols || k.cols != pref.cols {
      abort("Fep: likes[a] must be S→O")
    }
  }
  { s: prior.cols, o: pref.cols, na: likes.length(), mu: prior, likes, pref, }
}

///|
/// 預測結果分佈 Q(·|a)（1×O）。
pub fn predict_out(b : Fep, a : Int32) -> @markov.Kernel {
  if a < 0 || a >= b.na {
    abort("predict_out: action out of range")
  }
  @markov.pushforward(b.mu, b.likes[a])
}

///|
/// 後驗 post(·|o,a)（1×S）；零證據 abort。
pub fn post_out(b : Fep, a : Int32, yy : Int32) -> @markov.Kernel {
  if a < 0 || a >= b.na || yy < 0 || yy >= b.o {
    abort("post_out: index out of range")
  }
  let lk = b.likes[a]
  let mut z = 0.0
  for x in 0..<b.s {
    z = z + @markov.at(b.mu, 0, x) * @markov.at(lk, x, yy)
  }
  if z <= 1.0e-300 {
    abort("post_out: zero evidence")
  }
  @markov.Kernel::dist(b.s, fn(x) {
    @markov.at(b.mu, 0, x) * @markov.at(lk, x, yy) / z
  })
}

///|
/// 預期自由能 G(a) = Σ_o Q(o|a)·F(post_o; o)（以 vfe 逐結果計算）。
pub fn g_expect(b : Fep, a : Int32) -> Double {
  let q = predict_out(b, a)
  let v = VarFree(prior=b.mu, likelihood=b.likes[a])
  let mut acc = 0.0
  for yy in 0..<b.o {
    let w = @markov.at(q, 0, yy)
    if w > 1.0e-300 {
      acc = acc + w * vfe(v, post_out(b, a, yy), yy)
    }
  }
  acc
}

///|
/// T3-ef-1a：|G(a) − E_Q[−ln ν(o)]|（精確推斷塌縮）。
pub fn g_collapse_residual(b : Fep, a : Int32) -> Double {
  let q = predict_out(b, a)
  let nu = @markov.pushforward(b.mu, b.likes[a])
  let lhs = g_expect(b, a)
  let mut rhs = 0.0
  for yy in 0..<b.o {
    let w = @markov.at(q, 0, yy)
    if w > 1.0e-300 {
      let nv = @markov.at(nu, 0, yy)
      if nv <= 1.0e-300 {
        return 1.0e300
      }
      rhs = rhs + w * -@math.ln(nv)
    }
  }
  (lhs - rhs).abs()
}

///|
/// T3-ef-1b：|G(a) − (E[C] − E[A])|（分解期望版）。
pub fn g_decomp_residual(b : Fep, a : Int32) -> Double {
  let q = predict_out(b, a)
  let v = VarFree(prior=b.mu, likelihood=b.likes[a])
  let mut ec = 0.0
  let mut ea = 0.0
  for yy in 0..<b.o {
    let w = @markov.at(q, 0, yy)
    if w > 1.0e-300 {
      let p = post_out(b, a, yy)
      ec = ec + w * complexity(v, p)
      ea = ea + w * accuracy(v, p, yy)
    }
  }
  (g_expect(b, a) - (ec - ea)).abs()
}

///|
/// 認知價值（資訊增益）V_e(a) = Σ_o Q(o)·KL(post_o‖μ) = I(S;O|a)。
pub fn epistemic_value(b : Fep, a : Int32) -> Double {
  let q = predict_out(b, a)
  let mut acc = 0.0
  for yy in 0..<b.o {
    let w = @markov.at(q, 0, yy)
    if w > 1.0e-300 {
      let p = post_out(b, a, yy)
      let mut kl = 0.0
      for x in 0..<b.s {
        let px = @markov.at(p, 0, x)
        if px > 0.0 {
          let mx = @markov.at(b.mu, 0, x)
          if mx <= 0.0 {
            return 1.0e300
          }
          kl = kl + px * @math.ln(px / mx)
        }
      }
      acc = acc + w * kl
    }
  }
  acc
}

///|
/// 實用價值 V_p(a) = E_Q[ln pref(o)]；pref(o)=0 且 Q(o)>0 → −1e300 計。
pub fn pragmatic_value(b : Fep, a : Int32) -> Double {
  let q = predict_out(b, a)
  let mut acc = 0.0
  for yy in 0..<b.o {
    let w = @markov.at(q, 0, yy)
    if w > 1.0e-300 {
      let pf = @markov.at(b.pref, 0, yy)
      if pf <= 0.0 {
        acc = acc - 1.0e300
      } else {
        acc = acc + w * @math.ln(pf)
      }
    }
  }
  acc
}

///|
/// T3-val-1a：|V_e − (H(Q(O)) − E_s[H(likes(s,·))])|（資訊增益身分）。
pub fn epistemic_identity_residual(b : Fep, a : Int32) -> Double {
  let q = predict_out(b, a)
  let mut rhs = expected_surprisal(q)
  for x in 0..<b.s {
    let mx = @markov.at(b.mu, 0, x)
    if mx > 0.0 {
      let row = @markov.Kernel::dist(b.o, fn(k) { @markov.at(b.likes[a], x, k) })
      rhs = rhs - mx * expected_surprisal(row)
    }
  }
  (epistemic_value(b, a) - rhs).abs()
}

///|
/// 最小 G 動作（平手取較小索引）——預期自由能最小化策略選擇算法。
/// 注意：此處 G(a) = E_Q[−ln ν_a(o)] = H(Q(O|a))，**不含偏好 `pref`**；
/// 要依偏好選動作須用 `select_value`（偏好由 V_p 進入）。
pub fn select_g(b : Fep) -> Int32 {
  let mut best = 0
  let mut bv = g_expect(b, 0)
  for a in 1..<b.na {
    let v = g_expect(b, a)
    if v < bv {
      bv = v
      best = a
    }
  }
  best
}

///|
/// 最大 (V_e + V_p) 動作（平手取較小索引）——價值最大化策略選擇算法。
pub fn select_value(b : Fep) -> Int32 {
  let mut best = 0
  let mut bv = epistemic_value(b, 0) + pragmatic_value(b, 0)
  for a in 1..<b.na {
    let v = epistemic_value(b, a) + pragmatic_value(b, a)
    if v > bv {
      bv = v
      best = a
    }
  }
  best
}
