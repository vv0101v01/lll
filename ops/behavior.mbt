///|
/// ---------------- 範疇5.12：行為函子與時間區間層黏合（Behavior）----------------
/// 實作結構：
///   行為函子 `B : OpenSys → (InputStream → OutputStream)`：
///     - `behavior` 沿狀態軌道計算輸出序列；
///     - `behavior_identity_residual` / `behavior_series_residual` / `behavior_parallel_residual`
///       驗證 `B` 為單範疇函子（保單位、保串聯、保並聯張量）；
///     - `behavior_conjugacy_residual` & `behavior_general_conjugacy_residual` 統一透過
///       `opensys_conjugate` 驗證任意可逆座標變換不變性（明確拒絕奇異變換，絕不依賴 `1/0 = Inf`）；
///     - **範疇4 橋接** `behavior_sheaf_glue_residual`：驗證 `OpenSys` 輸出軌跡構成
///       時間區間層（`@sheaf.behaviour_compatible` / `@sheaf.behaviour_glue` 精確重構全軌跡）！
///
/// 定理：
///   T5-behav-1 單位系統行為為恆等映射：B(id)(u) = u。
///   T5-behav-2 串聯函子性：B(s₂ ∘ s₁)(x₁⊕x₂, u) = B(s₂)(x₂, B(s₁)(x₁, u))。
///   T5-behav-3 座標共軛不變性：B(P·s·P⁻¹)(P·x₀, u) = B(s)(x₀, u)（含一般可逆矩陣 P）。
///   T5-behav-4 並聯單範疇函子性：B(s₁ ⊗ s₂)(u₁⊕u₂) = B(s₁)(u₁) ⊕ B(s₂)(u₂)。
///   T5-behav-5 範疇4↔5 時間區間層黏合：分段軌跡在交點相容且 `@sheaf.behaviour_glue` 唯一重構全軌跡。

///|
/// 沿輸入序列 us 演化系統 s（自初態 x0），回傳 (輸出流, 末態 x_T)。
fn behavior_with_final(
  s : OpenSys,
  x0 : Array[Double],
  us : Array[Array[Double]],
) -> (Array[Array[Double]], Array[Double]) {
  guard x0.length() == s.ns else { abort("behavior: x0 length != s.ns") }
  let mut x = [ for v in x0 => v ]
  let ys : Array[Array[Double]] = []
  for u in us {
    guard u.length() == s.ni else { abort("behavior: u length != s.ni") }
    let du = mat_vec_flat(s.d, s.no, s.ni, u)
    let y = if s.ns > 0 {
      mat_add_flat(mat_vec_flat(s.c, s.no, s.ns, x), du)
    } else {
      du
    }
    ys.push(y)
    if s.ns > 0 {
      x = mat_add_flat(
        mat_vec_flat(s.a, s.ns, s.ns, x),
        mat_vec_flat(s.b, s.ns, s.ni, u),
      )
    }
  }
  (ys, x)
}

///|
/// 計算系統 s 自初態 x0 沿輸入流 us 之輸出流 B(s)(x0, us)。
pub fn behavior(
  s : OpenSys,
  x0 : Array[Double],
  us : Array[Array[Double]],
) -> Array[Array[Double]] {
  let (ys, _) = behavior_with_final(s, x0, us)
  ys
}

///|
/// 行為複合 B(s₂)(x2, B(s₁)(x1, us))。
pub fn behavior_compose(
  s1 : OpenSys,
  s2 : OpenSys,
  x1 : Array[Double],
  x2 : Array[Double],
  us : Array[Array[Double]],
) -> Array[Array[Double]] {
  behavior(s2, x2, behavior(s1, x1, us))
}

///|
/// 兩組向量的最大逐元素差（輸出序列、容器值共用；委派 `vec_max_diff`）。
pub fn stream_max_diff(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Double {
  guard a.length() == b.length() else {
    abort("stream_max_diff: length mismatch")
  }
  let mut d = 0.0
  for t in 0..<a.length() {
    d = @markov.max_err(d, vec_max_diff(a[t], b[t]))
  }
  d
}

///|
/// T5-behav-1 單位行為殘差：‖B(id_n)([], us) − us‖。
pub fn behavior_identity_residual(
  n : Int32,
  us : Array[Array[Double]],
) -> Double {
  stream_max_diff(behavior(opensys_identity(n), [], us), us)
}

///|
/// T5-behav-2 串聯函子性殘差：‖B(s₂∘s₁)(x1⊕x2, us) − B(s₂)(x2, B(s₁)(x1, us))‖。
pub fn behavior_series_residual(
  s1 : OpenSys,
  s2 : OpenSys,
  x1 : Array[Double],
  x2 : Array[Double],
  us : Array[Array[Double]],
) -> Double {
  let comp = opensys_series(s1, s2)
  let x12 = [ for v in x1 => v ]
  for v in x2 {
    x12.push(v)
  }
  let lhs = behavior(comp, x12, us)
  let rhs = behavior_compose(s1, s2, x1, x2, us)
  stream_max_diff(lhs, rhs)
}

///|
/// T5-behav-3 一般可逆矩陣共軛不變殘差：‖B(P·s·P⁻¹)(P·x0, us) − B(s)(x0, us)‖。
pub fn behavior_general_conjugacy_residual(
  s : OpenSys,
  p : Array[Double],
  x0 : Array[Double],
  us : Array[Array[Double]],
) -> Double {
  guard s.ns >= 1 && x0.length() == s.ns && p.length() == s.ns * s.ns else {
    abort("behavior_general_conjugacy_residual: shape mismatch")
  }
  let sc = opensys_conjugate(s, p)
  let px0 = mat_vec_flat(p, s.ns, s.ns, x0)
  stream_max_diff(behavior(s, x0, us), behavior(sc, px0, us))
}

///|
/// T5-behav-3 對角縮放共軛不變殘差（統一委派 `behavior_general_conjugacy_residual`，
/// 明確檢驗每個對角元非零，避免奇異縮放產生靜默 NaN/Inf）。
pub fn behavior_conjugacy_residual(
  s : OpenSys,
  sv : Array[Double],
  us : Array[Array[Double]],
) -> Double {
  guard s.ns >= 1 && sv.length() == s.ns else {
    abort("behavior_conjugacy_residual: sv length != s.ns")
  }
  for v in sv {
    if v.is_nan() || v.abs() <= 1.0e-12 {
      return 1.0e300
    }
  }
  let p = [
    for t in 0..<(s.ns * s.ns) => {
      if t / s.ns == t % s.ns {
        sv[t / s.ns]
      } else {
        0.0
      }
    }
  ]
  let x0 = Array::make(s.ns, 1.0)
  behavior_general_conjugacy_residual(s, p, x0, us)
}

///|
/// T5-behav-4 並聯單範疇函子性殘差：‖B(s₁⊗s₂)(x1⊕x2, u1⊕u2) − (B(s₁)(x1,u1) ⊕ B(s₂)(x2,u2))‖。
pub fn behavior_parallel_residual(
  s1 : OpenSys,
  s2 : OpenSys,
  x1 : Array[Double],
  x2 : Array[Double],
  u1 : Array[Array[Double]],
  u2 : Array[Array[Double]],
) -> Double {
  guard u1.length() == u2.length() else {
    abort("behavior_parallel_residual: stream length mismatch")
  }
  let par = opensys_parallel(s1, s2)
  let x12 = [ for v in x1 => v ]
  for v in x2 {
    x12.push(v)
  }
  let u12 = [
    for t in 0..<u1.length() => {
      let row = [ for v in u1[t] => v ]
      for v in u2[t] {
        row.push(v)
      }
      row
    }
  ]
  let lhs = behavior(par, x12, u12)
  let y1 = behavior(s1, x1, u1)
  let y2 = behavior(s2, x2, u2)
  let rhs = [
    for t in 0..<u1.length() => {
      let row = [ for v in y1[t] => v ]
      for v in y2[t] {
        row.push(v)
      }
      row
    }
  ]
  stream_max_diff(lhs, rhs)
}

///|
/// T5-behav-5 範疇4↔5 橋接（多通道時間區間層黏合）：
/// 對 4 步輸入流（區間 [0,3] = [0,1] ∪ [1,3]，交點 t=1），
/// 將系統自 x0 跑 [0,1] 與自中間態 x_1 續跑 [1,3] 之**全部輸出通道** `ch ∈ 0..<s.no`
/// 送入範疇4 `@sheaf.behaviour_glue`，驗證交點相容且唯一黏合等於全程 `behavior`。
pub fn behavior_sheaf_glue_residual(
  s : OpenSys,
  x0 : Array[Double],
  us : Array[Array[Double]],
) -> Double {
  guard us.length() == 4 else {
    abort("behavior_sheaf_glue_residual: requires 4-step stream [0..3]")
  }
  let full = behavior(s, x0, us)
  // 左區間 [0, 1]：自 x0 獨立跑兩步；右區間 [1, 3]：自步 0 末態 x1 獨立續跑三步
  let y_left = behavior(s, x0, [us[0], us[1]])
  let (_, x1) = behavior_with_final(s, x0, [us[0]])
  let y_right = behavior(s, x1, [us[1], us[2], us[3]])
  let mut mx = 0.0
  for ch in 0..<s.no {
    let full_ch = [ for t in 0..<4 => full[t][ch] ]
    let left_sec = [y_left[0][ch], y_left[1][ch], 0.0, 0.0]
    let right_sec = [0.0, y_right[0][ch], y_right[1][ch], y_right[2][ch]]
    if !@sheaf.behaviour_compatible(left_sec, right_sec) {
      return 1.0
    }
    let (glued, ok) = @sheaf.behaviour_glue(left_sec, right_sec, 4)
    if !ok {
      return 1.0
    }
    mx = @markov.max_err(mx, vec_max_diff(glued, full_ch))
  }
  mx
}
