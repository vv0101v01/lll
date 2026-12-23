///|
/// ---------------- 範疇5 接口（ops@cat5）----------------
/// 接口 = 跨範疇管線握手與零拷貝黏合（`Envelope ↔ TypedOp`）＋ 共軛與等變產生器。
/// 與 `odsys.mbt::opensys_conjugate` 統一尺度非奇異校驗（禁浮點 `== 0.0`）。

///|
/// 接口識別（握手用）。
pub fn iface_id() -> String {
  "ops@cat5"
}

///|
/// 握手：接受五接口與外部端口。
pub fn iface_handshake(peer : String) -> Bool {
  @markov.iface_handshake(peer)
}

///|
/// 黏合（入向，零拷貝）：Envelope → TypedOp；marks = [inn, out]，共享緩衝視圖。
pub fn iface_glue(env : @markov.Envelope) -> TypedOp {
  let env = @markov.envelope_compact(env)
  guard env.marks.length() == 2 else {
    abort("ops.iface_glue: need marks [inn, out]")
  }
  let inn = env.marks[0]
  let out = env.marks[1]
  guard inn >= 1 && out >= 1 && env.off + out * inn <= env.values.length() else {
    abort("ops.iface_glue: shape mismatch")
  }
  mk_op_view(inn, out, @markov.mk_view(out, inn, env.values, env.off))
}

///|
/// 黏合（出向）：TypedOp → Envelope（連續佈局零拷貝共享緩衝）。
pub fn iface_release(f : TypedOp) -> @markov.Envelope {
  let (values, off) = if @markov.is_contiguous(f.m) {
    (f.m.buf, f.m.off)
  } else {
    (@markov.contiguous_buf(f.m), 0)
  }
  @markov.Envelope::{ tag: "ops@cat5", values, marks: [f.inn, f.out], off, }
}

///|
/// 共軛與等變結構之產生結果：A′ = S·A·S⁻¹（S 對角可逆）與尺度見證。
pub(all) struct ConjEquiv {
  conj : Array[Double] // A′ = S·A·S⁻¹（列主序 n×n）
  scale : Array[Double] // 非零對角尺度 s_i
}

///|
/// 共軛與等變結構產生器（O(n²) 直接對角相似變換並嚴格檢驗非奇異性）：
/// 產生 A′ = S·A·S⁻¹（`A'[i, j] = s_i · A[i, j] / s_j`），
/// 滿足交換方塊 `S·A = A′·S`（`intertwiner_residual(S, A, A′, n) == 0`）。
pub fn gen_conjugacy_equivariant(
  a : Array[Double],
  s : Array[Double],
  n : Int32,
) -> ConjEquiv {
  guard n >= 1 && a.length() == n * n && s.length() == n else {
    abort("gen_conjugacy_equivariant: shape mismatch")
  }
  for i in 0..<n {
    guard !s[i].is_nan() && s[i].abs() > 1.0e-12 else {
      abort("gen_conjugacy_equivariant: zero or singular scale")
    }
  }
  let conj = [ for t in 0..<(n * n) => s[t / n] * a[t] / s[t % n] ]
  ConjEquiv::{ conj, scale: [ for v in s => v ], }
}
