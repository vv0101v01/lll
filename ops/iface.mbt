///|
/// ---------------- 範疇5 接口（ops@cat5） ----------------
/// 接口 = 預留作握手與黏合之函式：TypedOp 往返、
/// eDSL 高階 12 種轉發、核心函式轉發、
/// 產生器：最大互模擬等價類、共軛與等變結構。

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
/// 黏合（入向，零拷貝）：Envelope → TypedOp；marks = [inn, out]，m 為共享
/// 緩衝視圖（mk_view，off 起算，out×inn 行主序）。
pub fn iface_glue(env : @markov.Envelope) -> TypedOp {
  let env = @markov.envelope_compact(env)
  if env.marks.length() != 2 {
    abort("ops.iface_glue: need marks [inn, out]")
  }
  let inn = env.marks[0]
  let out = env.marks[1]
  if inn < 1 || out < 1 || env.off + out * inn > env.values.length() {
    abort("ops.iface_glue: shape mismatch")
  }
  mk_op_view(inn, out, @markov.mk_view(out, inn, env.values, env.off))
}

///|
/// 黏合（出向）：TypedOp → Envelope。連續佈局共享 m.buf（零拷貝，off 隨視圖）；
/// 步長視圖複製為緊湊載荷。
pub fn iface_release(f : TypedOp) -> @markov.Envelope {
  let (values, off) = if @markov.is_contiguous(f.m) {
    (f.m.buf, f.m.off)
  } else {
    (@markov.contiguous_buf(f.m), 0)
  }
  @markov.Envelope::{ tag: "ops@cat5", values, marks: [f.inn, f.out], off, }
}

///|
/// 共軛與等變結構之產生結果：A′ = S A S⁻¹（S 對角）與尺度見證。
pub(all) struct ConjEquiv {
  conj : Array[Double] // A′ = S A S⁻¹（行主序 n×n）
  scale : Array[Double] // 對角尺度 s_i（非零）
}

///|
/// ===== 產生器：共軛與等變結構產生器 =====
/// 給定 A 與非零對角尺度 s，產生共軛 A′ = S A S⁻¹ 與等變結構 S；
/// S∘A = A′∘S 為交換方塊（等變映射見證）。
pub fn gen_conjugacy_equivariant(
  a : Array[Double],
  s : Array[Double],
  n : Int32,
) -> ConjEquiv {
  if n < 1 || a.length() != n * n || s.length() != n {
    abort("gen_conjugacy_equivariant: shape mismatch")
  }
  for i in 0..<n {
    if s[i] == 0.0 {
      abort("gen_conjugacy_equivariant: zero scale")
    }
  }
  let conj = Array::makei(n * n, fn(t) {
    let i = t / n
    let j = t % n
    s[i] * a[i * n + j] / s[j]
  })
  ConjEquiv::{ conj, scale: Array::makei(n, fn(i) { s[i] }), }
}
