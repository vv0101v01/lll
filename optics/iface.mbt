///|
/// 範疇2 接口：`MonoOptic` ↔ `Envelope`，佈局 `Dense(s, a)`。

///|
/// 黏合（入向，零拷貝）：get 為共享緩衝視圖。
pub fn iface_glue(env : @markov.Envelope) -> MonoOptic {
  let (rows, cols, buf, off) = env.dense()
  MonoOptic(@markov.Kernel::view(rows~, cols~, off~, buf))
}

///|
/// 黏合（出向）：連續佈局共享 get 的緩衝；步長視圖複製為緊湊載荷。
pub fn iface_release(o : MonoOptic) -> @markov.Envelope {
  @markov.Envelope::of_kernel(
    o.get,
    port=In(Optics),
    layout=Dense(o.s, o.a),
  )
}
