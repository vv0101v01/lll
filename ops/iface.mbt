///|
/// 範疇5 接口：`TypedOp` ↔ `Envelope`，佈局 `Dense(inn, out)`，
/// 載荷為 `op.m`（out×inn）的共享緩衝（或步長視圖）。
/// 至此五範疇皆有 `iface_glue` / `iface_release`，
/// 可在中立載荷 `Envelope` 上互相黏合（零拷貝契約 T-zc-5）。

///|
/// 黏合（入向，零拷貝）：`Dense(inn, out)` ↦ `TypedOp { inn, out, m: out×inn }`。
pub fn iface_glue(env : @edsl_low.Envelope) -> TypedOp {
  let (inn, out, buf, off) = env.dense()
  TypedOp::of_matrix(@markov.Kernel::view(rows=out, cols=inn, off~, buf))
}

///|
/// 黏合（出向，零拷貝）：連續佈局共享 `op.m` 的緩衝；步長視圖複製成緊湊列主序。
pub fn iface_release(op : TypedOp) -> @edsl_low.Envelope {
  @edsl_low.Envelope::of_kernel(
    op.m,
    port=@edsl_low.In(@markov.Ops),
    layout=@edsl_low.Dense(op.inn, op.out),
  )
}

///|
/// T-zc-5 橋接殘差：release → glue 後形狀、矩陣逐格一致（端口由 `In(Ops)` 釘住，0 ⇔ 零拷貝契約成立）。
pub fn iface_roundtrip_residual(op : TypedOp) -> Double {
  let back = iface_glue(iface_release(op))
  if back.inn != op.inn || back.out != op.out {
    return 1.0
  }
  @markov.max_diff(back.m, op.m)
}
