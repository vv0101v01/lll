///|
/// 範疇5 接口：`TypedOp` ↔ `Envelope`，佈局 `Dense(inn, out)`。

///|
/// 黏合（入向，零拷貝）：共享緩衝視圖。
pub fn iface_glue(env : @edsl_low.Envelope) -> TypedOp {
  let (inn, out, buf, off) = env.dense()
  TypedOp::of_matrix(@markov.Kernel::view(rows=out, cols=inn, off~, buf))
}

///|
/// 黏合（出向）：連續佈局零拷貝共享緩衝。
pub fn iface_release(f : TypedOp) -> @edsl_low.Envelope {
  @edsl_low.Envelope::of_kernel(f.m, port=In(Ops), layout=Dense(f.inn, f.out))
}
