///|
/// 範疇3 接口：`VarFree` ↔ `Envelope`，佈局 `Dense(x, y)`，
/// 載荷為 mu(1×x) ⧺ o(x×y) 的共享緩衝。

///|
/// 黏合（入向，零拷貝）。
pub fn iface_glue(env : @edsl_low.Envelope) -> VarFree {
  let (x, y, buf, off) = env.dense()
  {
    x,
    y,
    mu: @markov.Kernel::view(rows=1, cols=x, off~, buf),
    o: @markov.Kernel::view(rows=x, cols=y, off=off + x, buf),
  }
}

///|
/// 黏合（出向，零拷貝）：共享打包緩衝。
pub fn iface_release(v : VarFree) -> @edsl_low.Envelope {
  @edsl_low.Envelope(
    v.mu.buf,
    layout=Dense(v.x, v.y),
    port=In(Fep),
    off=v.mu.off,
  )
}
