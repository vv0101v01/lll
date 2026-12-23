///|
/// 範疇4 接口：截面視圖 (`ZView`, 遮罩) ↔ `Envelope`，佈局 `Dense(mask, len)`。

///|
/// 黏合（入向，零拷貝）：回傳共享 (base, off, len) 視圖與其遮罩。
pub fn iface_glue(env : @edsl_low.Envelope) -> (@edsl_low.ZView, Int32) {
  let (mask, len, buf, off) = env.dense()
  (@edsl_low.ZView(buf, off~, len~), mask)
}

///|
/// 黏合（出向，零拷貝）：共享 base 與 off。
pub fn iface_release(sec : @edsl_low.ZView, mask : Int32) -> @edsl_low.Envelope {
  @edsl_low.Envelope(
    sec.buf,
    layout=Dense(mask, sec.len),
    port=In(Sheaf),
    off=sec.off,
  )
}
