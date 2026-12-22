///|
/// ================================================================
/// T_train×E 呈現量 與 B/C 側流上限（P2/P3；docs/archive/PRETRAIN-lllsd.md:60 口徑）
/// ---------------------------------------------------------------
/// P = T_train × E；側流 B ≤ 0.5×P、C ≤ 0.15×P（整數精確審計，
/// 不走浮點）。E=2 鎖定（§11 P3：按需逐次增次、不預授權 E=4）。
/// ================================================================

///|
/// E=2 鎖定之 T_train（docs/archive/PRETRAIN-lllsd.md 實測口徑）。
pub fn t_train_lock_e2() -> Int64 {
  14273348L
}

///|
/// 呈現量 P = T_train × E。
pub fn train_volume(t_train : Int64, e : Int32) -> Int64 {
  t_train * e.to_int64()
}

///|
/// 側流上限：回傳 `(0.5×P, 0.15×P)`（向下取整）。
pub fn side_stream_caps(p : Int64) -> (Int64, Int64) {
  (p / 2L, p * 15L / 100L)
}

///|
/// 側流稽核：`b ≤ 0.5×P ∧ c ≤ 0.15×P`（整數等價式：`2b ≤ P`、
/// `20c ≤ 3P`，無浮點誤差）。
pub fn side_stream_audit(p : Int64, b : Int64, c : Int64) -> Bool {
  b * 2L <= p && c * 20L <= p * 3L
}

///|
/// E=2 鎖定下的三元組 `(T_train, P, (B_cap, C_cap))`（P2「B/C 上限
/// 實測鎖定」數值源）。
pub fn side_stream_lock_e2() -> (Int64, Int64, (Int64, Int64)) {
  let t = t_train_lock_e2()
  let p = train_volume(t, 2)
  (t, p, side_stream_caps(p))
}
