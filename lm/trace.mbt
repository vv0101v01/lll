///|
/// ================================================================
/// 憑證鏈 `trace_verify`（T-lkri-5 生產接線；第六部份）
/// ---------------------------------------------------------------
/// 每筆 `(step, kind, payload, prev, hash)`；hash 為 **64-bit 金鑰化
/// 混合**（splitmix 風格 finalizer），取代舊口徑 `%9973` 弱雜湊
/// （1/9973 碰撞、只夠防誤改）：碰撞量級 2^-64，且**金鑰由 runtime
/// 持有**（`ThinkCfg.trace_key`，生產以外部金鑰覆寫）——無金鑰者
/// 無法產出可驗證鏈（防偽造；金鑰洩漏即失效，誠實邊界）。
/// `trace_verify` 驗三件事：
///   (1) 雜湊完整；(2) `prev` 連結（鏈不斷、不可重排）；
///   (3) 閘規則：受閘動作（kind 2）必須緊接核准（kind 3）。
/// ================================================================

///|
/// 鏈記錄，也是待驗證的憑證：欄位可由外部任意填寫，是否可信一律由
/// `trace_verify` 裁決（因此刻意保持 `pub(all)`）。
pub(all) struct TraceRec {
  step : Int32
  kind : Int32 // 1=plain、2=受閘動作、3=核准
  payload : Int32
  prev : UInt64
  hash : UInt64
}

///|
/// Int32 → UInt64（非負直轉；負值以符號位分離——|payload| < 2^31 契約）。
fn trace_u(x : Int32) -> UInt64 {
  if x >= 0 {
    x.to_uint64()
  } else {
    (0 - x).to_uint64() ^ 9223372036854775808UL
  }
}

///|
/// 64-bit 金鑰化雜湊：字段混入後過兩輪 avalanche finalizer。
pub fn trace_hash(
  key : UInt64,
  step : Int32,
  kind : Int32,
  payload : Int32,
  prev : UInt64,
) -> UInt64 {
  let mut h = key ^
    (trace_u(step) * 11400714819323198485UL) ^
    (trace_u(kind) * 14029467366897019727UL) ^
    (trace_u(payload) * 1609587929392839161UL) ^
    (prev * 18397679294719823053UL)
  h = h ^ (h >> 30)
  h = h * 13787848793156543929UL
  h = h ^ (h >> 27)
  h = h * 10723151780598845931UL
  h = h ^ (h >> 31)
  h
}

///|
/// 附加一筆（prev = 鏡尾 hash；空鏈 genesis prev = 0）。
pub fn trace_append(
  recs : Array[TraceRec],
  key : UInt64,
  step : Int32,
  kind : Int32,
  payload : Int32,
) -> Unit {
  let prev = if recs.length() > 0 { recs[recs.length() - 1].hash } else { 0UL }
  let h = trace_hash(key, step, kind, payload, prev)
  recs.push(TraceRec::{ step, kind, payload, prev, hash: h, })
}

///|
/// 驗鏈：雜湊完整、`prev` 連結、閘規則（kind 2 緊接 kind 3）。
pub fn trace_verify(recs : Array[TraceRec], key : UInt64) -> Bool {
  for i in 0..<recs.length() {
    let r = recs[i]
    if trace_hash(key, r.step, r.kind, r.payload, r.prev) != r.hash {
      return false
    }
    if i == 0 {
      if r.prev != 0UL {
        return false
      }
    } else if r.prev != recs[i - 1].hash {
      return false
    }
    if r.kind == 2 {
      if i == 0 || recs[i - 1].kind != 3 {
        return false
      }
    }
  }
  true
}
