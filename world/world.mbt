///|
/// 模型世界（Model World）：8 感測器的雙 regime 生成環境。
/// - 隱藏 regime R ∈ {0,1} 每 tick 以 P_SWITCH 翻轉（0.02：緩慢切換，使參數可收斂）；
/// - 感測器 S_k ∈ {0,1}：P(S_k=1 | R=1) = hi_k、P(S_k=1 | R=0) = lo_k；
/// - 前 300 tick 只有感測器 0..3 上線（n=4），t=300 起變數空間膨脹為 n=8；
/// - 注入四類故障：F1 漂移（感測器 1 的 hi 由 0.55 降至 0.30）、
///   F2 複製（S2 := S0）、F3 反複製（S3 := 1−S1）、F4 複製（S6 := S5）。

///|
const T_TICKS : Int32 = 460

///|
const B_SAMPLES : Int32 = 64

///|
const WIN_TICKS : Int32 = 6

///|
const T_GROW : Int32 = 300

///|
const P_SWITCH : Double = 0.02

///|
struct Rng {
  mut s : UInt64
}

///|
fn rng_new(seed : Int32) -> Rng {
  Rng::{ s: seed.to_uint64() * 2862933555777941757UL + 3037000493UL + 42UL, }
}

///|
fn rng_u01(r : Rng) -> Double {
  r.s = r.s * 6364136223846793005UL + 1442695040888963407UL
  let hi = (r.s >> 11).to_double()
  hi / 9007199254740992.0
}

///|
fn lo_vec() -> Array[Double] {
  [0.05, 0.08, 0.04, 0.10, 0.06, 0.07, 0.05, 0.09]
}

///|
fn hi_vec() -> Array[Double] {
  [0.85, 0.55, 0.90, 0.70, 0.78, 0.82, 0.75, 0.88]
}

///|
/// 生成世界資料：samp[t*B*8 + s*8 + k]（tick t 第 s 個樣本之感測器 k），
/// reg[t*B + s]（隱藏 regime）。
fn gen_world(seed : Int32) -> (Array[Int32], Array[Int32]) {
  let rng = rng_new(seed)
  let lo = lo_vec()
  let hi = hi_vec()
  let n = T_TICKS * B_SAMPLES
  let samp = Array::make(n * 8, 0)
  let reg = Array::make(n, 0)
  let mut r = if rng_u01(rng) < 0.5 { 0 } else { 1 }
  // regime 每 tick（B_SAMPLES 個樣本）翻轉一次
  for t in 0..<T_TICKS {
    if rng_u01(rng) < P_SWITCH {
      r = 1 - r
    }
    for s in 0..<B_SAMPLES {
      let i = t * B_SAMPLES + s
      reg[i] = r
      for k in 0..<8 {
        let p = if r == 1 { hi[k] } else { lo[k] }
        samp[i * 8 + k] = if rng_u01(rng) < p { 1 } else { 0 }
      }
    }
  }
  // F1 漂移：tick [40,100) 感測器 1 的 hi 降至 0.30
  for t in 40..<100 {
    for s in 0..<B_SAMPLES {
      let i = t * B_SAMPLES + s
      let p = if reg[i] == 1 { 0.30 } else { lo[1] }
      samp[i * 8 + 1] = if rng_u01(rng) < p { 1 } else { 0 }
    }
  }
  // F2 複製：tick [140,215) S2 := S0
  for i in (140 * B_SAMPLES)..<(215 * B_SAMPLES) {
    samp[i * 8 + 2] = samp[i * 8 + 0]
  }
  // F3 反複製：tick [255,310) S3 := 1 − S1
  for i in (255 * B_SAMPLES)..<(310 * B_SAMPLES) {
    samp[i * 8 + 3] = 1 - samp[i * 8 + 1]
  }
  // F4 複製：tick [355,415) S6 := S5
  for i in (355 * B_SAMPLES)..<(415 * B_SAMPLES) {
    samp[i * 8 + 6] = samp[i * 8 + 5]
  }
  (samp, reg)
}
