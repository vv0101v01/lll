// 診斷：重現 world.gen_world 的 RNG 流，檢查各階段統計量

///|
fn rng_new2(seed : Int32) -> UInt64 {
  seed.to_uint64() * 2862933555777941757UL + 3037000493UL + 42UL
}

///|
fn rng_step(s : UInt64) -> (UInt64, Double) {
  let ns = s * 6364136223846793005UL + 1442695040888963407UL
  let hi = (ns >> 11).to_double()
  (ns, hi / 9007199254740992.0)
}

///|
fn main {
  let lo : Array[Double] = [0.05, 0.08, 0.04, 0.10, 0.06, 0.07, 0.05, 0.09]
  let hi : Array[Double] = [0.85, 0.55, 0.90, 0.70, 0.78, 0.82, 0.75, 0.88]
  let tt = 460
  let bb = 64
  let n = tt * bb
  let samp = Array::make(n * 8, 0)
  let reg = Array::make(n, 0)
  let mut s = rng_new2(20241215)
  let (s1, u0) = rng_step(s)
  s = s1
  let mut r = if u0 < 0.5 { 0 } else { 1 }
  for t in 0..<tt {
    let (s2, u1) = rng_step(s)
    s = s2
    if u1 < 0.06 {
      r = 1 - r
    }
    for k in 0..<bb {
      let i = t * bb + k
      reg[i] = r
      for j in 0..<8 {
        let (s3, u2) = rng_step(s)
        s = s3
        let p = if r == 1 { hi[j] } else { lo[j] }
        samp[i * 8 + j] = if u2 < p { 1 } else { 0 }
      }
    }
  }
  for t in 40..<100 {
    for k in 0..<bb {
      let i = t * bb + k
      let (s3, u2) = rng_step(s)
      s = s3
      let p = if reg[i] == 1 { 0.30 } else { lo[1] }
      samp[i * 8 + 1] = if u2 < p { 1 } else { 0 }
    }
  }
  for i in (140 * bb)..<(215 * bb) {
    samp[i * 8 + 2] = samp[i * 8 + 0]
  }
  for i in (255 * bb)..<(310 * bb) {
    samp[i * 8 + 3] = 1 - samp[i * 8 + 1]
  }
  for i in (355 * bb)..<(415 * bb) {
    samp[i * 8 + 6] = samp[i * 8 + 5]
  }
  // 各階段統計：P(S0=S2)、P(S1)、P(S3=1-S1)
  let phases : Array[(Int32, Int32)] = [
    (10, 40),
    (45, 100),
    (145, 215),
    (220, 250),
    (260, 305),
    (315, 350),
    (360, 410),
    (420, 455),
  ]
  for ph in phases {
    let a = ph.0 * bb
    let b = ph.1 * bb
    let mut eq02 = 0
    let mut eq13 = 0
    let mut s1 = 0
    let mut eq56 = 0
    let mut cnt = 0
    for i in a..<b {
      cnt = cnt + 1
      if samp[i * 8 + 2] == samp[i * 8 + 0] {
        eq02 = eq02 + 1
      }
      if samp[i * 8 + 3] == 1 - samp[i * 8 + 1] {
        eq13 = eq13 + 1
      }
      if samp[i * 8 + 1] == 1 {
        s1 = s1 + 1
      }
      if samp[i * 8 + 6] == samp[i * 8 + 5] {
        eq56 = eq56 + 1
      }
    }
    println(
      "phase [\{ph.0},\{ph.1}) eq02=\{eq02.to_double() / cnt.to_double()} P(S1)=\{s1.to_double() / cnt.to_double()} eq13anti=\{eq13.to_double() / cnt.to_double()} eq56=\{eq56.to_double() / cnt.to_double()}",
    )
  }
}
