///|
/// ================================================================
/// SHA-256（FIPS 180-4）：BPE merges 指紋（P2「merges sha256 核對」）。
/// 輸入位元組 0–255；回傳 64 字元小寫十六進位。
/// ================================================================

///|
/// 右旋轉（UInt32）。
fn sha256_rotr(x : UInt32, n : Int32) -> UInt32 {
  (x >> n) | (x << (32 - n))
}

///|
/// 常數表 K（64 條）。
fn sha256_k() -> Array[UInt32] {
  [
    0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U,
    0x923f82a4U, 0xab1c5ed5U, 0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U,
    0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U, 0xe49b69c1U, 0xefbe4786U,
    0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
    0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U, 0xc6e00bf3U, 0xd5a79147U,
    0x06ca6351U, 0x14292967U, 0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U,
    0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U, 0xa2bfe8a1U, 0xa81a664bU,
    0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
    0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU,
    0x5b9cca4fU, 0x682e6ff3U, 0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U,
    0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U,
  ]
}

///|
/// 初始雜湊值 H。
fn sha256_h0() -> Array[UInt32] {
  [
    0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU, 0x510e527fU, 0x9b05688cU,
    0x1f83d9abU, 0x5be0cd19U,
  ]
}

///|
/// SHA-256 摘要（回傳 32 位元組 0–255）。
fn sha256_digest(data : Array[Int32]) -> Array[Int32] {
  // padding：0x80、補 0 至 len≡56 (mod 64)、64-bit 大端位長度
  let n = data.length()
  let msg : Array[Int32] = []
  for b in data {
    msg.push(b & 0xFF)
  }
  msg.push(0x80)
  while msg.length() % 64 != 56 {
    msg.push(0)
  }
  let bit_len = n.to_int64() * 8L
  for shift in [56, 48, 40, 32, 24, 16, 8, 0] {
    msg.push(((bit_len >> shift) & 0xFFL).to_int())
  }
  let k = sha256_k()
  let h = sha256_h0()
  let mut off = 0
  while off < msg.length() {
    // w[0..15] 大端 32 位
    let w : Array[UInt32] = Array::make(64, 0U)
    for j in 0..<16 {
      let p = off + j * 4
      w[j] = (msg[p].reinterpret_as_uint() << 24) |
        (msg[p + 1].reinterpret_as_uint() << 16) |
        (msg[p + 2].reinterpret_as_uint() << 8) |
        msg[p + 3].reinterpret_as_uint()
    }
    for j in 16..<64 {
      let s0 = sha256_rotr(w[j - 15], 7) ^
        sha256_rotr(w[j - 15], 18) ^
        (w[j - 15] >> 3)
      let s1 = sha256_rotr(w[j - 2], 17) ^
        sha256_rotr(w[j - 2], 19) ^
        (w[j - 2] >> 10)
      w[j] = w[j - 16] + s0 + w[j - 7] + s1
    }
    let mut a = h[0]
    let mut b = h[1]
    let mut c = h[2]
    let mut d = h[3]
    let mut e = h[4]
    let mut f = h[5]
    let mut g = h[6]
    let mut hh = h[7]
    for j in 0..<64 {
      let s1 = sha256_rotr(e, 6) ^ sha256_rotr(e, 11) ^ sha256_rotr(e, 25)
      let ch = (e & f) ^ ((0xFFFFFFFFU ^ e) & g)
      let t1 = hh + s1 + ch + k[j] + w[j]
      let s0 = sha256_rotr(a, 2) ^ sha256_rotr(a, 13) ^ sha256_rotr(a, 22)
      let maj = (a & b) ^ (a & c) ^ (b & c)
      let t2 = s0 + maj
      hh = g
      g = f
      f = e
      e = d + t1
      d = c
      c = b
      b = a
      a = t1 + t2
    }
    h[0] = h[0] + a
    h[1] = h[1] + b
    h[2] = h[2] + c
    h[3] = h[3] + d
    h[4] = h[4] + e
    h[5] = h[5] + f
    h[6] = h[6] + g
    h[7] = h[7] + hh
    off = off + 64
  }
  let out : Array[Int32] = []
  for x in h {
    out.push(((x >> 24) & 0xFFU).reinterpret_as_int())
    out.push(((x >> 16) & 0xFFU).reinterpret_as_int())
    out.push(((x >> 8) & 0xFFU).reinterpret_as_int())
    out.push((x & 0xFFU).reinterpret_as_int())
  }
  out
}

///|
/// SHA-256 十六進位摘要（小寫 64 字元）。
pub fn sha256_hex(data : Array[Int32]) -> String {
  let d = sha256_digest(data)
  let sb = StringBuilder()
  for b in d {
    let hi = b >> 4
    let lo = b & 0xF
    sb.write_char(
      if hi < 10 {
        Int32::unsafe_to_char(hi + 48)
      } else {
        Int32::unsafe_to_char(hi + 87)
      },
    )
    sb.write_char(
      if lo < 10 {
        Int32::unsafe_to_char(lo + 48)
      } else {
        Int32::unsafe_to_char(lo + 87)
      },
    )
  }
  sb.to_string()
}

///|
/// u32 小端位元組（指紋序列化）。
fn fp_u32le(out : Array[Int32], x : UInt32) -> Unit {
  out.push((x & 0xFFU).reinterpret_as_int())
  out.push(((x >> 8) & 0xFFU).reinterpret_as_int())
  out.push(((x >> 16) & 0xFFU).reinterpret_as_int())
  out.push(((x >> 24) & 0xFFU).reinterpret_as_int())
}

///|
/// BPE merges 指紋（P2「train-only 16k BPE 決定性重訓 ＋ merges sha256 核對」）：
/// `sha256("BPEMRG1" ‖ u32le n ‖ n×(u32le a, u32le b) ‖ u32le score（Int32 頻次位元模式） ‖ u32le nspec ‖ 每 special: u32le len ‖ utf8)`。
/// 佈局與分數任一變動 → 指紋變動。
pub fn bpe_merges_fingerprint(b : BpeModel) -> String {
  let out : Array[Int32] = []
  for c in "BPEMRG1" {
    out.push(c.to_int())
  }
  fp_u32le(out, b.merges.length().reinterpret_as_uint())
  for i in 0..<b.merges.length() {
    fp_u32le(out, b.merges[i].0.reinterpret_as_uint())
    fp_u32le(out, b.merges[i].1.reinterpret_as_uint())
  }
  for i in 0..<b.scores.length() {
    fp_u32le(out, b.scores[i].reinterpret_as_uint())
  }
  fp_u32le(out, b.specials.length().reinterpret_as_uint())
  for i in 0..<b.specials.length() {
    let bs = @utf8.encode(b.specials[i])
    fp_u32le(out, bs.length().reinterpret_as_uint())
    for j in 0..<bs.length() {
      out.push(bs[j].to_int())
    }
  }
  sha256_hex(out)
}
