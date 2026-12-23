// 注意力五格的可執行契約（規劃書 §4）＋ KV 環 ＋ 消融（拆走任一格，輸出或寫入須改變）。

///|
fn close_attn(a : Double, b : Double, eps : Double) -> Unit raise {
  assert_true((a - b).abs() <= eps, msg="expected \{a} ≈ \{b} (eps \{eps})")
}

///|
fn identity_w(d : Int32) -> Array[Double] {
  let w : Array[Double] = []
  for i in 0..<d {
    for j in 0..<d {
      w.push(if i == j { 1.0 } else { 0.0 })
    }
  }
  w
}

///|
fn zeros_bias() -> Array[Double] {
  let b : Array[Double] = []
  for _i in 0..<@attn.max_dist {
    b.push(0.0)
  }
  b
}

///|
fn base_cfg(
  window~ : Int32 = 2,
  use_window~ : Bool = true,
  use_segment~ : Bool = true,
  use_put~ : Bool = true,
) -> @attn.AttnCfg {
  AttnCfg(
    heads=2,
    gamma=[1.0, 1.0, 1.0, 1.0],
    window~,
    seg=2,
    eta=0.5,
    tau=1.0e9,
    use_window~,
    use_segment~,
    use_put~,
  )
}

///|
test "A1 格1 查詢／鍵／值：單位投影下 q=k=v=x（並聯頭切片）" {
  let x = [1.0, 2.0, 3.0, 4.0]
  let w = identity_w(4)
  let (q, k, v) = @attn.cell1_qkv(x, w, w, w, 4)
  for j in 0..<4 {
    close_attn(q[j], x[j], 1.0e-12)
    close_attn(k[j], x[j], 1.0e-12)
    close_attn(v[j], x[j], 1.0e-12)
  }
}

///|
test "A2 格2 權重：softmax 和為 1；等分數＝均勻；偏置偏向近位置" {
  let sc = [0.0, 0.0, 0.0]
  let near = [0, 1, 2]
  let w0 = @attn.cell2_weights(sc, near, zeros_bias(), 3)
  for p in 0..<3 {
    close_attn(w0[p], 1.0 / 3.0, 1.0e-12)
  }
  let bias : Array[Double] = []
  for j in 0..<@attn.max_dist {
    bias.push(-0.5 * j.to_double())
  }
  let w1 = @attn.cell2_weights(sc, near, bias, 3)
  let tot = w1[0] + w1[1] + w1[2]
  close_attn(tot, 1.0, 1.0e-12)
  assert_true(
    w1[0] > w1[1] && w1[1] > w1[2],
    msg="距離遞減偏置：近位置權重應最大",
  )
}

///|
test "A3 格3 窗口：min-heap top-K 與排序一致（O(V log K)）" {
  let s = [0.3, -1.2, 2.5, 0.9, -0.4, 1.7, 0.1, 3.3]
  let m = @attn.cell3_window(s, 8, 3)
  assert_true(
    !m[0] && !m[1] && m[2] && !m[3] && !m[4] && m[5] && !m[6] && m[7],
    msg="top-3 應為 idx 2,5,7",
  )
  // K=0 全空；K≥n 全入
  assert_true(
    @attn.cell3_window(s, 8, 0).all(fn(b) { !b }),
    msg="K=0 應全空",
  )
  assert_true(
    @attn.cell3_window(s, 8, 9).all(fn(b) { b }),
    msg="K≥n 應全入",
  )
  // 偽隨機 30 點、K=5：heap 與排序一致
  let r : Array[Double] = []
  let mut seed : Int64 = 12345
  for _i in 0..<30 {
    seed = (seed * 1103515245 + 12345) % 2147483648
    r.push(seed.to_double() / 2147483648.0)
  }
  let mask = @attn.cell3_window(r, 30, 5)
  let cnt = mask.fold(init=0, fn(acc, b) { if b { acc + 1 } else { acc } })
  assert_eq(cnt, 5)
  let sorted = r.copy()
  sorted.sort_by(fn(a, b) { if a > b { -1 } else if a < b { 1 } else { 0 } })
  for i in 0..<30 {
    if mask[i] {
      assert_true(r[i] >= sorted[4], msg="入窗者應不低於第5大")
    }
  }
}

///|
test "A4 格4 段落級：限制到單一段，且為窗口子集" {
  let s = [0.0, 0.1, 0.2, 0.3, 5.0, 5.1, 4.9, 5.2, 0.0, 0.0]
  let all_true = [true, true, true, true, true, true, true, true, true, true]
  let out = @attn.cell4_segment(s, all_true, 10, 4)
  // 段落 1（idx 4..7）分數最高
  for i in 0..<10 {
    assert_true(
      out[i] == (i >= 4 && i <= 7),
      msg="應只留段落 1，idx \{i}",
    )
  }
  // 窗口遮掉段落 1 時改選次高段，且仍是窗口子集
  let win = [true, true, true, true, false, false, false, false, true, true]
  let out2 = @attn.cell4_segment(s, win, 10, 4)
  for i in 0..<10 {
    if out2[i] {
      assert_true(win[i], msg="段落結果須為窗口子集")
    }
  }
  assert_true(
    out2[0] && out2[1] && out2[2] && out2[3],
    msg="次高段應為段落 0",
  )
}

///|
test "A5 格5 反向寫入：只寫被定址位置；能量 eᵀΓe；驗證失敗則棄權" {
  let vals = [[0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
  let alpha = [0.5, 0.0, 0.5]
  let (wrote, e) = @attn.cell5_put(
    vals,
    alpha,
    3,
    [1.0, -1.0],
    [1.0, 1.0],
    2,
    0.1,
    10.0,
  )
  assert_true(wrote, msg="驗證通過應寫入")
  close_attn(e, 2.0, 1.0e-12)
  close_attn(vals[0][0], 0.05, 1.0e-12)
  close_attn(vals[0][1], -0.05, 1.0e-12)
  close_attn(vals[1][0], 0.0, 1.0e-12)
  close_attn(vals[2][1], -0.05, 1.0e-12)
  // 驗證失敗：τ=1 < e=2，不寫
  let vals2 = [[0.0, 0.0], [0.0, 0.0], [0.0, 0.0]]
  let (w2, _) = @attn.cell5_put(
    vals2,
    alpha,
    3,
    [1.0, -1.0],
    [1.0, 1.0],
    2,
    0.1,
    1.0,
  )
  assert_true(!w2, msg="驗證失敗應棄權")
  close_attn(vals2[0][0], 0.0, 1.0e-12)
}

///|
test "KV 環：容量固定，滿了丟最舊位置" {
  let r = @attn.KvRing(3)
  for t in 0..<5 {
    @attn.ring_push(r, t, [0.0], [0.0])
  }
  assert_eq(r.len, 3)
  assert_eq(r.pos[0], 2)
  assert_eq(r.pos[1], 3)
  assert_eq(r.pos[2], 4)
}

///|
test "一步注意力：五格串接；拆走任一格（消融）輸出或寫入須改變" {
  let w = @attn.AttnWeights(
    wq=identity_w(4),
    wk=identity_w(4),
    wv=identity_w(4),
    bias=zeros_bias(),
  )
  // 建 KV 環（推理模式，不寫入）
  let ring = @attn.KvRing(8)
  let xs : Array[Array[Double]] = [
    [1.0, 0.0, 0.0, 0.5],
    [0.0, 1.0, 0.5, 0.0],
    [0.2, 0.3, 0.9, 0.1],
    [1.0, 1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 1.0],
    [0.7, 0.2, 0.1, 0.9],
  ]
  let cfg = base_cfg()
  for t in 0..<5 {
    let _ = @attn.attend_step(cfg, w, ring, xs[t], t, None)
  }
  let target = [0.5, -0.5, 0.25, 0.0]
  // 全開（含寫入）
  let snap : Array[Array[Double]] = []
  for i in 0..<5 {
    snap.push(ring.vals[i].copy())
  }
  let (out_full, wrote_full, e_full) = @attn.attend_step(
    cfg,
    w,
    ring,
    xs[5],
    5,
    Some(target),
  )
  assert_eq(out_full.length(), 4)
  assert_true(wrote_full, msg="全開應寫入")
  assert_true(e_full >= 0.0, msg="能量非負")
  // 當前 token 的 q·k 最大，權重集中於位置 5（輸出即 v₅）：只有位置 5 被寫入
  let mut changed_unaddressed = false
  for i in 0..<5 {
    if ring.vals[i][0] != snap[i][0] {
      changed_unaddressed = true
    }
  }
  assert_true(!changed_unaddressed, msg="未被定址的位置不得被寫入")
  let mut changed_addressed = false
  for j in 0..<4 {
    if ring.vals[5][j] != xs[5][j] {
      changed_addressed = true
    }
  }
  assert_true(
    changed_addressed,
    msg="被定址的位置（當前 token）應被寫入",
  )

  // 消融：拆走格5（put）→ 不寫入、值不變
  let ring_b = @attn.KvRing(8)
  for t in 0..<5 {
    let _ = @attn.attend_step(cfg, w, ring_b, xs[t], t, None)
  }
  let no_put = base_cfg(use_put=false)
  let (_, wrote_np, _) = @attn.attend_step(
    no_put,
    w,
    ring_b,
    xs[5],
    5,
    Some(target),
  )
  assert_true(!wrote_np, msg="拆走格5 不應寫入")

  // 消融：拆走格3（窗口取全部）→ 輸出須與全開不同（窗口 K=2 < n=6）
  let ring_c = @attn.KvRing(8)
  for t in 0..<5 {
    let _ = @attn.attend_step(cfg, w, ring_c, xs[t], t, None)
  }
  let no_win = base_cfg(use_window=false, use_segment=false, use_put=false)
  let (out_nw, _, _) = @attn.attend_step(no_win, w, ring_c, xs[5], 5, None)
  let (out_w, _, _) = @attn.attend_step(
    base_cfg(use_put=false),
    w,
    ring_c,
    xs[5],
    5,
    None,
  )
  let mut diff = false
  for j in 0..<4 {
    if (out_nw[j] - out_w[j]).abs() > 1.0e-9 {
      diff = true
    }
  }
  assert_true(diff, msg="拆走格3/4 應改變輸出")
}

///|
test "邊界：K=0（窗口全空）不崩潰，輸出為零、不寫入" {
  let w = @attn.AttnWeights(
    wq=identity_w(4),
    wk=identity_w(4),
    wv=identity_w(4),
    bias=zeros_bias(),
  )
  let cfg = base_cfg(window=0)
  let ring = @attn.KvRing(8)
  let (out, wrote, _) = @attn.attend_step(
    cfg,
    w,
    ring,
    [1.0, 0.0, 0.0, 0.5],
    0,
    Some([0.5, -0.5, 0.25, 0.0]),
  )
  assert_eq(out.length(), 4)
  for j in 0..<4 {
    close_attn(out[j], 0.0, 1.0e-12)
  }
  assert_true(!wrote, msg="窗口為空時不應寫入")
}

///|
test "A5 回歸：能量為 NaN 時棄權，不得寫入記憶" {
  let vals = [[0.0, 0.0]]
  let (wrote, e) = @attn.cell5_put(
    vals,
    [1.0],
    1,
    [0.0 / 0.0, 1.0],
    [1.0, 1.0],
    2,
    0.1,
    10.0,
  )
  assert_false(wrote)
  assert_true(e.is_nan())
  assert_eq(vals[0], [0.0, 0.0])
}

///|
test "panic 邊界回歸：K < 0 須中止（不得當成空窗口）" {
  let _ = @attn.cell3_window([0.3, 1.2, 0.5, 0.9], 4, -1)
}

///|
test "panic 邊界回歸：段落大小 seg < 1 須中止" {
  let _ = @attn.cell4_segment([0.3, 1.2], [true, true], 2, 0)
}

///|
test "panic 邊界回歸：時間戳倒退須中止（即使未來位置不在窗口內）" {
  let cfg = base_cfg(window=1, use_segment=false)
  let w = @attn.AttnWeights(
    wq=identity_w(4),
    wk=identity_w(4),
    wv=identity_w(4),
    bias=zeros_bias(),
  )
  let ring = @attn.KvRing(8)
  let _ = @attn.attend_step(cfg, w, ring, [1.0, 0.0, 0.0, 0.0], 5, None)
  // t = 3 < 5：窗口 K=1 只取分數最高的目前 token，舊程式照常輸出
  let _ = @attn.attend_step(cfg, w, ring, [0.0, 3.0, 0.0, 0.0], 3, None)
}
