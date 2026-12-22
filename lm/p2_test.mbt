// P2（§3/§4/§5）：sha256 已知向量、BPE 決定性重訓、E_cache/有序融合、
// 可微 CE、結構化段落編碼與注入、B/C 側流上限

///|
fn str_bytes(s : String) -> Array[Int32] {
  let out : Array[Int32] = []
  let bs = @utf8.encode(s)
  for i in 0..<bs.length() {
    out.push(bs[i].to_int())
  }
  out
}

///|
test "sha256 空串已知向量（FIPS 180-4）" {
  assert_true(
    @lm.sha256_hex([]) ==
    "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    msg="sha256 empty",
  )
}

///|
test "sha256 \"abc\" 已知向量（FIPS 180-4）" {
  assert_true(
    @lm.sha256_hex(str_bytes("abc")) ==
    "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
    msg="sha256 abc",
  )
}

///|
fn bpe_same(a : @lm.BpeModel, b : @lm.BpeModel) -> Bool {
  if a.merges.length() != b.merges.length() ||
    a.scores.length() != b.scores.length() ||
    a.specials.length() != b.specials.length() {
    return false
  }
  for i in 0..<a.merges.length() {
    if a.merges[i].0 != b.merges[i].0 || a.merges[i].1 != b.merges[i].1 {
      return false
    }
    if a.scores[i] != b.scores[i] {
      return false
    }
  }
  for i in 0..<a.specials.length() {
    if a.specials[i] != b.specials[i] {
      return false
    }
  }
  true
}

///|
test "P2-BPE 決定性：同詞頻表兩次訓練 → merges/scores/特殊表位元一致" {
  let sb = StringBuilder()
  for _ in 0..<20 {
    sb.write_string("the quick brown fox jumps over the lazy dog ")
  }
  sb.write_string(" analysis hypothesis evaluate equation molecule derivative")
  let corpus = sb.to_string()
  let (wf1, t1) = @lm.bpe_word_freq(corpus)
  let (wf2, t2) = @lm.bpe_word_freq(corpus)
  assert_true(t1 == t2 && t1 > 0, msg="total 一致")
  let m1 = @lm.bpe_train_freq(wf1, 64)
  let m2 = @lm.bpe_train_freq(wf2, 64)
  assert_true(bpe_same(m1, m2), msg="兩次訓練位元一致")
  assert_true(
    m1.merges.length() >= 10 && m1.merges.length() <= 64,
    msg="merges 訓練成功且未超 cap",
  )
  // 指紋一致（同一序列化 → 同 sha256）
  assert_true(
    @lm.bpe_merges_fingerprint(m1) == @lm.bpe_merges_fingerprint(m2),
    msg="merges sha256 指紋一致",
  )
}

///|
test "P2-BPE 佈局：brain1 詞表常數（256+16097+31=16384、unk=16384）" {
  assert_true(@lm.brain1_vocab() == 16384, msg="brain1 vocab")
  assert_true(@lm.merges_for_vocab(16384) == 16097, msg="merges 16097")
  assert_true(@lm.byte_alphabet().length() == 256, msg="chars 256")
  assert_true(@lm.special_tokens().length() == 31, msg="specials 31")
}

///|
fn small_bpe() -> @lm.BpeModel {
  let (norm, _) = @lm.normalizeText(
    "low lower lowest new newer newest quick brown fox jumps over lazy dog",
  )
  let pieces = @lm.preTokenize(norm)
  @lm.bpe_train(pieces, 12)
}

///|
test "P2-fusion 順序敏感：A≠B → combine(x,y) ≠ combine(y,x)" {
  let b = small_bpe()
  let fe = @lm.fusion_emb_new(b, 16, 42L)
  let x = Array::makei(16, fn(i) { (i % 5).to_double() * 0.1 })
  let y = Array::makei(16, fn(i) { (i * 3 % 7).to_double() * 0.1 })
  let xy = @lm.fusion_combine(fe, x, y)
  let yx = @lm.fusion_combine(fe, y, x)
  let mut diff = false
  for k in 0..<16 {
    if (xy[k] - yx[k]).abs() > 1.0e-15 {
      diff = true
    }
  }
  assert_true(diff, msg="A≠B 順序敏感（ab≠ba）")
  // 拓撲凍結：每列恰 nnz_row 個欄位（fusion_col 行內互異）
  let nnz = fe.nnz_row
  assert_true(nnz == 16, msg="d=16 → nnz_row=16")
  // nnz 口徑（§5.2 帳 b 同式）：leaf 全非零 + A/B 各 d×nnz + γ d
  assert_true(
    @lm.fusion_param_count(fe) == fe.nleaf * 16 + 2 * 16 * 16 + 16,
    msg="fusion nnz 口徑",
  )
}

///|
test "P2-E_cache：拓撲序構建 ≡ 直算、refresh 遞增 version、unk 葉非零" {
  let b = small_bpe()
  let fe = @lm.fusion_emb_new(b, 16, 7L)
  let ec = @lm.e_cache_build(fe, b)
  assert_true(ec.version == 0, msg="初建 version=0")
  assert_true(ec.vsz == @lm.bpe_vocab(b) + 1, msg="vsz=V+1")
  // 抽查：快取 ≡ 直算（bytes/首尾 merge/special/unk）
  let ids : Array[Int32] = [0, 1, 255]
  ids.push(b.chars.length()) // 首個 merge
  ids.push(@lm.bpe_vocab(b) - 1) // 最後 special
  ids.push(@lm.bpe_vocab(b)) // <unk>
  for id in ids {
    let direct = @lm.fusion_token_vec(fe, b, id)
    for k in 0..<16 {
      assert_true(
        (ec.tab[id * 16 + k] - direct[k]).abs() <= 1.0e-12,
        msg="快取≡直算",
      )
    }
  }
  // unk 葉非零（§5.1）
  let u = @lm.bpe_vocab(b)
  let mut unorm = 0.0
  for k in 0..<16 {
    unorm = unorm + ec.tab[u * 16 + k] * ec.tab[u * 16 + k]
  }
  assert_true(unorm > 0.0, msg="<unk> 向量非零")
  // refresh → version 遞增且內容仍≡直算
  @lm.e_cache_refresh(ec, fe, b)
  assert_true(ec.version == 1, msg="refresh → version=1")
  let d2 = @lm.fusion_token_vec(fe, b, b.chars.length())
  for k in 0..<16 {
    assert_true(
      (ec.tab[b.chars.length() * 16 + k] - d2[k]).abs() <= 1.0e-12,
      msg="refresh 後仍≡直算",
    )
  }
}

///|
test "P2-可微 CE：w_loss 可加、遮罩段梯度精確 0、梯度和≈0" {
  let b = small_bpe()
  let fe = @lm.fusion_emb_new(b, 16, 3L)
  let ec = @lm.e_cache_build(fe, b)
  let vsz = ec.vsz
  let state = Array::makei(16, fn(i) { (i % 4).to_double() * 0.05 })
  let bias = Array::make(vsz, 0.0)
  let n = 6
  let targets = [3, 5, 7, 9, 11, 13]
  let ones = Array::make(n, 1.0)
  let mask = [1.0, 1.0, 0.0, 0.0, 1.0, 1.0]
  let comp = Array::makei(n, fn(i) { 1.0 - mask[i] })
  let (s1, w1) = @lm.ce_forward(ec, state, bias, targets, ones)
  let (sm, wm) = @lm.ce_forward(ec, state, bias, targets, mask)
  let (sc, wc) = @lm.ce_forward(ec, state, bias, targets, comp)
  assert_true((s1 - sm - sc).abs() <= 1.0e-12, msg="CE loss 可加")
  assert_true(w1 == 6.0 && wm == 4.0 && wc == 2.0, msg="權重和")
  // 遮罩段梯度精確 0
  let gz = @lm.ce_grad(ec, state, bias, targets[2], 0.0)
  let mut allz = true
  for v in 0..<vsz {
    if gz[v] != 0.0 {
      allz = false
    }
  }
  assert_true(allz, msg="w=0 → 梯度全 0")
  // 非零梯度：和≈0（softmax−onehot 守恆）
  let g1 = @lm.ce_grad(ec, state, bias, targets[0], 1.0)
  let mut gs = 0.0
  for v in 0..<vsz {
    gs = gs + g1[v]
  }
  assert_true(gs.abs() <= 1.0e-12, msg="梯度和≈0")
}

///|
test "P2-inject 合成標籤序列：開閉包夾、文法重放合法、w_loss 整段 0" {
  let b = small_bpe()
  let (norm, _) = @lm.normalizeText("synthetic label alpha beta gamma")
  let inner = @lm.bpe_tokenize(b, norm)
  let seg = @lm.inject_segment(b, "information", inner)
  let oi = @lm.special_id(b, "<|information|>")
  let ci = @lm.special_id(b, "</information>")
  assert_true(oi >= 0 && ci >= 0, msg="開閉 special 存在")
  assert_true(seg.length() == inner.length() + 2, msg="段長 = inner+2")
  assert_true(seg[0] == oi && seg[seg.length() - 1] == ci, msg="開閉包夾")
  // encode_paragraph 同構
  let para = @lm.encode_paragraph(
    b, "information", "synthetic label alpha beta gamma",
  )
  assert_true(para.length() >= 2, msg="段落編碼非空")
  assert_true(
    para[0] == oi && para[para.length() - 1] == ci,
    msg="段落開閉",
  )
  // 文法重放：information 需嵌套於 search（∅ 不可直開）——
  // [search 開] ++ information 段 ++ [search 開→閉] 逐步合法
  let g = @lm.grammar_new()
  let mut st = 0
  let mut ok = true
  let spec = b.specials
  let i0 = b.chars.length() + b.merges.length()
  let soi = @lm.special_id(b, "<|search|>")
  let sci = @lm.special_id(b, "</search>")
  let nested : Array[Int32] = [soi]
  for t in seg {
    nested.push(t)
  }
  nested.push(sci)
  for t in nested {
    if t >= i0 && t < i0 + spec.length() {
      let ns = @lm.grammar_step(g, st, spec[t - i0])
      if ns < 0 {
        ok = false
      } else {
        st = ns
      }
    }
  }
  assert_true(
    ok,
    msg="注入段（search 嵌套 information）文法重放逐步合法",
  )
  assert_true(st == 0, msg="閉合回 ∅")
  // w_loss 整段置 0（§3.2）
  let w = Array::make(seg.length(), 1.0)
  @lm.w_loss_zero_range(w, 0, seg.length())
  let mut z = true
  for x in w {
    if x != 0.0 {
      z = false
    }
  }
  assert_true(z, msg="整段 w_loss=0")
  // 部分範圍
  let w2 = Array::make(seg.length(), 1.0)
  @lm.w_loss_zero_range(w2, 1, seg.length() - 1)
  assert_true(w2[0] == 1.0 && w2[seg.length() - 1] == 1.0, msg="端點不遮")
  assert_true(w2[1] == 0.0, msg="內段遮罩")
}

///|
test "P2-B/C 上限實測鎖定：E=2 → P=28,546,696、B≤14,273,348、C≤4,282,004" {
  let (t, p, caps) = @lm.side_stream_lock_e2()
  assert_true(t == 14273348L, msg="T_train 鎖定")
  assert_true(p == 28546696L, msg="P = T×E")
  assert_true(caps.0 == 14273348L, msg="B_cap = 0.5P")
  assert_true(caps.1 == 4282004L, msg="C_cap = 0.15P")
  assert_true(
    @lm.side_stream_audit(p, caps.0, caps.1),
    msg="上限內稽核過",
  )
  assert_true(!@lm.side_stream_audit(p, caps.0 + 1L, caps.1), msg="B 超限攔")
  assert_true(!@lm.side_stream_audit(p, caps.0, caps.1 + 1L), msg="C 超限攔")
  assert_true(@lm.train_volume(t, 2) == p, msg="P=T×E 一致")
}
