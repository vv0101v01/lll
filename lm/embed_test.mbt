// ④ 詞嵌入層（T-lm-emb-1..3）

///|
test "T-lm-emb-1 Arena 別名：zview 與 pool 同一緩衝；zset 寫入可讀出" {
  let arena = @markov.arena_new(64)
  let e = @lm.embed_new(arena, 4, 8)
  assert_true(@lm.embed_aliases_arena(e, arena), msg="aliases arena pool")
  let zv = @lm.embed_zview(e, 2)
  assert_true(physical_equal(zv.buf, arena.pool), msg="zv.buf == pool")
  @markov.zset(zv, 3, 0.75)
  assert_eq(@lm.embed_get(e, 2, 3), 0.75)
  // 另一列不受影響
  assert_eq(@lm.embed_get(e, 1, 3), 0.0)
  // 反向：寫 embed 經 zview 讀
  @lm.embed_set(e, 0, 5, -0.25)
  let z0 = @lm.embed_zview(e, 0)
  assert_eq(@markov.zget(z0, 5), -0.25)
}

///|
test "T-lm-emb-2 視圖偏移與形狀：row.off = pool 起點 + id·d；ZView.len = d" {
  let arena = @markov.arena_new(256)
  let base = @markov.arena_used(arena)
  let e = @lm.embed_new(arena, 6, 8)
  assert_eq(@markov.arena_used(arena), base + 48)
  for id in 0..<6 {
    let row = @lm.embed_row(e, id)
    assert_eq(row.rows, 1)
    assert_eq(row.cols, 8)
    assert_eq(row.off, base + id * 8)
    let zv = @lm.embed_zview(e, id)
    assert_eq(zv.len, 8)
    assert_eq(zv.stride, 1)
    assert_eq(zv.off, base + id * 8)
  }
  assert_eq(@lm.embed_elems(e), 48)
}

///|
test "T-lm-emb-3 跨視圖一致：embed_row 與 embed_zview 逐元素相等；set_row 生效" {
  let arena = @markov.arena_new(64)
  let e = @lm.embed_new(arena, 4, 8)
  @lm.embed_set_row(e, 3, [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])
  let row = @lm.embed_row(e, 3)
  let zv = @lm.embed_zview(e, 3)
  for k in 0..<8 {
    assert_true(
      (@markov.at(row, 0, k) - @markov.zget(zv, k)).abs() < 1.0e-15,
      msg="row vs zview",
    )
  }
  assert_eq(@markov.zget(zv, 0), 0.1)
  // 行列 stride：row.rs = d = 8
  assert_eq(row.rs, 8)
}
