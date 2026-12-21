// 堆疊（40 承重＋5 注意力＝45 層）的可執行契約：層數、分配、優先級分段、雙向接線、環流次序。

///|
test "L1 層數：40 承重（9+7+8+9+7）＋ 5 注意力＝45" {
  assert_eq(@pipe.layer_count(), 45)
  assert_eq(@pipe.attention_count(), 5)
  let c = @pipe.entries_per_category()
  assert_eq(c, [9, 7, 8, 9, 7])
  assert_eq(@pipe.stack_per_category(), [10, 9, 8, 10, 8])
}

///|
test "L2 優先級 3＞1＞2＞4＞5 分段連續排列" {
  assert_eq(@pipe.priority_order(), [3, 1, 2, 4, 5])
  assert_true(
    @pipe.priority_blocks_ok(),
    msg="範疇分段應依 3,1,2,4,5 連續",
  )
  let t = @pipe.layer_table()
  assert_eq(t[0].cat, 3)
  assert_eq(t[8].cat, 1)
  assert_eq(t[18].cat, 2)
  assert_eq(t[27].cat, 4)
  assert_eq(t[37].cat, 5)
}

///|
test "L3 雙向接線：每層 fwd／bwd 互逆，首尾只缺外部一端" {
  assert_true(@pipe.wiring_ok(), msg="雙向接線應逐層互逆")
  let t = @pipe.layer_table()
  assert_eq(t[0].bwd, 0)
  assert_eq(t[0].fwd, 2)
  assert_eq(t[43].bwd, 43)
  assert_eq(t[44].fwd, 0)
}

///|
test "L4 單步環流次序仍為 5＞4＞2＞1＞3（§3）" {
  assert_eq(@pipe.circulation_order(), [5, 4, 2, 1, 3])
}

///|
test "L5 層名無重複，且每層都有名稱" {
  let seen : Array[String] = []
  for l in @pipe.layer_table() {
    assert_true(l.entry.length() > 0, msg="層 \{l.index} 名稱不可為空")
    assert_true(!seen.contains(l.entry), msg="重複層名 \{l.entry}")
    seen.push(l.entry)
  }
  assert_eq(seen.length(), 45)
}

///|
test "L6 注意力層：歸屬主範疇、複製自構成部件、且位於該範疇段內" {
  let att = @pipe.layer_table().filter(fn(l) { l.kind == "注意力" })
  assert_eq(att.length(), 5)
  assert_eq(att.map(fn(l) { l.cat }), [1, 2, 2, 4, 5])
  for l in att {
    assert_true(
      l.parts.length() >= 2,
      msg="注意力層須列出構成部件：\{l.entry}",
    )
  }
}
