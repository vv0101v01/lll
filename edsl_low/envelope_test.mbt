// 載荷、端口與主序編碼的可執行契約（envelope.mbt）。

///|
test "端口名稱與解析互逆，未知端口無法進入" {
  for c in @markov.Cat::all() {
    assert_true(@edsl_low.Port::parse(@edsl_low.In(c).name()) == Some(In(c)))
  }
  assert_true(@edsl_low.Port::parse("external") == Some(External))
  assert_true(@edsl_low.Port::parse("quantum@cat6") is None)
  assert_true(@edsl_low.Port::parse("") is None)
}

///|
test "五範疇編號依名錄順序為 1..5" {
  assert_eq(@markov.Cat::all().map(c => c.index()), [1, 2, 3, 4, 5])
}

///|
test "主序乘積編碼與解碼互逆" {
  assert_eq(@edsl_low.prod_encode(2, 1, y_size=3), 7)
  for col in 0..<12 {
    let (x, y) = @edsl_low.prod_decode(col, y_size=3)
    assert_eq(@edsl_low.prod_encode(x, y, y_size=3), col)
  }
}

///|
test "panic 載荷佈局越界：步長視圖最後一格超出緩衝" {
  ignore(
    @edsl_low.Envelope(
      [1.0, 2.0, 3.0],
      layout=Stepped(rows=2, cols=2, rs=2, cs=1),
    ),
  )
}
