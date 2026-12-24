///|
/// 範疇間的中立載荷（`Envelope`）與端口型別。
///
/// 端口是型別而非字串：不存在的端口寫不出來，外部字串只能經 `Port::parse` 進入。
/// 佈局是列舉而非整數陣列：緊湊與步長兩種讀法由模式匹配分派。
/// 零拷貝契約（T-zc-5）：`iface_release` 共享源緩衝，`iface_glue` 直接取視圖，
/// 五範疇全程不搬移資料。

///|
/// 端口：五範疇之一，或外部。
#derive(Eq, Debug)
pub(all) enum Port {
  In(Cat)
  External
}

///|
/// 端口的對外名稱（`Port::parse` 的反函數）。
pub fn Port::name(self : Port) -> String {
  match self {
    In(Markov) => "markov@cat1"
    In(Optics) => "optics@cat2"
    In(Fep) => "fep@cat3"
    In(Sheaf) => "sheaf@cat4"
    In(Ops) => "ops@cat5"
    External => "external"
  }
}

///|
/// 外部字串轉成端口的唯一入口；未知名稱回傳 `None`。
pub fn Port::parse(name : String) -> Port? {
  for c in Cat::all() {
    if In(c).name() == name {
      return Some(In(c))
    }
  }
  if name == External.name() {
    Some(External)
  } else {
    None
  }
}

///|
/// 載荷佈局。`Dense(a, b)` 的語意由持有端口決定：
/// markov (rows, cols)、optics (s, a)、fep (x, y)、sheaf (mask, len)、ops (inn, out)；
/// `Stepped` 是切片／轉置等步長視圖。
#derive(Eq, Debug)
pub(all) enum Layout {
  Dense(Int32, Int32)
  Stepped(rows~ : Int32, cols~ : Int32, rs~ : Int32, cs~ : Int32)
}

///|
/// 中立載荷：共享緩衝視圖（off 起算，不複製）、佈局與持有端口。
pub struct Envelope {
  port : Port
  values : Array[Double]
  layout : Layout
  off : Int32
  res : Bool // zshare 見證（公開建構子預計算）
}

///|
/// 未檢驗的原始建構（只組字面）：`zshare_witness` 內部比較值經由此路徑組裝，
/// 避免公開建構子的預計算遞迴觸發自身。
fn envelope_raw(
  port : Port,
  values : Array[Double],
  layout : Layout,
  off : Int32,
) -> Envelope {
  { port, values, layout, off, res: false, }
}

///|
/// 不變量：off 落在緩衝內；步長視圖的每個元素都在緩衝內。
pub fn Envelope::Envelope(
  values : Array[Double],
  layout~ : Layout,
  port~ : Port = External,
  off~ : Int32 = 0,
) -> Envelope {
  let inside = match layout {
    Dense(a, b) => a >= 0 && b >= 1 && off <= values.length()
    Stepped(rows~, cols~, rs~, cs~) =>
      rows >= 1 &&
      cols >= 1 &&
      rs >= 1 &&
      cs >= 1 &&
      off + (rows - 1) * rs + (cols - 1) * cs < values.length()
  }
  if off < 0 || !inside {
    abort("Envelope: layout out of range")
  }
  let e = envelope_raw(port, values, layout, off)
  { ..e, res: zshare_witness(e), }
}

///|
/// 黏合（入向，零拷貝）：直接取共享緩衝視圖。
pub fn iface_glue(env : Envelope) -> Kernel {
  match env.layout {
    Dense(rows, cols) => Kernel::view(rows~, cols~, off=env.off, env.values)
    Stepped(rows~, cols~, rs~, cs~) =>
      Kernel::strided(rows~, cols~, rs~, cs~, off=env.off, env.values)
  }
}

///|
/// 黏合（出向，零拷貝）：共享源緩衝；步長視圖保留 rs、cs，元素位置不失真。
pub fn iface_release(k : Kernel) -> Envelope {
  let layout = if is_contiguous(k) {
    Dense(k.rows, k.cols)
  } else {
    Stepped(rows=k.rows, cols=k.cols, rs=k.rs, cs=k.cs)
  }
  Envelope(k.buf, layout~, port=In(Markov), off=k.off)
}

///|
/// 出向的共用步驟：連續佈局共享緩衝，步長視圖複製成緊湊行主序。
pub fn Envelope::of_kernel(
  k : Kernel,
  port~ : Port,
  layout~ : Layout,
) -> Envelope {
  if is_contiguous(k) {
    Envelope(k.buf, layout~, port~, off=k.off)
  } else {
    Envelope(contiguous_buf(k), layout~, port~)
  }
}

///|
/// 入向的共用步驟：取 (a, b) 與緊湊載荷；步長封包先壓成行主序（此時才複製）。
pub fn Envelope::dense(self : Envelope) -> (Int32, Int32, Array[Double], Int32) {
  match self.layout {
    Dense(a, b) => (a, b, self.values, self.off)
    Stepped(rows~, cols~, ..) =>
      (rows, cols, contiguous_buf(iface_glue(self)), 0)
  }
}

///|
/// T-zc-5：release → glue 全程同一緩衝、同一佈局。
pub fn zshare_witness(env : Envelope) -> Bool {
  let k = iface_glue(env)
  let layout = if is_contiguous(k) {
    Dense(k.rows, k.cols)
  } else {
    Stepped(rows=k.rows, cols=k.cols, rs=k.rs, cs=k.cs)
  }
  // 與 iface_release 相同的值，但直接以原始建構器組裝：
  // 經公開建構子會遞迴觸發其預計算（本函式→iface_release→建構子→本函式）。
  let back = envelope_raw(In(Markov), k.buf, layout, k.off)
  physical_equal(back.values, env.values) &&
  back.off == env.off &&
  back.layout == env.layout &&
  back.port == env.port
}

///|
/// 主序乘積編碼：col = x·|Y| + y。
pub fn prod_encode(x : Int32, y : Int32, y_size~ : Int32) -> Int32 {
  if y_size < 1 || x < 0 || y < 0 || y >= y_size {
    abort("prod_encode: bad cell")
  }
  x * y_size + y
}

///|
/// 主序乘積解碼：col ↦ (x, y)。
pub fn prod_decode(col : Int32, y_size~ : Int32) -> (Int32, Int32) {
  if y_size < 1 || col < 0 {
    abort("prod_decode: bad col")
  }
  (col / y_size, col % y_size)
}
