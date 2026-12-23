///|
/// 精化型別：拿得到值，就代表不變量成立。描述值只收這些型別，
/// 因此「列和不為 1」「變數超出範圍」在語法層寫不出來。

///|
/// 列隨機核 X ⇝ Y。內容為建構時的私有快照。
struct Stoch {
  k : Kernel
}

///|
pub fn Stoch::Stoch(k : Kernel) -> Stoch raise IllFormed {
  require(is_stochastic(k), by="Stoch", "每列非負且和為 1")
  { k: k.snapshot() }
}

///|
/// 緊湊且不與來源共享緩衝的副本；描述值收下核時用它隔離日後的寫入。
pub fn Kernel::snapshot(self : Kernel) -> Kernel {
  Kernel::flat(
    rows=self.rows,
    cols=self.cols,
    contiguous_buf(self).copy(),
  )
}

///|
/// 取出一份獨立的核；改寫它不影響本值。
pub fn Stoch::kernel(self : Stoch) -> Kernel {
  self.k.snapshot()
}

///|
pub fn Stoch::dom(self : Stoch) -> Int32 {
  self.k.rows
}

///|
pub fn Stoch::cod(self : Stoch) -> Int32 {
  self.k.cols
}

///|
pub impl Notation for Stoch with fn notate(f, s) {
  s <+ "\{f.k.rows}⇝\{f.k.cols}"
}

///|
/// 機率分佈 1 ⇝ X。
struct Law {
  k : Kernel
}

///|
pub fn Law::Law(k : Kernel) -> Law raise IllFormed {
  require(k.rows == 1, by="Law", "分佈是單列核 1→X")
  require(is_stochastic(k), by="Law", "機率非負且和為 1")
  { k: k.snapshot() }
}

///|
/// 由權重直接寫出分佈。
pub fn Law::of(weights : Array[Double]) -> Law raise IllFormed {
  require(weights.length() >= 1, by="Law", "樣本空間非空")
  Law(Kernel::flat(rows=1, cols=weights.length(), weights))
}

///|
/// 取出一份獨立的核；改寫它不影響本值。
pub fn Law::kernel(self : Law) -> Kernel {
  self.k.snapshot()
}

///|
pub fn Law::size(self : Law) -> Int32 {
  self.k.cols
}

///|
pub impl Notation for Law with fn notate(p, s) {
  s <+ "Δ\{p.k.cols}"
}

///|
/// 變數集（取代裸遮罩整數）。`|` 聯集、`&` 交集、`-` 差集、`v[i]` 成員。
#valtype
#derive(Eq, Debug)
pub struct Vars {
  mask : Int32
}

///|
pub fn Vars::Vars(items : Array[Int32]) -> Vars raise IllFormed {
  let mut mask = 0
  for i in items {
    require(i >= 0 && i < 30, by="Vars", "變數編號須在 0..29")
    mask = mask | (1 << i)
  }
  { mask, }
}

///|
/// 由遮罩讀回變數集。
pub fn Vars::of_mask(mask : Int32) -> Vars raise IllFormed {
  require(mask >= 0 && mask < 1 << 30, by="Vars", "變數編號須在 0..29")
  { mask, }
}

///|
#alias("_[_]")
pub fn Vars::has(self : Vars, i : Int32) -> Bool {
  i >= 0 && i < 30 && ((self.mask >> i) & 1) == 1
}

///|
pub fn Vars::items(self : Vars) -> Array[Int32] {
  mask_bits(self.mask)
}

///|
/// self ⊆ other。
pub fn Vars::within(self : Vars, other : Vars) -> Bool {
  (self.mask & other.mask) == self.mask
}

///|
pub fn Vars::is_empty(self : Vars) -> Bool {
  self.mask == 0
}

///|
pub impl BitOr for Vars with fn lor(a, b) {
  { mask: a.mask | b.mask }
}

///|
pub impl BitAnd for Vars with fn land(a, b) {
  { mask: a.mask & b.mask }
}

///|
pub impl Sub for Vars with fn sub(a, b) {
  { mask: a.mask & b.mask.lnot() }
}

///|
pub impl Notation for Vars with fn notate(v, s) {
  s <+ "{\{v.items()}}"
}

///|
/// 改圖動作（取代布林旗標）。
#derive(Eq, Debug)
pub(all) enum Edit {
  Add
  Cut
}
