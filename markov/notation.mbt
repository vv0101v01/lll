///|
/// eDSL 共用底座：建構規則、記號、靜態簽名、主張裁決。
/// 設計規格見 docs/edsl.md；五範疇的每一種語法都實作本檔的 `Syntax`。

///|
/// 描述不合法：`by` 是語法名，`rule` 是被違反的規則。
#derive(Debug)
pub(all) suberror IllFormed {
  IllFormed(by~ : String, rule~ : String)
}

///|
/// 建構規則：不滿足即拒絕建構。
pub fn require(ok : Bool, by~ : String, rule : String) -> Unit raise IllFormed {
  guard ok else { raise IllFormed(by~, rule~) }
}

///|
/// 記號輸出面。`sheet <+ "\{f}† | \{prior}"`：字面照抄，插值一律走 `Notation`。
struct Sheet {
  buf : StringBuilder
}

///|
pub fn Sheet::Sheet() -> Sheet {
  { buf: StringBuilder(), }
}

///|
pub fn Sheet::write_string(self : Sheet, text : String) -> Unit {
  self.buf.write_string(text)
}

///|
pub fn[T : Notation] Sheet::write_string_interpolation(
  self : Sheet,
  x : T,
) -> Unit {
  x.notate(self)
}

///|
pub fn Sheet::text(self : Sheet) -> String {
  self.buf.to_string()
}

///|
/// 數學記號（與 `Debug` 分開：這是給人讀的式子，不是資料傾印）。
pub(open) trait Notation {
  fn notate(Self, Sheet) -> Unit
}

///|
pub impl Notation for String with fn notate(x, s) {
  s.write_string(x)
}

///|
pub impl Notation for Int32 with fn notate(x, s) {
  s.write_string(x.to_string())
}

///|
pub impl Notation for Double with fn notate(x, s) {
  s.write_string(x.to_string())
}

///|
pub impl[T : Notation] Notation for Array[T] with fn notate(xs, s) {
  for i, x in xs {
    if i > 0 {
      s.write_string(", ")
    }
    x.notate(s)
  }
}

///|
/// 核以型別示意：`2→3`。
pub impl Notation for Kernel with fn notate(k, s) {
  s <+ "\{k.rows}→\{k.cols}"
}

///|
/// 五範疇；宣告順序即名錄順序。
#derive(Eq, Debug)
pub(all) enum Cat {
  Markov
  Optics
  Fep
  Sheaf
  Ops
}

///|
/// 五範疇名錄。
pub fn Cat::all() -> Array[Cat] {
  [Markov, Optics, Fep, Sheaf, Ops]
}

///|
/// 範疇編號 1..5。
pub fn Cat::index(self : Cat) -> Int32 {
  match self {
    Markov => 1
    Optics => 2
    Fep => 3
    Sheaf => 4
    Ops => 5
  }
}

///|
/// 語法層級：高階邏輯，或底層加速（零拷貝、排程、分塊）。
#derive(Eq, Debug)
pub(all) enum Tier {
  High
  Low
}

///|
/// 語法的靜態簽名（查表用）。
#derive(Eq, Debug)
pub struct Sign {
  name : String
  cat : Cat
  tier : Tier
  home : String // 語意所在模組
  theorems : String
}

///|
pub fn Sign::Sign(
  name : String,
  cat~ : Cat,
  tier~ : Tier = High,
  home~ : String,
  theorems~ : String,
) -> Sign {
  { name, cat, tier, home, theorems, }
}

///|
/// 主張裁決：是否成立，以及最大缺口。
#derive(Debug)
pub struct Verdict {
  ok : Bool
  gap : Double
}

///|
/// 缺口不超過 tol 即成立；NaN 一律不成立。
pub fn Verdict::within(gap : Double, tol~ : Double = 1.0e-9) -> Verdict {
  { ok: gap <= tol, gap, }
}

///|
/// 沒有數值缺口的主張。
pub fn Verdict::holds(ok : Bool) -> Verdict {
  { ok, gap: 0.0, }
}

///|
/// 合取：全部成立才成立，保留較差的缺口。
pub impl BitAnd for Verdict with fn land(a, b) {
  { ok: a.ok && b.ok, gap: if a.gap >= b.gap { a.gap } else { b.gap }, }
}

///|
/// 一種語法：看得懂（`Notation`）、查得到（`sign`）、驗得了（`judge`）。
/// `judge` 裁決「這個描述所主張的命題是否成立」，主張不成立時必須回 `ok = false`。
/// `run` 的結果型別因語法而異，因此是各型別的固有方法，不在此 trait。
pub(open) trait Syntax: Notation {
  fn sign(Self) -> Sign
  fn judge(Self) -> Verdict
}

///|
pub fn &Syntax::text(self : &Syntax) -> String {
  let s = Sheet()
  s <+ "\{self}"
  s.text()
}

///|
/// 一列審計結果。
pub struct Audit {
  sign : Sign
  text : String
  verdict : Verdict
}

///|
/// 逐一驗證一組異質語法。
pub fn audit(items : Array[&Syntax]) -> Array[Audit] {
  items.map(it => { sign: it.sign(), text: it.text(), verdict: it.judge(), })
}
