///|
/// 圖重寫優化器（eDSL 底層加速語法 1/2）。
/// 態射以表達式樹表示；`optimize` 自底向上套用保義重寫規則至不動點：
///   R1 單位消除   id∘f → f、f∘id → id 消除
///   R2 結合正規   左結合 → 右結合（正規形）
///   R3 張量融合   (f₁∘g₁)⊗(f₂∘g₂) → (f₁⊗f₂)∘(g₁⊗g₂)；id⊗id → id
///   R4 複製推送   Δ∘(f⊗g) → ⟨f,g⟩（copy-push，馬可夫範疇基本重寫）
///   R5 餘單位     (!⊗!)∘Δ → id；(f⊗g)∘! 吸收為 !
///   R6 原子折疊   atom∘atom → 單一 atom（矩陣乘法前移，求值節點 -1）
///   R3–R6 亦套用於右結合鏈頭，即 a;(b;rest) 中相鄰的 a;b。
/// 定理：
///   T-rw-1 保義性：eval(optimize(e)) ≡ eval(e)（隨機表達式性質測試）。
///   T-rw-2 單調性：節點數不增；對含單位冗餘/可折疊原子者嚴格下降。
///   T-rw-3 右結合正規形與括號化無關（ denotation 不變，由 T-rw-1 覆蓋）。

///|
pub(all) enum Expr {
  EId(Int32)
  EAtom(Kernel)
  EComp(Expr, Expr) // EComp(f, g) 表 g∘f（先 f 後 g）
  EPar(Expr, Expr) // f ⊗ g
  EFork(Expr, Expr) // ⟨f,g⟩（共輸入配對）
  EDup(Int32) // Δ
  EDisc(Int32) // !
}

///|
/// 型別形狀 (輸入, 輸出)；不合即中止。
pub fn shape(e : Expr) -> (Int32, Int32) {
  infer(e) catch {
    IllFormed(by~, rule~) => abort("\{by}: \{rule}")
  }
}

///|
/// 型別推導 (輸入, 輸出)；合成不接或配對輸入不同即 `IllFormed`。
pub fn infer(e : Expr) -> (Int32, Int32) raise IllFormed {
  match e {
    EId(n) => {
      require(n >= 1, by="rewrite", "空間至少一點")
      (n, n)
    }
    EAtom(k) => (k.rows, k.cols)
    EComp(f, g) => {
      let ((fi, fo), (gi, go)) = (infer(f), infer(g))
      require(fo == gi, by="rewrite", "合成 g∘f 須 cod f = dom g")
      (fi, go)
    }
    EPar(f, g) => {
      let ((fi, fo), (gi, go)) = (infer(f), infer(g))
      (fi * gi, fo * go)
    }
    EFork(f, g) => {
      let ((fi, fo), (gi, go)) = (infer(f), infer(g))
      require(fi == gi, by="rewrite", "配對 ⟨f,g⟩ 須共用輸入")
      (fi, fo * go)
    }
    EDup(n) => {
      require(n >= 1, by="rewrite", "空間至少一點")
      (n, n * n)
    }
    EDisc(n) => {
      require(n >= 1, by="rewrite", "空間至少一點")
      (n, 1)
    }
  }
}

///|
/// `g * f` = g∘f（f 先行）。運算子只組樹，不檢查；合法性由 `infer` 判定。
pub impl Mul for Expr with fn mul(g, f) {
  EComp(f, g)
}

///|
/// `f & g` = f ⊗ g。
pub impl BitAnd for Expr with fn land(f, g) {
  EPar(f, g)
}

///|
/// `f ^ g` = ⟨f, g⟩。
pub impl BitXOr for Expr with fn lxor(f, g) {
  EFork(f, g)
}

///|
pub impl Notation for Expr with fn notate(e, s) {
  match e {
    EId(n) => s <+ "id\{n}"
    EAtom(k) => s <+ "\{k}"
    EComp(f, g) => s <+ "(\{g} ∘ \{f})"
    EPar(f, g) => s <+ "(\{f} ⊗ \{g})"
    EFork(f, g) => s <+ "⟨\{f}, \{g}⟩"
    EDup(n) => s <+ "Δ\{n}"
    EDisc(n) => s <+ "!\{n}"
  }
}

///|
/// 求值（直接語意）。
pub fn eval(e : Expr) -> Kernel {
  match e {
    EId(n) => idn(n)
    EAtom(k) => k
    EComp(f, g) => compose(eval(g), eval(f))
    EPar(f, g) => tensor(eval(f), eval(g))
    EFork(f, g) => pair(eval(f), eval(g))
    EDup(n) => copy(n)
    EDisc(n) => discard(n)
  }
}

///|
/// 表達式節點數（加速度量：節點 ∝ 求值工作量）。
pub fn expr_size(e : Expr) -> Int32 {
  match e {
    EId(_) => 1
    EAtom(_) => 1
    EComp(f, g) => 1 + expr_size(f) + expr_size(g)
    EPar(f, g) => 1 + expr_size(f) + expr_size(g)
    EFork(f, g) => 1 + expr_size(f) + expr_size(g)
    EDup(_) => 1
    EDisc(_) => 1
  }
}

///|
/// 重寫至不動點（每輪自底向上）。不設輪數上限：每次改寫都使
/// (⊗ 節點數, 節點數, Σ 各 EComp 左子樹大小) 字典序嚴格下降，故必終止。
pub fn optimize(e : Expr) -> Expr {
  let mut cur = e
  let mut changed = true
  while changed {
    let (nxt, ch) = rewrite_pass(cur)
    cur = nxt
    changed = ch
  }
  cur
}

///|
fn is_disc(e : Expr) -> Bool {
  match e {
    EDisc(_) => true
    _ => false
  }
}

///|
fn is_idn_of(e : Expr, x : Int32) -> Bool {
  match e {
    EId(y) => y == x
    _ => false
  }
}

///|
/// 化簡相鄰兩因子 a;b（R3–R6）；無規則可用回傳 None。
fn fuse(a : Expr, b : Expr) -> Expr? {
  match (a, b) {
    (EAtom(x), EAtom(y)) => Some(EAtom(compose(y, x))) // R6
    (EPar(a, b), EPar(c, d)) =>
      // R3 張量融合（逐因子形狀吻合才套用）
      if shape(a).1 == shape(c).0 && shape(b).1 == shape(d).0 {
        Some(EPar(EComp(a, c), EComp(b, d)))
      } else {
        None
      }
    (EPar(p, q), EDisc(_)) =>
      // R5 餘單位吸收：(p⊗q)∘! = !_{pr·qr}（對列隨機核，每行的列和為 1，
      // 故合成後為全 1 的 (pr·qr)×1 核；不可只取 p 的行數——q 的維度一併計入）
      Some(EDisc(shape(p).0 * shape(q).0))
    (EDup(x), EPar(p, q)) =>
      // R5 餘單位優先；R4 複製推送（同域 Δ;(f⊗g) = ⟨f,g⟩）
      if is_disc(p) && is_disc(q) {
        Some(EDisc(x)) // (!⊗!)∘Δ = !
      } else if shape(p).0 == x && shape(q).0 == x {
        if is_idn_of(p, x) && is_disc(q) {
          Some(EId(x)) // (id⊗!)∘Δ = id
        } else if is_disc(p) && is_idn_of(q, x) {
          Some(EId(x)) // (!⊗id)∘Δ = id
        } else {
          Some(EFork(p, q)) // R4
        }
      } else {
        None
      }
    _ => None
  }
}

///|
fn rewrite_pass(e : Expr) -> (Expr, Bool) {
  match e {
    EComp(f, g) => {
      let (f2, c1) = rewrite_pass(f)
      let (g2, c2) = rewrite_pass(g)
      let sub = c1 || c2
      match (f2, g2) {
        (EId(_), _) => (g2, true) // R1
        (_, EId(_)) => (f2, true) // R1
        (EComp(a, b), c) => (EComp(a, EComp(b, c)), true) // R2
        _ =>
          if fuse(f2, g2) is Some(h) {
            (h, true)
          } else if g2 is EComp(b, rest) && fuse(f2, b) is Some(h) {
            (EComp(h, rest), true) // 右結合鏈 a;(b;rest) 的鏈頭
          } else {
            (EComp(f2, g2), sub)
          }
      }
    }
    EPar(f, g) => {
      let (f2, c1) = rewrite_pass(f)
      let (g2, c2) = rewrite_pass(g)
      match (f2, g2) {
        (EId(a), EId(b)) => (EId(a * b), true) // R3
        _ => (EPar(f2, g2), c1 || c2)
      }
    }
    EFork(f, g) => {
      let (f2, c1) = rewrite_pass(f)
      let (g2, c2) = rewrite_pass(g)
      (EFork(f2, g2), c1 || c2)
    }
    _ => (e, false)
  }
}
