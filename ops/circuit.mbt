///|
/// ---------------- 範疇5.2：線路圖操作元代數與重寫優化器（Circuit）----------------
/// 實作結構（與範疇1 `rewrite.mbt::Expr` 呼應，升級為含編織與偏跡之完整有跡操作元 AST）：
///   `Circuit`: `CWire(n)` | `CBox(op)` | `CSeq(f, g)` | `CPar(f, g)` | `CSwap(m, n)` | `CTrace(x, c)`
///   - 實作 `OperadMorphism` trait；
///   - `circuit_from_markov_expr` 將範疇1 `@edsl_low.Expr`（含 Δ/!/⟨f,g⟩）編譯為範疇5 `Circuit`；
///   - `circuit_optimize` 不動點代數重寫器（單位消除、張量融合、編織對合、交換融合、相鄰方塊折疊、
///     偏跡拉直／單位消除），保證語意不變且節點數單調不增；
///   - `circuit_compress_rank` 基於範疇1 第一同構定理（`op_quot_factor`）自動將低秩方塊改寫為
///     瓶頸複合 `CSeq(CBox(epi), CBox(mono))`，嚴格降低 `circuit_flops` 而零誤差保義。
///
/// 定理：
///   T5-circuit-1 線路鏈結合律：語意獨立於括號化。
///   T5-circuit-2 線路單位律與空線消除：插入單位線不改語意。
///   T5-circuit-3 代數優化保義與單調縮減：`circuit_eval(circuit_optimize(c)) == circuit_eval(c)`。
///   T5-circuit-4 第一同構低秩壓縮保義降耗：`circuit_eval(circuit_compress_rank(c)) == circuit_eval(c)`。
///   T5-circuit-5 範疇1↔5 線路編譯橋接：`circuit_eval(circuit_from_markov_expr(e)) == op_from_markov(@edsl_low.eval(e))`。

///|
pub(all) enum Circuit {
  CWire(Int32) // 單位線 id_n
  CBox(TypedOp) // 原子算子方塊
  CSeq(Circuit, Circuit) // 串聯（CSeq(f, g) = 先 f 後 g，即 g ∘ f）
  CPar(Circuit, Circuit) // 並聯（f ⊗ g）
  CSwap(Int32, Int32) // 編織線 σ_{m,n}
  CTrace(Int32, Circuit) // 回饋偏跡 Tr^x(c)
}

///|
/// 線路輸入／輸出線寬 `(inn, out)`；接不起來即中止。
pub fn circuit_shape(c : Circuit) -> (Int32, Int32) {
  circuit_infer(c) catch {
    IllFormed(by~, rule~) => abort("\{by}: \{rule}")
  }
}

///|
/// 線寬推導：串聯須首尾相接、偏跡寬度須整除兩端，否則 `IllFormed`。
pub fn circuit_infer(c : Circuit) -> (Int32, Int32) raise IllFormed {
  let by = "circuit"
  match c {
    CWire(n) => {
      require(n >= 1, by~, "線寬須 ≥ 1")
      (n, n)
    }
    CBox(op) => (op.inn, op.out)
    CSeq(f, g) => {
      let ((fi, fo), (gi, go)) = (circuit_infer(f), circuit_infer(g))
      require(fo == gi, by~, "串聯 g∘f 須 out f = inn g")
      (fi, go)
    }
    CPar(f, g) => {
      let ((fi, fo), (gi, go)) = (circuit_infer(f), circuit_infer(g))
      (fi * gi, fo * go)
    }
    CSwap(m, n) => {
      require(m >= 1 && n >= 1, by~, "編織的線寬須 ≥ 1")
      (m * n, n * m)
    }
    CTrace(x, body) => {
      require(x >= 1, by~, "回饋線寬須 ≥ 1")
      let (bi, bo) = circuit_infer(body)
      require(
        bi % x == 0 && bo % x == 0,
        by~,
        "回饋線寬須整除本體兩端",
      )
      (bi / x, bo / x)
    }
  }
}

///|
/// `g * f` = g∘f（f 先行）。運算子只組圖，不檢查；合法性由 `circuit_infer` 判定。
pub impl Mul for Circuit with fn mul(g, f) {
  CSeq(f, g)
}

///|
/// `f & g` = f ⊗ g。
pub impl BitAnd for Circuit with fn land(f, g) {
  CPar(f, g)
}

///|
pub impl Notation for Circuit with fn notate(c, s) {
  match c {
    CWire(n) => s <+ "id\{n}"
    CBox(op) => s <+ "[\{op.inn}→\{op.out}]"
    CSeq(f, g) => s <+ "(\{g} ∘ \{f})"
    CPar(f, g) => s <+ "(\{f} ⊗ \{g})"
    CSwap(m, n) => s <+ "σ\{m},\{n}"
    CTrace(x, f) => s <+ "Tr\{x}\{f}"
  }
}

///|
/// 線路指稱語意求值為 `TypedOp`。
pub fn circuit_eval(c : Circuit) -> TypedOp {
  match c {
    CWire(n) => op_id(n)
    CBox(op) => op
    CSeq(f, g) => op_compose(circuit_eval(g), circuit_eval(f))
    CPar(f, g) => op_tensor(circuit_eval(f), circuit_eval(g))
    CSwap(m, n) => op_swap(m, n)
    CTrace(x, body) => {
      let (a, b) = circuit_shape(c)
      partial_trace_op(circuit_eval(body), a, b, x)
    }
  }
}

///|
pub impl OperadMorphism for Circuit with fn dom(self) -> Int32 {
  let (inn, _) = circuit_shape(self)
  inn
}

///|
pub impl OperadMorphism for Circuit with fn cod(self) -> Int32 {
  let (_, out) = circuit_shape(self)
  out
}

///|
pub impl OperadMorphism for Circuit with fn to_kernel(self) -> @markov.Kernel {
  circuit_eval(self).m
}

///|
/// 線路 AST 節點數（結構複雜度）。
pub fn circuit_size(c : Circuit) -> Int32 {
  match c {
    CWire(_) | CBox(_) | CSwap(_, _) => 1
    CSeq(f, g) | CPar(f, g) => 1 + circuit_size(f) + circuit_size(g)
    CTrace(_, body) => 1 + circuit_size(body)
  }
}

///|
/// 線路作用於向量之乘加估算（最優 Kronecker 分階收縮 FLOPs 模型）。
pub fn circuit_flops(c : Circuit) -> Int32 {
  match c {
    CWire(_) | CSwap(_, _) => 0
    CBox(op) => op.inn * op.out
    CSeq(f, g) => circuit_flops(f) + circuit_flops(g)
    CPar(f, g) => {
      let (fi, fo) = circuit_shape(f)
      let (gi, go) = circuit_shape(g)
      let ff = circuit_flops(f)
      let fg = circuit_flops(g)
      // 兩種合法分階收縮 (f⊗I_go)∘(I_fi⊗g) 與 (I_fo⊗g)∘(f⊗I_gi) 取較省者
      let opt1 = fi * fg + go * ff
      let opt2 = gi * ff + fo * fg
      if opt1 < opt2 {
        opt1
      } else {
        opt2
      }
    }
    CTrace(x, body) => x * circuit_flops(body)
  }
}

///|
/// 範疇1 `@edsl_low.Expr` → 範疇5 `Circuit` 編譯函子（Cat 1 ↔ Cat 5 橋接）：
/// 所有馬可夫原語（含 `EDup` Δ、`EDisc` !、`EFork` ⟨f,g⟩）皆精確映為對應線路。
pub fn circuit_from_markov_expr(e : @edsl_low.Expr) -> Circuit {
  match e {
    @edsl_low.EId(n) => CWire(n)
    @edsl_low.EAtom(k) => CBox(op_from_markov(k))
    @edsl_low.EComp(f, g) =>
      CSeq(circuit_from_markov_expr(f), circuit_from_markov_expr(g))
    @edsl_low.EPar(f, g) =>
      CPar(circuit_from_markov_expr(f), circuit_from_markov_expr(g))
    @edsl_low.EFork(f, g) => {
      let (fi, _) = @edsl_low.shape(f)
      CSeq(
        CBox(op_from_markov(@markov.copy(fi))),
        CPar(circuit_from_markov_expr(f), circuit_from_markov_expr(g)),
      )
    }
    @edsl_low.EDup(n) => CBox(op_from_markov(@markov.copy(n)))
    @edsl_low.EDisc(n) => CBox(op_from_markov(@markov.discard(n)))
  }
}

///|
/// T5-circuit-5 橋接殘差：驗證範疇1表達式編譯為範疇5線路之語意完全一致。
pub fn circuit_markov_bridge_residual(e : @edsl_low.Expr) -> Double {
  let lhs = circuit_eval(circuit_from_markov_expr(e))
  let rhs = op_from_markov(@edsl_low.eval(e))
  op_max_diff(lhs, rhs)
}

///|
/// 單輪相鄰串聯因子化簡。
fn circuit_fuse_pair(a : Circuit, b : Circuit) -> Circuit? {
  match (a, b) {
    (CWire(_), x) => Some(x)
    (x, CWire(_)) => Some(x)
    (CSwap(m1, n1), CSwap(m2, n2)) if m1 == n2 && n1 == m2 =>
      Some(CWire(m1 * n1))
    (CBox(f), CBox(g)) => Some(CBox(op_compose(g, f)))
    (CPar(f1, g1), CPar(f2, g2)) => {
      let (_, f1o) = circuit_shape(f1)
      let (f2i, _) = circuit_shape(f2)
      let (_, g1o) = circuit_shape(g1)
      let (g2i, _) = circuit_shape(g2)
      if f1o == f2i && g1o == g2i {
        Some(CPar(CSeq(f1, f2), CSeq(g1, g2)))
      } else {
        None
      }
    }
    _ => None
  }
}

///|
/// 自底向上單輪代數重寫。
fn circuit_rewrite_pass(c : Circuit) -> (Circuit, Bool) {
  match c {
    CWire(_) | CBox(_) | CSwap(_, _) => (c, false)
    CPar(f, g) => {
      let (f1, cf) = circuit_rewrite_pass(f)
      let (g1, cg) = circuit_rewrite_pass(g)
      let ch = cf || cg
      match (f1, g1) {
        (CWire(m), CWire(n)) => (CWire(m * n), true)
        _ => (CPar(f1, g1), ch)
      }
    }
    CTrace(x, body) => {
      let (b1, cb) = circuit_rewrite_pass(body)
      match b1 {
        CSwap(m, n) if m == x && n == x => (CWire(x), true)
        _ if x == 1 => (b1, true)
        _ => (CTrace(x, b1), cb)
      }
    }
    CSeq(f, g) => {
      let (f1, cf) = circuit_rewrite_pass(f)
      let (g1, cg) = circuit_rewrite_pass(g)
      let ch = cf || cg
      match f1 {
        // 右結合正規化：(a; b); c -> a; (b; c)
        CSeq(a, b) => (CSeq(a, CSeq(b, g1)), true)
        _ =>
          match circuit_fuse_pair(f1, g1) {
            Some(fused) => (fused, true)
            None =>
              match g1 {
                CSeq(b, rest) =>
                  match circuit_fuse_pair(f1, b) {
                    Some(fused) => (CSeq(fused, rest), true)
                    None => (CSeq(f1, g1), ch)
                  }
                _ => (CSeq(f1, g1), ch)
              }
          }
      }
    }
  }
}

///|
/// 代數線路優化器（不動點重寫；入口先驗證型別形狀合法）：
/// 單位消除、對合消除、方塊折疊、張量融合、偏跡拉直。
pub fn circuit_optimize(c : Circuit) -> Circuit {
  let _ = circuit_shape(c)
  let mut cur = c
  let mut changed = true
  while changed {
    let (nxt, ch) = circuit_rewrite_pass(cur)
    cur = nxt
    changed = ch
  }
  cur
}

///|
/// 第一同構低秩瓶頸線路壓縮演算法（衍生自 `@markov.first_iso`；入口驗證型別形狀）：
/// 對每個原子方塊 `op`，若 `rank(op)·(inn + out) < inn·out`，自動拆解為
/// `CSeq(CBox(epi), CBox(mono))`，精確保義且嚴格減少 FLOPs。
pub fn circuit_compress_rank(c : Circuit) -> Circuit {
  let _ = circuit_shape(c)
  circuit_compress_rank_inner(c)
}

///|
fn circuit_compress_rank_inner(c : Circuit) -> Circuit {
  match c {
    CWire(_) | CSwap(_, _) => c
    CBox(op) => {
      let (mono, epi, r) = op_quot_factor(op)
      if r > 0 && r * (op.inn + op.out) < op.inn * op.out {
        CSeq(CBox(epi), CBox(mono))
      } else {
        c
      }
    }
    CSeq(f, g) =>
      CSeq(circuit_compress_rank_inner(f), circuit_compress_rank_inner(g))
    CPar(f, g) =>
      CPar(circuit_compress_rank_inner(f), circuit_compress_rank_inner(g))
    CTrace(x, body) => CTrace(x, circuit_compress_rank_inner(body))
  }
}

///|
/// ---------------- 原有序列／分層線路接口（透過 Circuit AST 統一求值）----------------
/// 序列鏈語意：ops = [f₁, f₂, ..., f_k] 表 f_k ∘ ... ∘ f₂ ∘ f₁；空陣列為 id_n。
pub fn chain_semantics(n : Int32, ops : Array[TypedOp]) -> TypedOp {
  let mut c : Circuit = CWire(n)
  for op in ops {
    c = CSeq(c, CBox(op))
  }
  circuit_eval(c)
}

///|
/// 分層線路語意：每層為並聯張量，層間串聯；空層表 id_n。
pub fn layer_semantics(n : Int32, layers : Array[Array[TypedOp]]) -> TypedOp {
  let mut c : Circuit = CWire(n)
  for layer in layers {
    if layer.length() > 0 {
      let mut lc : Circuit = CBox(layer[0])
      for i in 1..<layer.length() {
        lc = CPar(lc, CBox(layer[i]))
      }
      c = CSeq(c, lc)
    }
  }
  circuit_eval(c)
}

///|
/// T5-circuit-1 鏈結合律殘差（比較左括號、右括號與扁平鏈語意）。
pub fn fuse_rewrite_residual(
  left : Array[TypedOp],
  right : Array[TypedOp],
) -> Double {
  guard left.length() > 0 && right.length() > 0 else {
    abort("fuse_rewrite_residual: non-empty chunks required")
  }
  let n0 = left[0].inn
  let mut cl : Circuit = CWire(n0)
  for op in left {
    cl = CSeq(cl, CBox(op))
  }
  let mut cr : Circuit = CWire(right[0].inn)
  for op in right {
    cr = CSeq(cr, CBox(op))
  }
  let grouped = CSeq(cl, cr)
  let flat = circuit_optimize(grouped)
  op_max_diff(circuit_eval(grouped), circuit_eval(flat))
}

///|
/// T5-circuit-2 空線消除殘差：在位置 pos 插入單位線 id 與原鏈等值。
pub fn id_wire_residual(ops : Array[TypedOp], pos : Int32) -> Double {
  guard ops.length() > 0 && pos >= 0 && pos <= ops.length() else {
    abort("id_wire_residual: invalid pos")
  }
  let n0 = ops[0].inn
  let wire_n = if pos == ops.length() {
    ops[ops.length() - 1].out
  } else {
    ops[pos].inn
  }
  let mut orig : Circuit = CWire(n0)
  for op in ops {
    orig = CSeq(orig, CBox(op))
  }
  let mut with_id : Circuit = CWire(n0)
  for i in 0..<ops.length() {
    if i == pos {
      with_id = CSeq(with_id, CWire(wire_n))
    }
    with_id = CSeq(with_id, CBox(ops[i]))
  }
  if pos == ops.length() {
    with_id = CSeq(with_id, CWire(wire_n))
  }
  op_max_diff(circuit_eval(orig), circuit_eval(circuit_optimize(with_id)))
}
