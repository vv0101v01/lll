// 堆疊：41 承重層（規劃書 §2 承重欄逐項，9+7+8+9+8；範疇5 增 e_behav 行為複合）＋ 5 注意力層（§4 五格）＝ 46 層。
// 次序依優先級 3＞1＞2＞4＞5 分段：每段內先列承重層，再列該段的注意力層。
// 注意力層歸到其主範疇（格列首位）：格2→範疇1、格1／格5→範疇2、格4→範疇4、格3→範疇5。
// 每層與上下相鄰層雙向接線：fwd＝向前（get／讀），bwd＝向後（put／寫回）。
// 第 1 層 bwd＝0（外部入港），末層 fwd＝0（外部出港）。
// 單步迴路仍按 5＞4＞2＞1＞3 環流（§3），見 circulation_order()。

///|
/// 一層。kind 為「承重」或「注意力」；注意力層的 parts 複製自其構成承重項。
pub(all) struct StackLayer {
  mut index : Int32
  cat : Int32
  kind : String
  entry : String
  parts : Array[String]
  mut fwd : Int32
  mut bwd : Int32
}

///|
/// 承重項（規劃書 §2 承重欄）：(範疇, 名稱)。
/// 「煤炭數行為（路徑和）」原文疑為筆誤，待作者確認。
fn load_bearing() -> Array[(Int32, String)] {
  [
    (3, "e_vfe"),
    (3, "e_surprise"),
    (3, "e_gfe/select_g"),
    (3, "e_value"),
    (3, "e_precision"),
    (3, "e_pc"),
    (3, "e_fisher"),
    (3, "e_sypack"),
    (1, "Kernel/Dist 組合"),
    (1, "copy/discard 公理"),
    (1, "dagger 貝氏反演"),
    (1, "dis 解體"),
    (1, "kproduct 張量積"),
    (1, "煤炭數行為（路徑和）"),
    (1, "ZDD 正準形式"),
    (1, "Blackwell 序"),
    (1, "c-component 分解"),
    (2, "comp_lens"),
    (2, "ExactBayes"),
    (2, "e_bvar"),
    (2, "e_residual"),
    (2, "e_fb"),
    (2, "e_dyn"),
    (2, "e_coend"),
    (4, "site（J 公理）"),
    (4, "e_restrict"),
    (4, "e_descent"),
    (4, "e_cech"),
    (4, "e_sheafify"),
    (4, "e_laplacian"),
    (4, "e_jtree"),
    (4, "e_chord/e_hyper/e_coglue"),
    (4, "BSR 底層"),
    (5, "OpenSys"),
    (5, "e_circuit"),
    (5, "e_poly"),
    (5, "e_colgen"),
    (5, "e_coarsen"),
    (5, "e_bisim"),
    (5, "e_behav 行為複合"),
    (5, "SRAM/Tile/融合/PIM 底層引擎"),
  ]
}

///|
/// 注意力五格（規劃書 §4）：(主範疇, 名稱, 複製自哪些承重部件)。
/// 實作見 attn/attn.mbt：cell1_qkv、cell2_weights、cell3_window、cell4_segment、cell5_put。
fn attention_cells() -> Array[(Int32, String, Array[String])] {
  [
    (
      2,
      "注意力 格1 查詢／鍵／值",
      [
        "cat2 並聯透鏡（comp_lens／kproduct＋e_coend）", "cat1 投影核（Kernel matmul）",
        "cat5 OpenSys 狀態（KV 環）",
      ],
    ),
    (
      1,
      "注意力 格2 注意力權重",
      [
        "cat1 權重核（normalize_rows）", "根套件 encoding（相對位置偏置）",
      ],
    ),
    (
      5,
      "注意力 格3 窗口",
      ["cat5 列生成（e_colgen）", "cat4 窗口覆蓋（site）"],
    ),
    (
      4,
      "注意力 格4 段落級注意力",
      [
        "cat4 限制映射（pullback／restrict）", "cat5 粗化（e_coarsen）",
      ],
    ),
    (
      2,
      "注意力 格5 反向寫入 put",
      ["cat2 put（反向透鏡）", "cat3 精度（e_precision）"],
    ),
  ]
}

///|
/// 優先級次序。
pub fn priority_order() -> Array[Int32] {
  [3, 1, 2, 4, 5]
}

///|
/// 單步迴路環流次序（§3：5＞4＞2＞1＞3）。
pub fn circulation_order() -> Array[Int32] {
  [5, 4, 2, 1, 3]
}

///|
/// 建立 46 層表：依優先級段，段內承重層在前、注意力層在後，並寫入雙向鄰接。
pub fn layer_table() -> Array[StackLayer] {
  let bearing = load_bearing()
  let attn = attention_cells()
  let out : Array[StackLayer] = []
  for p in priority_order() {
    for (cat, entry) in bearing {
      if cat == p {
        out.push({
          index: 0,
          cat,
          kind: "承重",
          entry,
          parts: [],
          fwd: 0,
          bwd: 0,
        })
      }
    }
    for (cat, entry, parts) in attn {
      if cat == p {
        out.push({
          index: 0,
          cat,
          kind: "注意力",
          entry,
          parts,
          fwd: 0,
          bwd: 0,
        })
      }
    }
  }
  let n = out.length()
  for i in 0..<n {
    out[i].index = i + 1
    out[i].fwd = if i + 1 < n { i + 2 } else { 0 }
    out[i].bwd = if i > 0 { i } else { 0 }
  }
  out
}

///|
/// 層數（應為 46）。
pub fn layer_count() -> Int32 {
  layer_table().length()
}

///|
/// 承重層各範疇計數（範疇 1–5；應為 9,7,8,9,8）。
pub fn entries_per_category() -> Array[Int32] {
  count_by_cat(load_bearing().map(fn(x) { x.0 }))
}

///|
/// 注意力層數（應為 5）。
pub fn attention_count() -> Int32 {
  attention_cells().length()
}

///|
/// 全部堆疊層各範疇計數（承重＋注意力；應為 10,9,8,10,9）。
pub fn stack_per_category() -> Array[Int32] {
  count_by_cat(layer_table().map(fn(l) { l.cat }))
}

///|
fn count_by_cat(cats : Array[Int32]) -> Array[Int32] {
  let counts = [0, 0, 0, 0, 0]
  for c in cats {
    counts[c - 1] = counts[c - 1] + 1
  }
  counts
}

///|
/// 雙向接線檢查：每層 fwd／bwd 互逆；首尾只缺外部一端。
pub fn wiring_ok() -> Bool {
  let t = layer_table()
  let n = t.length()
  for i in 0..<n {
    let l = t[i]
    if l.index != i + 1 {
      return false
    }
    if i + 1 < n {
      if l.fwd != i + 2 || t[i + 1].bwd != i + 1 {
        return false
      }
    } else if l.fwd != 0 {
      return false
    }
    if i > 0 {
      if l.bwd != i || t[i - 1].fwd != i + 1 {
        return false
      }
    } else if l.bwd != 0 {
      return false
    }
  }
  true
}

///|
/// 堆疊的範疇序列是否依優先級分段連續排列（段長＝該範疇的全部堆疊層數）。
pub fn priority_blocks_ok() -> Bool {
  let t = layer_table()
  let counts = stack_per_category()
  let mut i = 0
  for p in priority_order() {
    for _k = 0; _k < counts[p - 1]; _k = _k + 1 {
      if i >= t.length() || t[i].cat != p {
        return false
      }
      i = i + 1
    }
  }
  i == t.length()
}
