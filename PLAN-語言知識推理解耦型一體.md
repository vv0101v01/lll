# PLAN 重構版 — 語言-知識-推理解耦型一體模型（三平面一體 · 逆天架構）

> **本文件重構自** [`PLAN-由零自主智能體-修訂二版`](../uploads/PLAN-由零自主智能體-修訂二版%20(1)%20(1).html)
> 與 [`Context.md`](../uploads/Context.md)（HCtx v2 雙向光學主動推論版），
> 並以儲存點 `8d09563518227a4daf84859767d69132f7a36a2e`（第七部份）之**實測基線**取代舊斷言。
>
> **實測基線（2026-12-21）**：`moon 0.1.20261207`；`moon check --deny-warn` 0 錯 0 警；
> `moon test --target all` **375/375** 全綠；`moon run cmd/main` **170/170** 定理全過；
> eDSL **103**（83 高階 + 20 底層，T-dsl-5）；45 層堆疊（T-layer-1）、注意力五格（T-att-1）在案。
> 語言基線：MoonBit **v0.10.19**（1.0 RC 已宣佈，正式版 2027-02-18）。
>
> **一句話**：把舊 PLAN 的「三層分工」升級為**三平面解耦（𝔏 語言 / 𝔎 知識 / ℜ 推理）**，
> 以 **HCtx 四層上下文塔**為共享骨幹、以**自由能 `F`/`G(π)`** 為統一標尺、
> 以**五範疇 circulate 為心跳**、以**憑證 trace 為統一審計**——
> 解耦靠定理，不靠 API；3.35M 權重講人話、零參數裝知識、迴路深度生智慧。

---

## §0 斷言審計：舊 PLAN 何者已失效（逐項證據）

| # | 舊 PLAN 斷言／規則 | 判定 | 現行實證（代碼/實測） |
|---|---------------------|------|------------------------|
| 1 | 基底 `2a9c99b`（第五輪，93 eDSL）；附錄「全部已喺倉，基底 2a9c99b」 | **失效** | 現 HEAD `8d095635`（第七部份）；eDSL **103**（T-dsl-5：`edsl_export()=21`、`edsl3=18`、`edsl4=22`、`edsl5=19`、`ntf=5`、`ll_export()=18`）；第六／七輪模組（`ntf_tail/ntf_tcore/ntf_slave`、`lm/audit`、`lm/corpus`、`lm/pause`）2a9c99b 並無 |
| 2 | 定理 168／測試 349（README、AGENTS 同步引用之基線） | **已修復** | 實測 **170/170** 定理、**375/375** 測試（＋T-lm-corpus-3）；README L16-17/L176 與 AGENTS 計數已於 2026-12-21 語料輪同步為 375/372（wasm） |
| 3 | Brain-1 ≈ **4.7M** 非零權重（§11 M1、頁尾）；呈現／參數比 **8.5**（§7.1、§9 表） | **失效（內部矛盾）** | 同文件 §5.2 表、§9 正文、「四項修正」表均為修訂三版重算 **≈3.35M**（子片 1,048,576 + 注意力 ~502k + OpenSys ~396k + 稀疏核 ~767k + 槽庫/輸出頭 ~639k）。**模型口徑統一採 3.35M；40M 呈現口徑與 8.5/11.9 比值已按 2026-12-21 指示刪除——呈現量改由 lllsd 語料實測導出（見 `PRETRAIN-lllsd.md`）** |
| 4 | 「煤炭數行為（路徑和）」（§2 表、§2.0 第 14 層） | **術語失效** | 第六輪除錯已改「**餘代數**」；`grep 煤炭數 *.mbt` = 0（代碼已清，PLAN 文字未跟） |
| 5 | §5.1「詞嵌入唔用 V×d 大表」（因子化嵌入） | **規則未落實** | `lm/pretrain.mbt:228` 仍 `embed_new`（稠密 V×d）；`factor_embed` 未接入（審查結論一：2,097,152 vs 36,736 參數，57×）。**升級為 P2/P3 出口門**，不再是既成事實 |
| 6 | §6「語法約束……解碼時做硬遮罩——語法錯誤喺採樣前已經出局」 | **規則未落實** | `grep zdd\|grammar lm/decode.mbt` = 0——ZDD 硬遮罩**尚未接線**（`lm/grammar.mbt` 有 ZDD 文法家族 11／組合 13，但 decode 未引用）。**列 P2 出口門** |
| 7 | 「Utah 第三方過濾；Brain-2 token_ratio 未重算」 | **隨語料更新作廢** | 舊語料 en_k8（CKLA 第三方、`.gitignore` 排除）已被 **lllsd Pool A** 取代（PD＋CC BY 零 NC，可入庫）——Utah 過濾問題隨舊語料一併消失；token_ratio **已實測重算**（2026-12-21）：16k=1.0309／32k=1.0126，T=15,408,447（`PRETRAIN-lllsd.md` §3） |
| 8 | 語料 en_k8「80 本 Gutenberg、77.1MB」（root README 第五輪歷史段） | **已被取代（僅存歷史）** | 現行唯一語料底 = **lllsd Pool A**：7 主題互斥切片、恰 **101 檔、6,324,275 詞、36,495,192 bytes**（`lm/data/pool_a/`，commit `2dfbca8`，詞數已實測核對 README 一致）。en_k8/supp_pd 舊「分2池」入口（`lm/train/main.mbt:60-63`）**已於 2026-12-21 語料輪實際刪除**（train→manifest 93 檔、audit→101 檔全量） |
| 9 | 31 特殊 token、文法家族 11／組合 13、詞表 16,384 = 256+16,097+31、r ≈ 0.639、40M 呈現、預訓練暫停、45 層 3＞1＞2＞4＞5、環流 5＞4＞2＞1＞3、注意力五格 | **部分有效** | 仍有效：`special_tokens()`恰 31 個；`grammar_families()=11`；`norm_test` 斷言 `merges_for_vocab+256+31=16384`；`pause.mbt` 單一開關；T-layer-1／T-att-1 全過。**已按 2026-12-21 指示刪除：r ≈ 0.639（分母 40M 已廢）、40M 呈現口徑** |
| 10 | Context.md v2 之 `T-hctx-0..10`、`CtxCert(l1,nll)`、`CtxLens`、`G(π)` 政策 | **現行新增基線** | 納入本重構（§3/§4）；其規劃數 eDSL 103→**108**、定理 170→**180** 由本文件擴充為 108 / **186**（+T-lkri-1..6） |

**審計結論**：舊 PLAN 的**價值取向、三層分工、素材類型（自然英文／生成題／協議／自訓）、三種學習法、消融承重、不做清單**全部保留；
失效的是**基線數字（1/2/3）、一處術語（4）、兩條當成既成事實的規則（5/6）**；
**40M 呈現口徑與語料分2池已按 2026-12-21 指示刪除**，語料更新為 lllsd Pool A；
本重構將 5/6 升格為**帶定理的出口門**，將三層分工升格為**三平面架構**（§1），
預訓練全部重訂見 **[`PRETRAIN-lllsd.md`](PRETRAIN-lllsd.md)**。

---

## §1 總綱：什麼是「語言-知識-推理解耦型一體模型」

### 1.1 解耦三角（三平面各管各的載體、更新、失敗、度量）

| 平面 | 載體（存乜） | 更新規則（點郁） | 失敗模式（點死） | 度量（點知得） | 素材池 |
|------|--------------|------------------|------------------|----------------|--------|
| **𝔏 語言** | Arena Kernel 權重（**3.35M non-zero**、Double、BSR、零拷貝視圖）；**零知識事實** | ①統計閉式（cat1）②put 局部更新（cat2+3）③自然梯度校準（cat3+5） | 流暢度崩、語法錯、口語幻覺 | held-out PPL、ZDD 遮罩通過率、對話任務分 | **pool_a**（lllsd 自然英文）＋生成題流 |
| **𝔎 知識** | **零參數**：MoonBit BM25 凍結索引＋四工具沙盒；知識「來一次、用一次、**留引用**」 | 檜索 → cat4 黏合閘（H¹）→ 引用 Envelope 入上下文；**永不寫入 𝔏 權重** | 幻覺引用、矛盾證據偷渡入腦、抄答案 | 引用存在率、引用支持主張率、無答案棄權正確率 | 池 C（工具／搜尋協議軌跡） |
| **ℜ 推理** | HCtx 四層塔＋Thinker 快照堆疊＋政策 `ActivePolicy`；智慧 = **迴路深度 × 驗證嚴謹度** | `G(π)` argmin 選策（生成/搜尋/工具/換形/升層/重建/回溯）＋池 D 自訓 | 迴圈不收斂、預算爆炸、回溯死循環 | 任務成功率、充分性缺口 Δ_k、回溯效率、棄權質量 | 池 D（自訓軌跡，後段） |

**解耦三條鐵律**（可執行，見 §4 T-lkri）：
1. **𝔏 不存知識**——權重對「未見事實探針」無偏 advantage（T-lkri-1）；
2. **𝔎 不直通 𝔏**——一切知識必經**引用核 c(K)**（Blackwell 最小充分，T-lkri-2）；
3. **ℜ 不靠參數**——語言缺口由迴路補，Δ_k 隨推理輪數單調不增（T-lkri-3）。

### 1.2 一體四紐帶（點樣「解耦」而仍然「一體」）

解耦最容易死於「三個系統各講各話」。本架構用**四條紐帶**縫合，每條都有可執行定理：

| 紐帶 | 機制 | 定理 |
|------|------|------|
| **① HCtx 上下文塔**（共享骨幹） | 三平面讀寫同一座 L0–L3 塔：𝔏 寫 token 截面、𝔎 寫證據截面、ℜ 讀寫信念；邊界 `CtxLens` get/put + 精確度 `prec` | T-hctx-0..10 |
| **② 自由能統一標尺** | 感知步 `argmin F`；行動步 **同一個 `argmin G(π)`** 統籌「講唔講、查唔查、諗唔諗、換唔換形、回唔回溯」——三平面冇各自嘅閾值規則，只有一把尺 | T-hctx-10、T-lkri-4 |
| **③ circulate 心跳** | 每步 `circulate_full`（cat5→4→2→1→3）行一圈；三平面閘掛在環上，唔係外掛 middleware | T-layer-1、T-std-2 |
| **④ 憑證 trace 審計** | 每步留 `(c_l1, c_nll, H¹, colgen_gap, citation_ids)`——解耦系統嘅**守恆律**：任一平面繞過閘，鏈斷即可偵測 | T-lkri-5、T-hctx-6/7 |

### 1.3 五個「逆天」承諾（每個背後有定理，唔係口號）

1. **知識零參數**：3.35M 權重講人話，世界知識一克都唔入權重——入腦嘅每件事實必帶引用 id（T-lkri-2：引用核係 𝔎→𝔏 嘅 Blackwell 最優核，繞過即 garbling_residual > 0）。
2. **推理補償語言**：細模型嘅充分性缺口 Δ_k 由 ℜ 平面迴圈補——搜尋、回溯、驗證使缺口單調不增（T-lkri-3）；**智慧生喺迴路，唔生喺參數**。
3. **三平面同一把尺**：生成 vs 搜尋 vs 換形 vs 回溯，全部係 `G(π)` 嘅同一個 argmin（T-lkri-4，regret = 0；固定權重退化復原舊閾值規則）。
4. **每步可證偽**：186 條可執行定理 + 雙通道憑證 `(l1, nll)` + H¹ 衝突證書——**解耦架構有守恆律**（T-lkri-5：注入繞過 → 偵測率 100%）。
5. **消融即定理**：逐平面拆、逐範疇拆，對應指標**必須**退化（T-lkri-6）；拆咗無感 = 設計失敗 = 死因閘——唔係收尾嗰陣先知。

---

## §2 架構總圖

### 2.1 三平面 × 五範疇 × HCtx（Mermaid）

```mermaid
flowchart TB
  subgraph TRI["三平面（解耦：載體／更新／失敗／度量各自獨立）"]
    L["𝔏 語言平面<br/>Arena Kernel · 3.35M non-zero<br/>pool_a＋生成題 · PPL／語法"]
    K["𝔎 知識平面<br/>BM25 索引＋四工具 · 零參數<br/>池 C · 引用／棄權"]
    R["ℜ 推理平面<br/>HCtx＋Thinker＋G(π)<br/>池 D · 任務成功率"]
  end

  subgraph HCTX["HCtx 四層上下文塔（共享骨幹 · Context v2）"]
    L3["L3 譜層（最粗）NTF bond r"] --- L2["L2 慢層＋槽庫 K=16"]
    L2 --- L1["L1 快層 H=256 ρ_t"] --- L0["L0 表面 ring／視窗（最細）"]
    LENS["CtxLens get/put · prec 精確度<br/>CtxCert (l1, nll) · vfe F"]
  end

  subgraph BRAIN["五範疇大腦（一體底層 · 45 層堆疊 · circulate 心跳）"]
    C1["cat1 馬可夫核"] --- C2["cat2 光學透鏡"] --- C3["cat3 自由能"] --- C4["cat4 層論黏合"] --- C5["cat5 操作元/OpenSys"]
    PIPE["pipe circulate_full 5＞4＞2＞1＞3"]
  end

  L -->|"寫 token 截面"| LENS
  K -->|"引用閘 c(K)（T-lkri-2）<br/>H¹ 黏合証入截面"| LENS
  R <-->|"G(π) argmin 選策<br/>put·get 感知／結構行動"| LENS
  LENS <-->|"每步一圈 · 精確度加權"| BRAIN
  L ---|"ZDD 語法硬遮罩（P2 門）"| C1
  R -.->|"回溯快照 DecSnap（五範疇全狀態）"| BRAIN
```

### 2.2 新增 `brain/` 套件藍圖（舊 P1 交付，具體化）

```
brain/
  moon.pkg            # 相依：markov, optics, fep, sheaf, ops, pipe, lm, @simd
  state.mbt           # BrainState = { cat1..cat5 各域狀態, hctx : HCtx, trace : TraceBuf }
  gates.mbt           # 三平面閘：lang_gate（ZDD 遮罩）、know_gate（引用＋H¹）、reason_gate（預算＋回溯）
  loop.mbt            # step(o_t)：§2.3 單步迴路 v2（circulate + HCtx sweep + G(π)）
  snapshot.mbt        # DecSnap 升級版：五範疇全狀態 + HCtx + trace 指標一齊存
  trace.mbt           # 憑證鏈：(c_l1, cll, H¹, gap, cites) 守恆審計（T-lkri-5）
  *_test.mbt          # T-lkri-1..6、T-hctx-* 黑盒測試
```

**`BrainState` 關鍵欄位**（承接舊 P1「五範疇狀態合一」）：

```moonbit
pub(all) struct BrainState {
  cats  : FiveCats        // 五範疇域狀態（OpenSys 群、透鏡族、Fep、Site、電路）
  hctx  : HCtx            // 共享上下文塔（L0..L3 + CtxCert + prec）
  policy: ActivePolicy    // 上一步 G(π) 選定嘅政策
  trace : TraceBuf        // 憑證環形緩衝（每步一格）
  budget: Double          // 推理預算（搜尋次數、回溯深度嘅總銀包）
}
```

### 2.3 單步迴路 v2（重構舊 §3，接入 HCtx 與三平面閘）

```
o_t（token／工具結果／搜索結果）
 1. [𝔏 閘]  ZDD 語法硬遮罩：非法 token／工具語法 → 採樣前出局（P2 門，grammar→decode 接線）
 2. [HCtx]  get sweep L3→L0：先驗下傳 → 預測 pred₀、誤差 δ₀、surp = @fep.e_surprise
 3. [HCtx]  put sweep L0→L3：精確度加權貝氏／預測編碼更新；F' ≤ F（T-hctx-10(i)）
 4. [ℜ]     argmin G(π)（T-lkri-4）：
              夠料 → 生成下一 token（𝔏）
              唔夠料 → search（𝔎：query → 凍結索引 → 結果段落 cat4 黏合＋引用閘）
              要計數 → tool_call（ZDD→schema→沙盒）
              低驚奇＋預算緊 → MorphDyn 降形（憑證入 G 模糊度項）
              高驚奇 → UpgradeLayer／RebuildL3；H¹>0 或驗證不過 → Backtrack（DecSnap）
 5. [cat5]  OpenSys 按線路圖步進（心跳第一跳）；[cat4] 截面限制比對→下降黏合→G_t
 6. [trace] 寫入 (c_l1, c_nll, H¹, colgen_gap, cites)；鏈完整性自檢（T-lkri-5）
```

（次序依舊：堆疊管「邊層接邊層」（3＞1＞2＞4＞5），環流管「一步內邊個先行」（5＞4＞2＞1＞3）——兩者並存，照舊。）

---

## §3 HCtx 上下文骨幹（取自 Context.md v2，濃縮 + 掛載表）

### 3.1 塔與型別（全文件索引方向統一：L0 最細 → L3 最粗）

```moonbit
#derive(Debug, Eq, Hash)
pub enum CtxLevel { L0Surface, L1Fast, L2Slow, L3Spectral }   // L0 最細 → L3 最粗

#derive(Debug, Eq, Hash)
pub extenum CtxForm                                            // 開放形態集合（v0.10.19 分拆式）
extenum CtxForm += { Dense, Strided, Bsr, Tcore, Envelope, Sparse, Slots, Slice }

#derive(Debug, Eq)
pub(all) struct CtxCert { l1 : Double, nll : Double }          // 雙通道憑證（量綱不混用）

pub(all) struct CtxLens[S, O] {
  get  : (S) -> O        // 頂→底：先驗／預測
  put  : (S, O) -> S     // 底→頂：精確度加權誤差更新
  prec : Double          // 精確度（逆方差）
}

pub enum ActivePolicy { Stay, MorphDyn(CtxLevel, CtxForm), UpgradeLayer(CtxLevel), RebuildL3, Backtrack }

pub(all) struct HCtx {
  ring : Array[Int32]    // L0 token 環
  win  : Array[Int32]    // L0 sheaf 滑動視窗
  fast : @markov.Kernel  // L1 快狀態（StateDyn.xf 視圖）
  slow : @markov.Kernel  // L2 慢狀態
  slots: @markov.Kernel  // L2 槽質量（K=16）
  spec : NtfLayer        // L3 譜層（bond r、幾何尾巴、tcore）
  forms: Array[CtxForm]  // 逐層異質形態
  prec : Array[Double]   // 邊界精確度（L0↔L1↔L2↔L3）
  cert : CtxCert         // 累積雙通道憑證
  surp : Double          // 上步驚奇度
  vfe  : Double          // 當前變分自由能 F
}
```

### 3.2 與五範疇／三平面的掛載點

| HCtx 部件 | 掛到邊度 | 平面 |
|-----------|----------|------|
| `ring`/`win` | `attn.KvRing`、`lm/decode` sheaf 視窗（8 token 截面） | 𝔏 |
| `fast`/`slow` | `lm/state.StateDyn`（雙時間尺度 leaky × OpenSys × BSR） | 𝔏/ℜ |
| `slots` | `lm/ssm.Ssm5` 槽庫（`@ops.mk_partition`/`coarsen_kernel`） | 𝔎（段落級組織） |
| `spec` | `optics/ntf*`（自由能譜補全→正交投影→TT 儲存）＋幾何尾巴 | ℜ（粗摘要） |
| `CtxLens` 邊界 | `optics/residual.Ctx`（貝氏）、`ntf_lens` get/put | 三平面共享 |
| `cert` 進 `G(π)` | `@fep.e_gfe` 模糊度項 `λ₁c_l1 + λ₂c_nll` | ℜ |
| 黏合衝突 `H¹` | `sheaf/cech.cech_h1_dim` → `Backtrack` 委派 `lm/think.Thinker` | ℜ |

### 3.3 退化保險絲（T-hctx-0，落地前提）

關 L2/L3、`w_slot=0`、ρ 固定、精確度固定、政策鎖 `Stay` → `hctx_step ≡ ssm5_step ≡ state_step`（逐位 < 1e-15）；
僅貝氏視圖時 `hctx_predict ≡ Ctx.predict`。**任何新平面接入不得破壞此退化**。

---

## §4 定理體系（現行 170 + 新增 16 = 186）

### 4.1 現行 170 條分域（實測 `moon run cmd/main`，僅摘要）

| 域 | 條數（約） | 代表 |
|----|-----------|------|
| 公理 A1–A5 ＋ 確定性/貝氏/乘積 | ~20 | `law_*`、T-det、T-bayes、T-kp |
| 布萊克威爾／參數化／餘代數／預層／毯 | ~15 | T-bl、T-par、T-co、T-pf、T-ca |
| 底層 zero-copy／重寫／編碼 | ~10 | T-zc、T-rw、T-enc |
| 第一同構三特化／因果／弦樹超圖／商壓縮 | 15 | T-lin、T-cf、T4-ch/jt/hg、T5-qc |
| ZDD／c-component／列生成 | 8 | T-zdd、T-cc、T-cg |
| **NTF 全家（六／七輪）** | ~30 | T-ntf-1..10、-tail-1..4、-tcore-1..4、-2ts-1..5、-lens/free/sec/sch |
| 範疇2/3/4/5 結構定理 | ~50 | T2-*、T3-*、T4-*、T5-* |
| LM 六模組＋SSM/think/online/bpebig/pause | ~40 | T-lm-* |
| eDSL 計數／45 層／五格 | 3 | T-dsl-5、T-layer-1、T-att-1 |

### 4.2 新增 A：HCtx 十一條（Context.md v2 全數納入）

`T-hctx-0`（退化保險絲，僅測試）＋ `T-hctx-1..10`（進 cmd/main）：
1 黏合 H¹ 衝突證書 · 2 Blackwell 層序（L3⪯L0）· 3 充分性缺口 Δ_k · 4 跨層兩時間尺度奴役 ·
5 靜態形態保義（零拷貝/物化）· 6 動態雙通道憑證 · 7 憑證分量可加 · 8 驚奇門控遲滯無環 ·
9 雙向光學透鏡律×貝氏交換 · 10 VFE 單調 × GFE 政策最優。

### 4.3 新增 B：三平面一體六條（本文件首創，T-lkri-1..6）

| 定理 | 陳述（可執行殘差） | 見證／證偽 |
|------|---------------------|------------|
| **T-lkri-1 語言平面純淨性** | 對 𝔏 權重跑「未見事實探針」（池 C 引用過、池 A/B 未現之事實問句）：`NLL(𝔏) − NLL(先驗基線) < ε`；且斷 𝔎（拔 search）後語言 PPL 變化 < ε′ | 探針集由池 C 事項與池 A/B 語料差集機械生成；**證偽**：把事實混入池 A 重訓 → 殘差爆 → 證明探針有效 |
| **T-lkri-2 引用核 Blackwell 最優** | 𝔎 事項 K → 引用核 c(K) → 𝔏 所見。繞過 c 之通道 `garbling_residual > 0`；c 為 𝔎→𝔏 於 Blackwell 序下最優核（R-pin 證偽：無更小核） | trace 無引用主張率 = 0；**證偽**：注入一條直通 𝔏 嘅知識旁路 → 鏈斷被 T-lkri-5 偵測 |
| **T-lkri-3 推理補償單調** | `Δ(𝔏) ≥ Δ(𝔏+ℜ_1) ≥ Δ(𝔏+ℜ_2)…`：每輪 think／搜尋使充分性缺口不增；ℜ 關閉時取等 | `lkri_gap_monotone = max(0, Δ_{r+1} − Δ_r)` = 0；與 T-hctx-3 同一 Δ_k 刻度 |
| **T-lkri-4 三平面政策一致性** | `hctx_act` 之 `argmin G(π)` 覆蓋 {生成, search, tool, MorphDyn, UpgradeLayer, RebuildL3, Backtrack}；固定權重＋成本時逐點復原舊閾值規則（交接 T-hctx-10(iii)）；`gfe_regret = 0` | 注入憑證懲罰 λ₁ → 政策由 Stay 翻 MorphDyn（憑證確實影響決策） |
| **T-lkri-5 憑證鏈守恆** | 一步 trace `(c_l1, c_nll, H¹, gap, cites)` 任一平面繞過閘 → 鏡斷可偵測：注入繞過 → **偵測率 100%**；合法路徑鏈完整率 100% | `lkri_trace_integrity`；與 T-hctx-6/7 憑證算術交閉環 |
| **T-lkri-6 消融承重（死因閘）** | 逐平面消融（𝔏 斷 put／𝔎 斷 search／ℜ 鎖 Stay）＋逐範疇消融（舊 §13 五項）→ 對應指標**必退化**：PPL↑、引用支持率↓、任務成功率↓ | 任一拆咗無感 → **設計失敗**，返工該平面承重方式，唔係收尾 |

### 4.4 eDSL 落點（103 → 108；T-dsl-5 連動）

沿 Context §7（不另開範疇）：cat4 `e_ctx_glue`（#23）· cat1 `e_ctx_order`（#27）·
cat1 `e_ctx_optic`（#28）· cat3 `e_ctx_refine`（#20）· cat1 `e_ctx_morph`（底層 #29）。
**三平面閘不另立語法**——由 `e_ctx_*` 組合表達（閘係基建，唔係數學結構）。
計數：`edsl_export 21→24`、`edsl4 22→23`、`edsl3 18→19`，總 **108（88 高階 + 20 底層）**；
定理 **170 → 186**（+10 進報告 +6 進報告；T-hctx-0 僅測試）；測試 **375 → ≥392**。

---

## §5 語料與素材（2026-12-21 更新：lllsd 取代舊語料；40M 與分2池已刪）

### 5.1 語料（更新後唯一底座）

**唯一語料底 = lllsd Pool A**（已接入 `lm/data/pool_a/`，來源 commit `2dfbca8`）：

| 主題（互不重疊，每篇恰一次） | 檔數 | 詞數 | bytes |
|---|---:|---:|---:|
| 01 分級讀本與短篇故事 | 13 | 564,992 | 3,101,280 |
| 02 自然觀察與植物學 | 13 | 1,050,268 | 5,849,586 |
| 03 問答與 How-To 手冊 | 5 | 600,481 | 3,410,107 |
| 04 文法修辭與寫作 | 25 | 2,373,364 | 13,819,196 |
| 05 數學代數與微積分 | 12 | 403,332 | 2,397,227 |
| 06 化學物理原子科學 | 16 | 1,297,066 | 7,715,324 |
| 07 CC BY 現代寫作 | 17 | 34,772 | 202,472 |
| **合計（實測＝README）** | **101** | **6,324,275** | **36,495,192** |

- 授權：PD 84 篇 + CC BY 3.0 13 篇 + CC BY 4.0 4 篇，**零 NC/SA/ND**——可入庫（舊 en_k8 CKLA 不可 commit 問題隨語料更新消失）；署名鏈見 `pool_a/LICENSE_NOTICE.md`＋`MANIFEST.json`。
- **已刪除**：① 40M 呈現口徑（A 24M+B 12M+C 4M 絕對配比）；② 語料分2池（`en_k8.txt.gz + supp_pd_science.txt.gz`，`lm/train/main.mbt:60-63` 硬編碼入口）；③ 衍生比值 r≈0.639、8.5、11.9。
- **新口徑（導出式，不設絕對數）**：呈現量 = **T × E**，T = 新語料經 normalize+BPE(16,384) 之實測詞元數（**實測已鎖定 15,408,447**，2026-12-21 `lm/audit`，見 `PRETRAIN-lllsd.md` §3），E ∈ [2,4]（epochs 鐵律保留，由 held-out NLL 平台期決定）。
- 側流（生成題／協議軌跡）改**比例制**：B ≤ 0.5×(T×E)、C ≤ 0.15×(T×E)，P1 實測後鎖比例。
- 完整規格、切分、分詞重訓、探針、所需事項清單 → **[`PRETRAIN-lllsd.md`](PRETRAIN-lllsd.md)**。

### 5.2 素材類型 → 三平面（比例制，無絕對數）

| 流 | 平面 | 學乜 | 處理（全 MoonBit） | 量（2026-12-21 口徑） |
|----|------|------|---------------------|------------------------|
| **pool_a 自然英文**（101 檔） | 𝔏 | 流暢度、對話、指令語氣 | `load_texts` manifest 序串接（已實現，保留大小寫）；文件級切分 93/8 已鎖定 | **T×E**（導出，T=15.41M 實測） |
| **生成題流**（五範疇英數，即場生成） | 𝔏+ℜ | 英⇄方程⇄JSON、因果敘事、多源一致、程序步驟 | 五生成器 seed 決定；答案引擎計 | **≤ 0.5×(T×E)** |
| **協議流**（工具／搜尋軌跡） | 𝔎 | 寫 query、讀 snippet、引用、知停手 | 凍結 BM25（pool_a 為底）＋四工具沙盒；`<information>` mask 語言預測但照做黏合 | **≤ 0.15×(T×E)** |
| **自訓流**（P4 起） | ℜ | 錯題變強 | 生成題+協議出任務 → verifier 過關入統計①+② | 每輪 held-out 無退化先入版 |

**禁知識事實目標**（T-lkri-1 前提）：pool_a 中事實句只作語言流暢度目標；
`<information>`/`<tool_result>` 內容 mask 掉語言預測更新，但照常做感知黏合（學讀唔學抄）。

### 5.2 訓練法四式（承舊 §8，接入 HCtx put）

| 式 | 權重 | 做法 | 平面 |
|----|------|------|------|
| ① 統計閉式 | 轉移核、限制核、搭配核、偏置 | 串流充分統計＋週期解嶺（cat1） | 𝔏 |
| ② put 局部更新 | 注意力投影、嵌入合成、OpenSys B/C/D | 每步 `CtxLens.put` 精確度加權誤差 ⊗ 輸入；手寫 adjoint＋Adam（矩陣級） | 𝔏+ℜ（HCtx 邊界） |
| ③ 自然梯度／系統辨識 | 輸出頭、ΔW、OpenSys A | sypack+CG（`head2_cg_solve`/`online.mbt`）；RREF 三特化解 A 陣 | 𝔏+ℜ |
| ④ 驗證自訓 | 全部（軌跡形式） | 池 D 拒絕採樣閉環；EFE 選軌跡 | ℜ |

**吞吐閘不變**：P1 先 100 萬 token 試跑（tokens/秒、五範疇狀態記憶體），實測先鎖 **T×E 呈現量**係幾多日——數字不合格縮窗縮模組，**唔縮認證**（舊「鎖 40M 日程」口徑已刪）。

### 5.3 詞表與文法（全部代碼核實，照舊有效）

- Byte-level BPE 256 打底零 unk；Brain-1 詞表 16,384 = 256 + **16,097** merges + **31** 特殊（`norm_test` 斷言）；Brain-2 32,768。
- 31 特殊 token 含 `<|cite|></cite>`（引用標記）、`<|plan|><|verify|>`、`<|backtrack|><|abstain|>`；舊 5 平滑遷移。
- 文法家族 **11**、合法同時開啟組合 **13**，ZDD 正準形式（`lm/grammar.mbt`）——**P2 出口門：grammar→decode 硬遮罩接線**（現未接，§0 #6）。

---

## §6 45 層堆疊 × 平面標注（承舊 §2.0，不重抄全表）

- 結構照舊：40 承重（9+7+8+9+7）＋5 注意力 = 45 層；次序 **3＞1＞2＞4＞5**；逐層雙向 fwd/bwd；T-layer-1。
- **本重構只加一個標注維**：每層掛 `(平面 ∈ {𝔏, 𝔎, ℜ}, HCtx 掛載 ∈ {L0..L3, —})`——
  例：第 1–8 層（cat3 段）標 ℜ；第 18 層（格2 權重）標 𝔏；第 31 層（e_cech）標 𝔎（黏合閘所在）；
  第 37 層（格4 段落）標 𝔎↔𝔏（槽庫分層定址）；第 45 層（格3 窗口）標 ℜ（列生成定價）。
- 舊 §4.1 誠實標註**仍有效**：45 層目前係路由接線骨架，承重層未全部接入單步執行、五格由 `attend_step` 獨立呼叫——**P1 出口門**。
- NTF（`optics/ntf*`、`ntf_tail/tcore/slave`）為支援模組不計層（照舊）。

---

## §7 路線圖（合併舊 P0–P6 與 Context P1–P6 為單軌，出口門帶新計數）

| 階段 | 交付（大腦軌 ∪ HCtx 軌 ∪ 三平面軌） | 出口門 |
|------|--------------------------------------|--------|
| **P0 批覆** ✅（2026-12-21 已過） | 本重構版＋[`PRETRAIN-lllsd.md`](PRETRAIN-lllsd.md)；確認 §0 審計、3.35M 模型口徑與 lllsd 語料口徑 | **批覆記錄**：①三平面鐵律——理解正確，過；②3.35M＋T×E 導出式——過；③pool_a 主題配比／93-8 切分／36MB 入庫——過（入庫=commit）。記錄亦存 `PRETRAIN-lllsd.md` §8-E |
| **P1 接線＋HCtx 核心＋試跑** | `brain/` 骨架（BrainState、單步 v2、DecSnap、trace）＋ `hctx.mbt`（HCtx/CtxCert/`hctx_morph` 靜態 + level 參數）＋ 100 萬 token 吞吐試跑 | 每 token 五範疇全過一圈；實測 tokens/秒鎖 **T×E 總日程**；拆任一 cat 即報錯；**T-hctx-0/5 過**；trace 鏈可寫可讀 |
| **P2 素材管線＋序黏合＋三閘**【2026-12-21 進度：素材管線半程已落——分2池刪除、manifest/split 鎖定、T 實測 15.41M、探針 30/30、en_k8 殘留 4 處清零、死測試復活、README/AGENTS 計數同步；**餘**：ZDD 接線、factor_embed 接入、生成題五生成器、協議 BM25、HCtx 層序、know_gate】 | **pool_a 入庫落地**（`load_text_dir`＋`lm/train` 刪分2池入口＋`bpe_big` 重訓 16,097 merges＋T 實測＋切分 manifest＋探針腳本）；分詞 16k（31 特殊＋**grammar→decode ZDD 硬遮罩接線**）；生成題五生成器、協議凍結 BM25＋四工具；HCtx Blackwell 層序＋sheaf 黏合；`know_gate` 引用閘；**`factor_embed` 接入 pretrain（替 dense，57× 差距）** | round-trip 100%；**T 實測出數、切分快照鎖定**；生成題引擎驗算全對；協議軌跡沙盒可重播；**T-hctx-1/2 過**；decode ZDD 遮罩通過率有數；embed 參數實測 ≤ 40k 級 |
| **P3 Brain-1 訓練** | 訓練主迴圈圈①②③（可停可續 checkpoint），呈現實測導出 **T×E**；HCtx 動態憑證＋充分性 Δ_k＋奴役（T-hctx-3/4/6/7/8） | §13 M1 指標；五範疇＋三平面消融表有數（T-lkri-6 初版）；Δ_0..Δ_3 報告；憑證 (l1,nll) 分佈 |
| **P4 智能體閉環＋主動推論** | §10 閉環 v1（凍結搜尋版）：EFE 選動作、黏合閘、回溯、棄權、trace；HCtx `optic_sweep`/`hctx_act`（GFE 耦合 CtxCert）；池 D 起動 | **T-hctx-9/10、T-lkri-1..5 過**；自研任務成功率／棄權率有數；引用忠實度抽查過關；G(π) 政策分佈報告 |
| **P5 Brain-2＋eDSL/文件** | 32k 詞、~14.8M 非零、窗 512 稀疏、池 D 兩輪、live 搜尋適配器；eDSL 103→**108**、定理 170→**186**；README/AGENTS/THEORY 計數修復（349/168→374+/186、93→103→108、煤炭數→餘代數） | §13 M2 指標；`moon info && moon fmt` diff 乾淨；T-dsl-5=108、cmd/main=186 全綠；**T-lkri-6 全量消融** |
| **P6 滾雪球** | 持續自訓＋工具/索引擴充（M3） | 每輪 held-out 無退化先入版 |

**P2 雙閘係本重構最大變更**：舊 PLAN 把「ZDD 硬遮罩」當已成規則、「因子化嵌入」當設計事實——
審計證明兩者**都未接線**，故升格為帶實測的出口門（§0 #5/#6）。

---

## §8 評估：三平面分治 + 統一消融（承舊 §13 升級）

| 平面 | 驗證 | 證明乜 |
|------|------|---------|
| 𝔏 語言 | **pool_a** held-out PPL＋對話任務（指令/澄清/轉述）；ZDD 遮罩通過率 | 權重識唔識講人話（受控域）＋語法閘有效 |
| 𝔎 知識 | 凍結索引問答：答中率、引用存在率、**引用支持主張率**、無答案棄權正確率 | 知識外置真係 work（T-lkri-2 面） |
| ℜ 推理 | 生成題 held-out（新 seed/新參數）；自研任務套件（verifier）；Δ_k 曲線、回溯效率 | 學到結構定背答案；推理補償有數（T-lkri-3） |
| **一體** | **T-lkri-6 消融**：𝔏 斷 put／𝔎 斷 search／ℜ 鎖 Stay ＋ 五範疇五項（cat1 凍權重、cat2 斷 put、cat3 驚奇恆定、cat4 不黏合、cat5 直通） | 每個承重邊樣——**拆咗無感 = 設計失敗返工** |
| 工程 | tokens/秒、步行記憶體、checkpoint 續跑逐位一致、trace 鏡完整性注入測試（T-lkri-5） | MoonBit 單語言跑得郁、停得低、**繞唔過閘** |

---

## §9 風險、不做、死因（更新版）

**主要風險**：(1) MoonBit 吞吐未驗證（P1 試跑先知）；(2) put 局部學習台階平台期（③閉式校準兜底）；
(3) 池 B 生成器質素決定上限；(4) 五範疇接線工程量大過訓練本身；
**(5) 新增**：`G(π)` 權重 λ₁/λ₂/λ_cost 調參敏感（憑證太輕 → 降形過度；太重 → 永唔降形）——P3 以政策分佈報告兜底；
**(6) 新增**：遲滯帶寬度與 T-hctx-8 無環上界的取捨（帶窄震盪、帶寬反應慢）；
**(7) 新增**：三閘過嚴殺流暢度（ZDD/引用/黏合全開時拒答率飙）——閘各帶消融開關（沿 `attn` 消融慣例）。

**安全**：聯網結果 = untrusted observation，永過 cat4 黏合＋引用閘先入信念；system＞user＞工具結果；
沙盒限路徑限時；快權重只食已驗證上下文（池 D 閘）。

**明確唔做**（承舊＋補）：唔用 Python／唔匯出權重／唔用第一次預訓練配方／唔堆 3B tokens／唔追主流 benchmark／
唔將範疇名詞當裝飾——每個名詞要指到模組＋消融；**＋：唔把知識寫入權重（三鐵律）、
唔給三平面各自的 loss（一把尺）、唔繞過 trace 直通（守恆律）**。

**死因寫明**（承舊＋升級）：P3 消融某範疇／某平面拆咗無感 → 設計失敗重砌承重（T-lkri-6）；
五平面都承重但 M1 太差 → 縮任務域，唔加參數硬衝；
T-lkri-1 探針殘差不為零（知識漏入權重）→ **三平面解耦破產**，停 P3 返工池 A 濾除與 mask 設計。

---

## §10 MoonBit 語法基線（v0.10.19 / moon 0.1.20261207，承 Context §9）

| 採用 | 用途 | 風險 |
|------|------|------|
| 分拆式 `pub extenum CtxForm` ＋ `extenum +=` | 形態集合開放（下游增形態唔破匹配） | 用新分拆式（舊合寫 deprecated） |
| `#derive(Debug, Eq, Hash)` 屬性式 | `CtxLevel/CtxForm/CtxCert/ActivePolicy/BrainState` 派生 | 無（`moon fmt` 自動遷移） |
| `guard` 前置條件 | `hctx_morph`/`step`/三閘維度與範圍檢查 | 軟關鍵字；僅新檔 |
| `Int32` 顯式寬度、`///|` block、`moon info && moon fmt` 收尾 | 全庫慣例 | — |

維持不採用：`declare let`、`reb"..."`、`moon prove`（1.0 後再評）、列表推導等糖。
已知遷移風險：JS 後端 `Array` 佈局變更——本架構僅用索引與 `length()`，不受影響。

---

## §11 總結

> **解耦**：𝔏 語言（3.35M 權重、零知識）、𝔎 知識（零參數、必經引用核）、ℜ 推理（HCtx＋G(π)、迴路生智慧）——
> 三平面載體、更新、失敗、度量各自獨立，三條鐵律各配一條可執行定理（T-lkri-1/2/3）。
> **一體**：HCtx 四層塔共享狀態、自由能一把尺統籌一切行動、circulate 五範疇係心跳、憑證 trace 係守恆律——
> 四條紐帶各配定理（T-hctx-0..10、T-lkri-4/5），消融即定理（T-lkri-6）。
> **基線**：103 eDSL／170 定理／375 測試起步 → 108／186／≥392；
> 舊 PLAN 價值取向與素材方法論全保留，失效數字與兩條未落實規則已審計、升格為 P2 出口門。
>
> **呢個係「第一次用五範疇底層砌出識溝通（𝔏）、識查嘢（𝔎）、識推理（ℜ）、而且每步可證偽嘅完整大腦」——
> 解耦靠定理，唔靠 API；逆天之處唔係大，係細得嚟每個字都過閘。**
