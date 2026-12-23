# markov — 馬可夫範疇 · 可執行定理體系 · MoonBit

以專業、簡潔的 MoonBit 實作馬可夫範疇（Markov category）公理基底（範疇1）、
參數化態射與雙向光學／貝氏透鏡（範疇2）、自由能原理與主動推論（範疇3）、
層論黏合原理（範疇4）、操作元與線路圖及動態系統（範疇5）——共
**103 種 eDSL 語法**（cat1 21、cat2 23、cat3 18、cat4 22、cat5 19；
83 高階 + 20 底層），並從可執行計算中**推論出定理與算法**：所有定理皆有
測試與定理報告支撐。

**現況（2026-12-23）**：
`moon check --deny-warn` 0 警告 · `moon test --target all` **wasm/native 548、
wasm-gc/js 544** 全過（debug + release）· `moon run cmd/main` **242/242** 全綠。

## eDSL 一分鐘

每種語法是一個**不可變的描述值**：建構時驗證不變量，呼叫 `run` 才計算。

```moonbit
// 不變量在型別裡：Stoch 是列隨機核、Law 是分佈，不合格就 raise IllFormed
let f = @markov.Stoch(@markov.random_kernel(2, 4, 7))
let mu = @markov.Law(@markov.uniform(2))

// 主詞在第一位，可接管道；其餘參數用標籤
let post = f |> @markov.Dagger(prior=mu) |> @markov.Dagger::run

// 運算子只組出描述，不觸發計算
let net = @markov.Vars([0, 1]) | @markov.Vars([3])
let trip = @pipe.Route([Ops]) + @pipe.Route([Markov])
```

同一個值還能印出數學記號、裁決自己的主張（`Syntax::judge`），
並放進 `Array[&Syntax]` 一起稽核（`@markov.audit(@optics.gallery())`）。
設計規則與 103 種語法的決策表見 [docs/edsl.md](docs/edsl.md)。

> **修訂二版**：神經張量融合層（NTF）由範疇1 搬至範疇2（`optics/`）；
> `pipe/layers.mbt` 為 41 承重層＋5 注意力層＝46 層（2026-12-22 範疇5 品質重構增
> `behav 行為複合` 承重層，45→46）；注意力五格實作於 `attn/`。

### 46 層堆疊架構（現行 45 層 → 定 46 層）

| 項 | 45 層（舊） | **46 層（現行）** |
|---|---|---|
| 承重層 | 40（cat1–5 ＝ 9+7+8+9+7） | **41（9+7+8+9+8）** |
| 注意力層 | 5（§4 五格） | 5（不變） |
| 各範疊堆疊 | 10,9,8,10,8 | **10,9,8,10,9** |
| 變更 | — | 範疇5 新增承重層 **`behav 行為複合`**（置於 `bisim` 之後、底層引擎之前），對應 `behavior_compose` 複合律 |

結構規則（`pipe/layers.mbt` 可執行契約）：
- **次序**：依優先級 3＞1＞2＞4＞5 分段；段內先承重、後注意力；注意力層歸主範疇
  （格2→cat1、格1/格5→cat2、格4→cat4、格3→cat5），parts 複製自構成承重項。
- **接線**：每層 `fwd`／`bwd` 與相鄰層互逆（1-based 索引）；首層 `bwd=0`（外部入港）、
  末層 `fwd=0`（外部出港）；`wiring_ok()` 逐層驗證。
- **環流**：單步迴路按 5＞4＞2＞1＞3（`circulation_order()`）；`priority_blocks_ok()`
  驗證範疇分段連續。
- **驗證**：`pipe/layers_test.mbt` L1–L6（層數／分配／接線／環流／層名唯一／
  注意力歸屬）。
> 歷史版本之完整敘述見 [`docs/archive/README.mbt.md`](docs/archive/README.mbt.md)。

## 歷程（摘要）

七個輪次＋應用級升級＋P0–P4 路線圖＋三空間特化批次；逐版細節見
[CHANGELOG.md](CHANGELOG.md)，逐輪完整記錄見 [`docs/archive/`](docs/archive/)。

| 時期 | 里程碑 |
|---|---|
| 2026-12-12 | 初版：公理基底＋14 eDSL＋可執行定理體系；範疇2/3/4 陸續落地 |
| 2026-12-13~14 | 範疇5、五範疇接口與雙向管線、Mermaid 架構圖解 |
| 2026-12-15~16 | 第三輪 ZDD/c-component/列生成＋編碼重構；`lm/` 語言模型層與世界模擬 |
| 2026-12-17~21 | 第六/七輪 NTF＋幾何尾巴/tcore/奴役（eDSL→103）；語料入庫與授權核實 |
| 2026-12-22 | T-lkri 應用級（PR #1）、P1–P4（PR #2）、**三空間特化 14 族 ×3（cmd 186→228、測試 490→504）** |
| 2026-12-23 | **範疇5 結構重構、除錯、去重與跨範疇橋接**（消除孤島、衍生演算法、MoonBit 1.0-rc3 現代語法；cmd **228→242**、測試 **504/500→522/518**） |
| 2026-12-23 | **eDSL v2**：103 種語法改為描述值＋執行分離、不變量進型別、五範疇名錄可稽核；修 Čech 與兩個空類崩潰；測試 **522/518→548/544** |

## 五範疇總覽

| 範疇 | 套件 | 主題 | 代表定理族 |
|---|---|---|---|
| 1 馬可夫範疇 | 根 `markov/` | 公理、確定態射、資訊論、預層、編碼、ZDD | `T-det`、`T-bayes`、`T-kp`、`T-pf`、`T-dsl` |
| 2 作用範疇 | `optics/` | 雙向光學、貝氏透鏡、NTF、散度反饋 | `T2-*`、`T-ntf-*` |
| 3 自由能 | `fep/` | FEP、主動推論、Bethe、固定點、費雪 | `T3-*` |
| 4 層論 | `sheaf/` | 胞腔層、團樹、超圖、拉普拉斯 | `T4-*` |
| 5 操作元 | `ops/` | 粗粒化、列生成、商圖壓縮、管線 | `T5-*` |

輔助套件：`lm/`（語言模型層＋語料）、`pipe/`（46 層堆疊）、`attn/`（注意力五格）、
`cmd/main`（定理報告 242 項）、`world/`＋`probe/`（460-tick 模擬與診斷）。
深度查表（eDSL 目錄、檔案地圖、定理/測試清單）見 **[docs/catalog.md](docs/catalog.md)**。

## 定理體系

- **id 命名**：`T-<域>-<序號>`（如 `T-kp-6`）；**測試 id = 定理 id**；
  `cmd/main` 以 `Thm::{ id, name, ok }` 逐條執行，分隔節 `id: "——"` 僅作分區標題、
  不計入定理數（現有 15 個分隔）。
- **定理 → 三空間 → 三演算法**（沿 `linalg.mbt` 第一同構定理之三特化模板）：
  每條定理投映到**正交空間**（投影／極小）、**對偶空間**（配對／反序）、
  **商空間**（商映射／纖維分離），各得一條可執行殘差。
  - 代表：`ntf.mbt` A1 正交投影儲存／A2 對偶最優步長／A3 商映射譜截斷（T-ntf-3/6/7/8）；
  - 批次：2026-12-22 落地 **14 族 ×3 ＝ +42 條**（cmd 186→228），2026-12-23 範疇5 重構補齊
    `TypedOp`/`Traced`/`OpenSys` 三空間＋衍生演算法＋Cat 1–4 橋接 **+14 條**（cmd 228→242），
    id 對照與模組落點見 [docs/catalog.md §3.2](docs/catalog.md)。

## 快速開始

```bash
moon check --deny-warn   # 靜態檢查（0 errors / 0 warnings）
moon test --target all   # 548 項測試（黑盒 + 白盒 × 4 目標；wasm-gc/js 544）
moon run cmd/main   # 定理報告：242 項可執行定理逐條 PASS/FAIL
moon run cmd/catalog   # 語法目錄：103 種語法逐一裁決並印成 Markdown
moon run lm/audit --release --target native -- bpe16k   # P2：train-only 16k BPE 決定性重訓＋merges sha256 核對
moon run lm/audit --release --target native -- ablation  # P3：去 w_loss / 去 ZDD / 去白名單 三開關消融量測
moon run lm/train   # 預訓練已暫停 → 印出 @@PAUSED 與替代入口後退出
moon fmt      # 格式化（統一 moonfmt 排版）
```


## 工具鏈與語法基線（2026-12 核查）

本輪重新下載工具鏈並核查官方最新語法，記錄「採用／暫不採用」以免無謂改動：

- **工具鏈**：`moon 0.1.20261218` / `moonc v1.0.0-rc3+59b6157b9`（`curl -fsSL https://cli.moonbitlang.com/install/unix.sh | bash`，
  安裝於 `~/.moon`）；1.0 正式版尚未發布，此為官方 `latest`。
- **本庫採用**：標籤／可選參數、自訂建構子 `fn T::T`、抽象型別、`&Syntax` trait object、
  運算子與 `|>` 管道、`<+` 模板、`Int32` 顯式整數寬度、`///|` block 風格與 `moon fmt`、`moon check` 自動產生 `.mbti`、
  **`#derive(Eq, Debug)` 頂置衍生屬性**、**`trait` / `impl ... with fn` 顯式方法宣告**、
  **`guard ... else` 前置守衛**、**列表推導 `[for ... => ...]`**、
  `#warnings("-alert_experimental")` 與 `@simd` 之 `f64x2` V128 融合乘加（`ntf_pack`/`ntf_sched` 的執行層）。
- **暫不採用**（按需取用）：`declare let`、可擴充 `extenum`、`errdefer`、
  位元組正則 `reb"..."`、標籤區塊 `break :label v`、`moon prove`、`moon run -c`。
- **已知遷移風險**：下一版將改動 `Array` 在 JavaScript 後端的執行期佈局（本庫不依賴
  其原生陣列語意，僅用索引與 `length()`，故不受影響）。


## 公理宣告（謹慎且正確）

馬可夫範疇作為**局部可執行公理套件**宣告（非假設為全域）：

- (A1) 對稱單oidal：單位與結合、交換、重括號、張量函子性與單位；
- (A2) 每物件交換餘單oid：Δ 結合/餘交換/餘單位；
- (A3) ⊗ 相容（自然性）；
- (A4) 單位為終對象：X→1 態射唯一（皆 = `!`）；
- (A5) **不公設 copy 自然性**：FinStoch 中 f 保持 Δ ⇔ f 確定；
      隨機核（如 coin）為反例——殘差 > 0 是可計算證據。

公理總檢：`axiom_report()` 逐條 PASS（13 條），見 `standard.mbt` 與定理報告 A1–A5。


## 測試與驗證策略

- **黑盒** `*_test.mbt`：只走公開 API，共享 `check_close`/`check_kernel`（範疇1）、
  `check_close2`/`check_kernel2`（範疇2）、`close3`（範疇3）
  與 `close4`（範疇4）、`close5`（範疇5）輔助；
- **白盒** `markov_wbtest.mbt`：內部不變量（緊密 rank 打包工具、normalize、重寫輔助）；
- **定理報告** `cmd/main`：同一定理的獨立實例，逐條可執行 Bool；
- **恆真永綠審查**：斷言須由獨立路徑計算且可證偽（實測量測如
  `fuse_write_traffic`、負見證如非單射/破壞邊證偽），禁止恆等函式
  與由構造永真的比較式；
- 數值律一律手動 eps 比較（避免 `Double ==` 的 IEEE 語義，NaN ≠ NaN）。
- **NTF 專屬**：`optics/ntf_test.mbt`（T-ntf-1..10，範疇2）＋ `optics/ntf_lens_test.mbt`、
  `fep/ntf_free_test.mbt`、`sheaf/ntf_section_test.mbt`、`ops/ntf_sched_test.mbt`
  （各範疇之新語法）＋ `lm/pause_test.mbt`（暫停閘）。
  第七輪再加 `ntf_tail_test.mbt`、`ntf_tcore_test.mbt`、`ntf_slave_test.mbt`
  （T-ntf-tail-1..4、T-ntf-tcore-1..4、T-ntf-2ts-1..5，共 13 條）；
  幾何尾巴以「守恆殘差」與「幾何餘項界」雙重量測（不混用下溢界與截斷界），
  奴役標度律以 `dt` 小到 `α_f·dt ≪ 1` 才量測 `O(α_s/α_f)`。
  譜分解以 `‖Kᵀu‖` 直接量測奇異值（避免 √ 放大捨入誤差），
  δ-截斷與容量比皆以「殘差 = 0」形式核對而非僅比大小。

## 文檔導覽

| 文件 | 內容 |
|---|---|
| [README.md](README.md) | 本檔：入口、總覽、快速開始、架構圖 |
| [CHANGELOG.md](CHANGELOG.md) | 版本歷程（Keep a Changelog 格式） |
| [AGENTS.md](AGENTS.md) | 開發守則＋**文檔架構守則** |
| [docs/edsl.md](docs/edsl.md) | eDSL 設計規格：手法、規則、103 種語法決策表 |
| [docs/notation.md](docs/notation.md) | 記號、容差與命名約定 |
| [docs/catalog.md](docs/catalog.md) | 深度目錄：eDSL 表、檔案地圖、定理/測試清單 |
| [docs/theory.md](docs/theory.md) | 數學結構與可執行定理正文（原 `THEORY.md`） |
| [docs/archive/](docs/archive/) | 歷史文檔：PLAN、審核、消融、預訓練、舊 README、注腳（只勘誤、不更新） |
| `lm/README.md` | 語言模型層設計筆記（套件內） |

文檔架構的維護規則（何時更新哪一份、如何歸檔）見 [AGENTS.md](AGENTS.md)
「文檔架構守則」。

## 架構圖（Mermaid）

> 以下圖以 Mermaid 語法繪製（流程圖/ER 由 GitHub 原生渲染；C4 若渲染器未內建外掛，
> 可整段貼入 mermaid.live 或 VS Code Mermaid 外掛查看）。
> **本體邊界**：架構圖只畫系統本體（公理、五範疇結構、eDSL、接口、底層引擎、雙向管線）；
> 測試庫、定理報告、文書、CI 是驗證佐證——備妥即可，位於本體之外，不入架構圖。

### C4 上下文圖（Level 1）

```mermaid
C4Context
    title 馬可夫範疇專案 — 系統上下文
    Person(dev, "開發者", "以 MoonBit 撰寫 eDSL、結構與定理")
    Person(math, "使用者", "呼叫結構 API、經 pipe 雙向管線收發 Envelope")
    System(markov, "markov 專案", "公理基底 + 五範疇結構 + 103 eDSL + 底層引擎 / 雙向管線（系統本體）")
    System_Ext(gh, "GitHub Actions", "stable_check.yml：deny-warn / fmt / 4 target × debug+release")
    System_Ext(mbt, "MoonBit 工具鏈", "moon check / test / fmt / run")
    Rel(dev, markov, "開發與審查")
    Rel(math, markov, "使用 eDSL 與接口")
    Rel(markov, gh, "git push 觸發 CI")
    Rel(markov, mbt, "本地構建與驗證")
```

### C4 容器圖（Level 2）

```mermaid
C4Container
    title 容器圖 — 套件層（系統本體）
    Container_Boundary(c1, "markov（cat1 · 公理層）") {
        Container(core1, "公理與核心", "markov / kproduct / rewrite / zerocopy", "Kernel、張量、law_*、主序乘積編碼")
        Container(base1, "eDSL 底座", "notation / refined", "Syntax、Notation、Verdict、Stoch、Law、Vars")
        Container(edsl1, "eDSL edsl.mbt", "21 種語法", "描述值 + gallery()")
        Container(env1, "載荷 envelope.mbt", "Cat / Port / Layout", "Envelope、iface_glue ↔ iface_release")
    }
    Container_Boundary(c2, "markov/optics（cat2 · 光學）") {
        Container(opt, "光學結構", "action / coend / tambara / dynamic", "MonoOptic、DynLens、FiberLens")
        Container(ntf2, "神經張量融合 ntf*.mbt", "自由能→張量網絡", "ntf / ntf_tail / ntf_tcore / ntf_slave")
        Container(edsl2, "eDSL edsl.mbt + edsl_ntf.mbt", "23 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c3, "markov/fep（cat3 · 自由能）") {
        Container(fepc, "自由能結構", "vfe / ness / fp / bethe", "VarFree、Fep、LogTab")
        Container(edsl3, "eDSL edsl.mbt", "18 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c4, "markov/sheaf（cat4 · 層論）") {
        Container(shc, "層論結構", "descent / stalk / cech / laplacian", "Site、CellSheaf、Bsr")
        Container(edsl4, "eDSL edsl.mbt", "22 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c5, "markov/ops（cat5 · 操作元與動力系統）") {
        Container(opc, "操作元與動力系統", "typed / circuit / traced / bisim / sds", "TypedOp、OpenSys、Poly")
        Container(edsl5, "eDSL edsl.mbt", "19 種語法", "描述值 + gallery()")
    }
    Container(pipe, "markov/pipe", "雙向管線 pipeline.mbt", "Route：+ 串接、run 執行")
    Rel(edsl2, base1, "實作 Syntax")
    Rel(edsl3, base1, "實作 Syntax")
    Rel(edsl4, base1, "實作 Syntax")
    Rel(edsl5, base1, "實作 Syntax")
    Rel(pipe, env1, "Envelope", "逐站重鑄")
    Rel(pipe, opt, "Envelope", "逐站重鑄")
    Rel(pipe, fepc, "Envelope", "逐站重鑄")
    Rel(pipe, shc, "Envelope", "逐站重鑄")
    Rel(pipe, opc, "Envelope", "逐站重鑄")
```

### 實體關聯圖（ER）

```mermaid
erDiagram
    Kernel {
        Int32 rows
        Int32 cols
        Array buf "行主序 rows×cols"
    }
    Lens {
        Int32 s
        Int32 a
        Kernel get "S→A"
        Kernel put "S×A→S"
    }
    TypedOp {
        Int32 inn
        Int32 out
        Kernel m "out×inn"
    }
    OpenSys {
        Int32 ns
        Int32 ni
        Int32 no
        Array a "ns×ns"
        Array b "ns×ni"
        Array c "no×ns"
        Array d "no×ni"
    }
    Poly {
        Array arity "B(e)≥0"
    }
    Envelope {
        Port port "In(Cat) 或 External"
        Array values "主序載荷（共享緩衝）"
        Layout layout "Dense 或 Stepped"
        Int32 off
    }
    MonoOptic {
        Int32 s
        Int32 a
        Kernel get
    }
    VarFree {
        Int32 x
        Int32 y
        Kernel mu "1×X 先驗"
        Kernel o "X→Y 似然"
    }
    Fep {
        Int32 s
        Int32 o
        Int32 na
        Kernel mu
        Array likes "likes[a]:S→O"
        Kernel pref "1×O"
    }
    Poset {
        Int32 n
        Array le "i≤j"
    }
    Site {
        Poset poset
        Array covers "覆蓋族"
    }
    RestrictionSystem {
        Poset poset
        Int32 m "纖維維度"
        Array res "n×n 槽"
    }
    CellSheaf {
        Array alpha "α_e"
        Array beta "β_e"
        Array gamma "γ_e"
    }
    ZView {
        Array buf "共享底層"
        Int32 off
        Int32 len
        Int32 stride
    }
    Bsr {
        Int32 n
        Int32 bs
        Array row_ptr
        Array col_idx
        Array vals
    }
    LogTab {
        Double lo
        Double h
        Array tab "ln 網格表"
    }
    Kernel ||--o{ Lens : "get / put"
    Kernel ||--o{ VarFree : "mu / o"
    Kernel ||--o{ MonoOptic : "get"
    Kernel ||--o{ Fep : "mu / likes / pref"
    Kernel ||--o{ ZView : "零拷貝共享 buf"
    Poset ||--|| Site : "poset"
    Poset ||--|| RestrictionSystem : "poset"
    Envelope ||--|| Kernel : "iface glue↔release（markov@cat1；sheaf@cat4 為向量＋遮罩）"
    Envelope ||--|| MonoOptic : "（optics@cat2）"
    Envelope ||--|| VarFree : "（fep@cat3）"
    Envelope ||--|| TypedOp : "（ops@cat5）"
```

### 資料流圖（DFD）

```mermaid
flowchart TB
    U["外部使用者 / 外部數據"] -->|"描述值 T(...)"| ED[("eDSL 描述值<br/>五個 edsl.mbt（103 種）")]
    U -->|"Envelope(values, layout, port)"| P(("pipe 雙向管線<br/>Route.run"))
    ED -->|"run / judge"| C1
    ED -->|"run / judge"| C2
    ED -->|"run / judge"| C3
    ED -->|"run / judge"| C4
    ED -->|"run / judge"| C5
    P <-->|"glue ↔ release"| I1["markov 接口<br/>markov@cat1"]
    P <-->|"glue ↔ release"| I2["optics 接口<br/>optics@cat2"]
    P <-->|"glue ↔ release"| I3["fep 接口<br/>fep@cat3"]
    P <-->|"glue ↔ release"| I4["sheaf 接口<br/>sheaf@cat4"]
    P <-->|"glue ↔ release"| I5["ops 接口<br/>ops@cat5"]
    I1 --> C1(("cat1 計算<br/>張量·解體·貝氏"))
    I2 --> C2(("cat2 計算<br/>光學·雙自然性"))
    I3 --> C3(("cat3 計算<br/>自由能·遍歷"))
    I4 --> C4(("cat4 計算<br/>下降·切赫·層化"))
    I5 --> C5(("cat5 計算<br/>跡·互模擬·動力"))
    LOW[("底層語法 20 種<br/>重寫/零拷貝/稀疏增量/數值/快取PIM")]
    LOW -->|"加速路徑"| C1
    LOW -->|"加速路徑"| C5
    C1 --> R["殘差求值 *_residual"]
    C2 --> R
    C3 --> R
    C4 --> R
    C5 --> R
    R --> OUT["輸出：Verdict{ok, gap}<br/>≈0 成立 · >0 反例"]
    OUT -->|"結果回傳"| U
```

