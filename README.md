# markov — 馬可夫範疇 · 可執行定理體系 · MoonBit

以專業、簡潔的 MoonBit 實作馬可夫範疇（Markov category）公理基底（範疇1）、
參數化態射與雙向光學／貝氏透鏡（範疇2）、自由能原理與主動推論（範疇3）、
層論黏合原理（範疇4）、操作元與線路圖及動態系統（範疇5）——共
**133 種 eDSL 語法**（範疇1 19、範疇2 18、範疇3 15、範疇4 21、範疇5 14、跨範疇黏合 26，另底層 20），
並從可執行計算中**推論出定理與算法**：所有定理皆有
測試與定理報告支撐。

**現況（2026-12-30）**：
`moon check --deny-warn` 0 警告 · `moon test --target all` 四後端各 **493** 項全過
（debug + release）· `moon run cmd/main` **213/213** 全綠 · `moon run cmd/catalog` **133/133** 成立。

## eDSL 一分鐘

每種語法是一個**不可變的描述值**：建構時驗證不變量並預計算，`run` 只做查表與動態計算。

```moonbit
// 不變量在型別裡：Stoch 是列隨機核、Law 是分佈，不合格就 raise IllFormed
let f = @markov.Stoch(@markov.random_kernel(2, 4, 7))
let mu = @markov.Law(@markov.uniform(2))

// 主詞在第一位，可接管道；其餘參數用標籤
let post = f |> @markov.Dagger(prior=mu) |> @markov.Dagger::run

// 運算子只組出描述（建構即預計算），不呼叫 run
let net = @markov.Vars([0, 1]) | @markov.Vars([3])
```

同一個值還能印出數學記號、裁決自己的主張（`Syntax::judge`），
並放進 `Array[&Syntax]` 一起稽核（`@markov.audit(@optics.gallery())`）。
設計規則與 133 種語法的決策表見 [docs/edsl.md](docs/edsl.md)。

## 五範疇黏合：兩兩／三三／四四／五全（26 種）

五個範疇在馬可夫範疇的共同隨機通道上，以中立載荷 `Envelope` 投影出「共同邊界限制
`overlap` ＋ 局部翼 `fiber`」，再按 Čech 相容條件黏合。對 5 大範疇的全部
C(5,2) + C(5,3) + C(5,4) + C(5,5) = **26** 個子集各有一個可稽核的描述值：

```moonbit
// 兩兩、三三、四四、五全：26 個具名入口
let pair = @glue.glue_1_2()              // ⟨1 ⊞ 2⟩
let triple = @glue.glue_1_3_5()          // ⟨1 ⊞ 3 ⊞ 5⟩
let all5 = @glue.glue_1_2_3_4_5()        // ⟨1 ⊞ 2 ⊞ 3 ⊞ 4 ⊞ 5⟩

// 執行層：黏合聯合分佈、補丁限制、子覆蓋投影與協調律
let joint = all5.run()                   // μ(a) · ∏ f_c(a, b_c)
let patch = all5.patch(@markov.Sheaf)    // 限制到範疇4 的補丁
let gap = @glue.coherence_residual(all5, pair)  // G(S)|_T = G(T)
let verdict = all5.judge()               // 交集／原生／歸一／限制復原／預計算一致性
```

| 層級 | 組合數 | 入口 | 定理 |
|---|---|---|---|
| 兩兩互黏 | 10 | `glue_1_2` … `glue_4_5` | `T-glue-2` |
| 三三互黏 | 10 | `glue_1_2_3` … `glue_3_4_5` | `T-glue-3` |
| 四四互黏 | 5 | `glue_1_2_3_4` … `glue_2_3_4_5` | `T-glue-4` |
| 五大範疇全黏合 | 1 | `glue_1_2_3_4_5` | `T-glue-5` |

交集或原生不變量不一致時 `Glue::Glue(...).judge()` 回傳 `ok = false`（非零缺口），
`Glue::strict` 則以 `IllFormed(by="glue")` 拒絕建構；26 組皆由 `gallery()` 納入
`@markov.audit` 與 `cmd/catalog`。詳見 [docs/edsl.md](docs/edsl.md) §3「跨範疇黏合」。

## 不展開聯合表的推論

聯合分佈一律以局部因子表示，成本取決於圖的寬度，不是 2ⁿ：

```moonbit
// 觀測、介入、反事實是同一個函式；寬度不足時回傳夾住真值的區間
@markov.cf_query(dag, cpds, y, pin=[(20, 1)], given=[(5, 0)])

// 規則與貝氏網路合用：P(規則) 與每個節點的後驗
@markov.wmc_posterior(dag, cpds, rules=[Clause([1, 2], [4]), Clause([], [0, 3])])

// 多個來源的邊緣能否同時成立？不能時給出極小的矛盾來源
@sheaf.Contexts(margs, over=[ab, bc, ca]).run()   // Some([0, 1, 2])

// 證據互相矛盾時，最少要撤回哪些？cost 是撤回各條的代價（Contexts、GraphSheaf 同樣有修復函式）
@markov.rule_repair(n, rules, cost=trust)
@sheaf.repair_contexts(contexts, cost=trust)

// 依可信度求最小衝突共識
@sheaf.Diffuse([1], links=[
  @sheaf.Link::pin(0, [0.0], prec=[3.0]),
  @sheaf.Link::pin(0, [4.0], prec=[1.0]),
], from=[0.0]).run()                              // [1.0]
```

> 歷史版本之完整敘述見 [`docs/archive/README.mbt.md`](docs/archive/README.mbt.md)。

## 歷程（摘要）

逐版細節見
[CHANGELOG.md](CHANGELOG.md)，逐輪完整記錄見 [`docs/archive/`](docs/archive/)。

| 時期 | 里程碑 |
|---|---|
| 2026-12-12 | 初版：公理基底＋14 eDSL＋可執行定理體系；範疇2/3/4 陸續落地 |
| 2026-12-13~14 | 範疇5、五範疇接口、Mermaid 架構圖解 |
| 2026-12-15~16 | 第三輪 ZDD/c-component/列生成＋編碼重構 |
| 2026-12-17~21 | 第六/七輪 NTF＋幾何尾巴/tcore/奴役（eDSL→103） |
| 2026-12-23 | **範疇5 結構重構、除錯、去重與跨範疇橋接**（消除孤島、衍生演算法、MoonBit 1.0-rc3 現代語法） |
| 2026-12-23 | **eDSL v2**：103 種語法改為描述值＋執行分離、不變量進型別、五範疇名錄可稽核；修 Čech 執行層 |
| 2026-12-23 | **殘差與報告可信度**：NaN 不再被取大與門檻判定吞掉；定理報告、語法目錄有失敗即非零退出並納入 CI |
| 2026-12-23 | **收斂為五範疇核心**：移除五個周邊套件與 14 族 ×3 的三空間特化；CI 改用 Linux（x64、arm64）與 Windows |
| 2026-12-30 | **五範疇 26 種黏合**：新增 `glue/`（兩兩／三三／四四／五全）、`ops/iface.mbt` 補齊第五個 `Envelope` 端口；命令列定理報告 213、eDSL 133、測試 493；重新下載官方最新工具鏈核對語法。同日審查除錯去重：層論遮罩 0b1111、FEP 先驗對齊、步長單一實作、清除冗餘快取欄位 |
| 2026-12-24 | **因子化與數學修正**：`markov/`、`edsl_low/` 兩個資料夾；快學慢存、強凸譜、等變補全；推論不再展開 2ⁿ；規則推理、精度加權層擴散與最省修復（eDSL→107）；theory 章節重編為 §0–§47 |

## 五範疇總覽

| 範疇 | 套件 | 主題 | 代表定理族 |
|---|---|---|---|
| 1 馬可夫範疇 | `markov/` | 公理、確定態射、資訊論、預層、因式化推論、因果、ZDD 與規則 | `T-det`、`T-bayes`、`T-kp`、`T-pf`、`T-ve`、`T-cf`、`T-zdd`、`T-lg` |
| 2 作用範疇 | `optics/` | 雙向光學、貝氏透鏡、NTF、散度反饋 | `T2-*`、`T-ntf-*` |
| 3 自由能 | `fep/` | FEP、主動推論、Bethe、固定點、費雪 | `T3-*` |
| 4 層論 | `sheaf/` | 胞腔層、團樹、超圖、語境性、精度加權擴散 | `T4-*` |
| 5 操作元 | `ops/` | 線路圖、粗粒化、列生成、商圖壓縮 | `T5-*` |
| 跨範疇黏合 | `glue/` | 五範疇共同邊界投影與 26 種 Čech 相容黏合 | `T-glue-2..5`、`T-glue-*` |
| 底層 | `edsl_low/` | 圖重寫、零拷貝、編碼、載荷、快取、稀疏、V128、tcore、LDLᵀ | `T-rw`、`T-zc`、`T-enc`、`T-low` |

相依方向：`markov` ← `edsl_low` ← `optics` ← `fep`、`sheaf` ← `ops` ← `glue`。

可執行套件：`cmd/main`（定理報告）、`cmd/catalog`（語法目錄產生器）。
深度查表（eDSL 目錄、檔案地圖、定理/測試清單）見 **[docs/catalog.md](docs/catalog.md)**。

## 定理體系

- **id 命名**：`T-<域>-<序號>`（如 `T-kp-5`）。定理測試的標題以定理 id 開頭；
  `cmd/main` 以 `Thm::{ id, name, ok }` 逐條執行獨立實例，部分 id 是族名（如 `T3-ness`）。
  分隔節 `id: "——"` 只作分區標題，不計入定理數；有任何一條不成立，程式以非零狀態結束。
- **三空間特化**（沿 `linalg.mbt` 第一同構定理）：把定理投映到**正交空間**（投影／極小）、
  **對偶空間**（配對／反序）、**商空間**（商映射／纖維分離），各得一條可執行殘差。
  現有落點：`linalg.mbt`、`zdd.mbt`、`ccfactor.mbt`、`ops/colgen.mbt`、`optics/ntf.mbt`，
  以及範疇5 的 `TypedOp`／`Traced`／`OpenSys`（見 [docs/catalog.md](docs/catalog.md) §3.2）。

## 快速開始

```bash
moon check --deny-warn   # 靜態檢查（0 errors / 0 warnings）
moon test --target all   # 黑盒 + 白盒 × 4 目標
moon run cmd/main   # 定理報告：逐條裁決；有一條不成立即非零退出
moon run cmd/catalog   # 語法目錄：133 種語法逐一裁決並印成 Markdown
moon fmt      # 格式化（統一 moonfmt 排版）
```


## 工具鏈與語法基線（2026-12-30 重新下載核查）

2026-12-30 再次由官方 `latest` 下載並核查，`moon 0.1.20261218` / `moonc v1.0.0-rc3+59b6157b9` 仍為最新（1.0 正式版目標 2027-02-18）；本輪黏合層採用 `#derive`、`pub impl`／`pub extend` 顯式方法宣傳、`guard ... else`、列表推導、標籤／可選參數與 `///|` block 風格，記錄「採用／暫不採用」以免無謂改動：

- **工具鏈**：`moon 0.1.20261218` / `moonc v1.0.0-rc3+59b6157b9`（`curl -fsSL https://cli.moonbitlang.com/install/unix.sh | bash`，
  安裝於 `~/.moon`）；1.0 正式版尚未發布，此為官方 `latest`。
- **本庫採用**：標籤／可選參數、自訂建構子 `fn T::T`、抽象型別、`&Syntax` trait object、
  運算子與 `|>` 管道、`<+` 模板、`Int32` 顯式整數寬度、`///|` block 風格與 `moon fmt`、`moon check` 自動產生 `.mbti`、
  **`#derive(Eq, Debug)` 頂置衍生屬性**、**`trait` / `impl ... with fn` 顯式方法宣告**、
  **`guard ... else` 前置守衛**、**列表推導 `[for ... => ...]`**、
  `#warnings("-alert_experimental")` 與 `@simd` 之 `f64x2` V128 融合乘加（`edsl_low/fma.mbt`、`tcore.mbt`）。
- **暫不採用**（按需取用）：`declare let`、可擴充 `extenum`、`errdefer`、
  位元組正則 `reb"..."`、標籤區塊 `break :label v`、`moon prove`、`moon run -c`。
- **已知遷移風險**：下一版將改動 `Array` 在 JavaScript 後端的執行期佈局（本庫不依賴
  其原生陣列語意，僅用索引與 `length()`，故不受影響）。


## 公理宣告（謹慎且正確）

馬可夫範疇作為**局部可執行公理套件**宣告（非假設為全域）：

- (A1) 對稱么半：單位與結合、交換、重括號、張量函子性與單位；
- (A2) 每物件交換餘么半群：Δ 結合/餘交換/餘單位；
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
- **定理報告** `cmd/main`：同一定理的獨立實例，逐條可執行 Bool；CI 各平台都執行；
- **恆真永綠審查**：斷言須由獨立路徑計算且可證偽（實測量測如
  `fuse_write_traffic`、負見證如非單射/破壞邊證偽），禁止恆等函式
  與由構造永真的比較式；
- 數值律一律手動 eps 比較（避免 `Double ==` 的 IEEE 語義，NaN ≠ NaN）；判定寫成
  `!(誤差 <= eps)`、殘差取大用 `@markov.max_err`，NaN 才會落在失敗那一邊。
- **隨機化性質測試**：以固定種子的擬隨機輸入檢查等變性（含重根、截斷）、譜的 Lipschitz 界
  （舊臨界點附近）、分級病態矩陣、衝突判定與環不等式的一致性，以及任何寬度下的界都夾住真值。
- **稠密對照**：因子化算法在小規模與展開的 2ⁿ 表逐項比對；50–100 節點則以解析解或另一個
  後端核對。

## 文檔導覽

| 文件 | 內容 |
|---|---|
| [README.md](README.md) | 本檔：入口、總覽、快速開始、架構圖 |
| [CHANGELOG.md](CHANGELOG.md) | 版本歷程（Keep a Changelog 格式） |
| [AGENTS.md](AGENTS.md) | 開發守則＋**文檔架構守則** |
| [docs/edsl.md](docs/edsl.md) | eDSL 設計規格：手法、規則、133 種語法決策表（含 26 種跨範疇黏合） |
| [docs/notation.md](docs/notation.md) | 記號、容差與命名約定 |
| [docs/catalog.md](docs/catalog.md) | 深度目錄：eDSL 表、檔案地圖、定理/測試清單 |
| [docs/theory.md](docs/theory.md) | 數學結構與可執行定理正文（原 `THEORY.md`） |
| [docs/archive/](docs/archive/) | 歷史文檔：規劃、提案、審核、舊 README、注腳（只勘誤、不更新） |

文檔架構的維護規則（何時更新哪一份、如何歸檔）見 [AGENTS.md](AGENTS.md)
「文檔架構守則」。

## 架構圖（Mermaid）

> 以下圖以 Mermaid 語法繪製（流程圖/ER 由 GitHub 原生渲染；C4 若渲染器未內建外掛，
> 可整段貼入 mermaid.live 或 VS Code Mermaid 外掛查看）。
> **本體邊界**：架構圖只畫系統本體（公理、五範疇結構、eDSL、接口、底層引擎）；
> 測試庫、定理報告、文書、CI 是驗證佐證——備妥即可，位於本體之外，不入架構圖。

### C4 上下文圖（Level 1）

```mermaid
C4Context
    title 馬可夫範疇專案 — 系統上下文
    Person(dev, "開發者", "以 MoonBit 撰寫 eDSL、結構與定理")
    Person(math, "使用者", "呼叫結構 API、以 Envelope 收發載荷")
    System(markov, "markov 專案", "公理基底 + 五範疇結構 + 133 eDSL + 底層引擎（系統本體）")
    System_Ext(gh, "GitHub Actions", "stable_check.yml：deny-warn / fmt / 4 target × debug+release / 定理報告 / 目錄比對")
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
        Container(core1, "公理與核心", "markov / kproduct / linalg", "Kernel、張量、law_*")
        Container(inf1, "因式化推論", "potential / causal / ccfactor / zdd / logic / farkas", "sum_product、cf_query、wmc_posterior")
        Container(base1, "eDSL 底座", "notation / refined", "Syntax、Notation、Verdict、Stoch、Law、Vars")
        Container(edsl1, "eDSL edsl.mbt", "19 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c0, "markov/edsl_low（底層）") {
        Container(low0, "零拷貝與加速", "rewrite / zerocopy / encoding / fma / tcore / ldl", "ZView、TCore、Ldl")
        Container(env1, "載荷 envelope.mbt", "Port / Layout", "Envelope、iface_glue ↔ iface_release")
        Container(edsl0, "eDSL edsl.mbt", "20 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c2, "markov/optics（cat2 · 光學）") {
        Container(opt, "光學結構", "action / coend / tambara / dynamic", "MonoOptic、DynLens、FiberLens")
        Container(ntf2, "神經張量融合 ntf*.mbt", "自由能→張量網絡", "ntf / ntf_tail / ntf_slave / ntf_lens")
        Container(edsl2, "eDSL edsl.mbt + edsl_ntf.mbt", "18 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c3, "markov/fep（cat3 · 自由能）") {
        Container(fepc, "自由能結構", "vfe / ness / fp / bethe", "VarFree、Fep")
        Container(edsl3, "eDSL edsl.mbt", "15 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c4, "markov/sheaf（cat4 · 層論）") {
        Container(shc, "層論結構", "descent / vorobev / diffusion / junction", "Site、CellSheaf、GraphSheaf、Gibbs")
        Container(edsl4, "eDSL edsl.mbt", "21 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c5, "markov/ops（cat5 · 操作元與動力系統）") {
        Container(opc, "操作元與動力系統", "typed / circuit / traced / bisim / sds", "TypedOp、OpenSys、Poly")
        Container(edsl5, "eDSL edsl.mbt", "14 種語法", "描述值 + gallery()")
    }
    Container_Boundary(c6, "markov/glue（跨範疇黏合）") {
        Container(gl, "黏合執行層", "component / glue / edsl", "Component、Glue、26 種具名入口、coherence_residual")
        Container(edsl6, "eDSL edsl.mbt", "26 種語法", "描述值 + gallery()")
    }
    Rel(edsl0, base1, "實作 Syntax")
    Rel(edsl2, base1, "實作 Syntax")
    Rel(edsl3, base1, "實作 Syntax")
    Rel(edsl4, base1, "實作 Syntax")
    Rel(edsl5, base1, "實作 Syntax")
    Rel(edsl6, base1, "實作 Syntax")
    Rel(gl, env1, "五範疇共同邊界投影", "overlap / fiber")
    Rel(gl, core1, "joint / patch / project")
    Rel(ntf2, low0, "TCore、V128")
    Rel(shc, inf1, "sum_product、farkas")
    Rel(shc, low0, "LDLᵀ")
    Rel(opt, env1, "Envelope", "glue ↔ release")
    Rel(fepc, env1, "Envelope", "glue ↔ release")
    Rel(shc, env1, "Envelope", "glue ↔ release")
    Rel(opc, env1, "Envelope", "glue ↔ release")
    Rel(gl, opt, "Component::of_optics")
    Rel(gl, fepc, "Component::of_fep / VarFree::prior")
    Rel(gl, shc, "Component::of_sheaf / bell_violation")
    Rel(gl, opc, "Component::of_ops / iface_roundtrip_residual")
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
    Potential {
        Array vars "變數編號（升冪）"
        Array lo "每格下界"
        Array hi "每格上界；精確時與 lo 同一陣列"
    }
    GraphSheaf {
        Array dims "各頂點莖維數"
        Array links "Link：限制映射、精度、目標"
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
    Component {
        String cat "Cat 列舉"
        Law overlap "共同邊界 1×|A|"
        Stoch fiber "局部翼 A ⇝ B_c"
        Double native_gap "原生定理殘差"
    }
    Glue {
        Array cats "2..5 個相異範疇"
        Kernel joint "1×(|A|·∏|B_c|)"
        Int32 width
        Array strides "各翼之後的步長"
    }
    Kernel ||--o{ Component : "overlap / fiber"
    Component ||--o{ Glue : "comps（黏合族）"
    Glue ||--|| Kernel : "joint（預計算）"
    Envelope ||--o{ Component : "iface_release → overlap / fiber"
```

### 資料流圖（DFD）

```mermaid
flowchart TB
    U["外部使用者 / 外部數據"] -->|"描述值 T(...)"| ED[("eDSL 描述值<br/>七個 eDSL 入口（133 種，含 26 種黏合）")]
    U -->|"values, layout, port"| P[/"Envelope<br/>共享緩衝載荷"/]
    ED -->|"run / judge"| C1
    ED -->|"run / judge"| C2
    ED -->|"run / judge"| C3
    ED -->|"run / judge"| C4
    ED -->|"run / judge"| C5
    ED -->|"26 種黏合"| GL[("跨範疇黏合 glue/<br/>Component · Glue · Čech 相容")]
    GL -->|"overlap / fiber"| P
    GL -->|"joint / patch / project"| R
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

