# PROPOSAL — HCtx 層級上下文機制：創新提案（第八輪候選）

> **勘誤（2026-12-23）**：本文以 `cech_h1_dim > 0` 作為「窗口衝突證書」，此主張**不成立**。
> 函式層是鬆弛層，任意覆蓋都有 dim H⁰ = |X|、H¹ = 0；舊版會在某些覆蓋算出非零 H¹，那是
> `cech_delta0`／`cech_delta1` 的實作錯誤（同一交集的多個點被加總成一行），現已修正。
> 偵測局部截面矛盾應比對重疊處（`fn_eq`）或看 `fn_glue` 是否有解。

> **基線**（本提案於儲存點 `8d09563518227a4daf84859767d69132f7a36a2e` 實測）：
> 工具鏈 `moon 0.1.20261207`；`moon check --deny-warn` 0 錯 0 警；
> `moon test --target all` native **374/374** 全綠；`moon run cmd/main` **170/170** 定理全過。
> 語法基線核對：官方最新語言版 **v0.10.19**（2026-11-05），1.0 RC 已宣佈（編譯器穩定，
> 正式版 2027-02-18）——本提案之語法採用建議見 §8。
>
> 本文件回答四個問題：**① 創新型上下文機制、② 層級、③ 定理或算法運用、④ 動態或靜態轉換成其他形態**。

---

## 1. 現狀盤點：上下文已存在於四個載體（查閱代碼結論）

代碼中「上下文」目前分散在四個互不統一的載體中，各自帶定理但**跨載體無序結構、無充分性指標、無統一轉換介面**：

| 載體 | 檔案 | 結構 | 時間行為 | 現有定理 |
|------|------|------|----------|----------|
| **貝氏記憶** `Ctx` | `optics/residual.mbt` | `{mu: 先驗, f: 似然}` | `update(y)` 逐觀測後驗 | T2-rs-1/2（全概率復原、貝氏恆等） |
| **多詞狀態** `StateDyn` | `lm/state.mbt` | 雙時間尺度 leaky（xf 快 H=256 / xs 慢）× OpenSys 串聯 × BSR 稀疏 | 固定 ρ、ρ₂ 遞推 | T-lm-state-1..4（串聯/BSR/閉式/決定性） |
| **驚奇門控** `Ssm5` | `lm/ssm.mbt` | 動態 ρ_t × 槽庫（K=16 商表示）× L 層殘差堆疊 | 驚奇度 EMA 門控 ρ_t | T-lm-ssm-1..5（門控單調/靜態極限/退化/槽庫/零拷貝） |
| **思考快照** `Thinker` | `lm/think.mbt` | 快照堆疊 `snaps[]` + 殘差史 `r_hist` + 表面 ring | 回溯/接受/棄權 | T-lm-think-1..4（規劃/回溯/決定性/colgen） |

另有三處**層級素材**與三處**轉換素材**已備妥但未被統一：

- 層級素材：`attn/` KvRing（表面環）、`lm/decode.mbt` sheaf 滑動視窗（8 token 截面）、
  `lm/pretrain.mbt` 槽庫分區、`optics/ntf*.mbt` 譜層（bond r、幾何尾巴、tcore 打包）；
- 轉換素材：`encoding.mbt` 編碼標籤 + `recode_zero_copy`（靜態零拷貝）、
  `sheaf/perf4.mbt` BSR / `ntf_tcore` 打包（靜態物化）、`ops/coarsen.mbt` 商壓縮
  與 `lm/decode.mbt` active-set 切片（動態有界）。

**三個缺口**（本提案的動機）：
1. **無跨載體序結構**——無法回答「哪個上下文表示更資訊豐富」（Blackwell 序已存在於
   `blackwell.mbt` 但未套用到上下文層級）；
2. **無充分性指標**——NLL 有報但無 `I(下一步; 過去 | 上下文)` 這種「上下文夠不夠」的
   可執行刻度（`kproduct.mbt::mutual_info`、`blanket.mbt::blanket_cmi` 已備）；
3. **轉換各自為政**——BSR、商壓縮、切片、recode 零散，無統一「形態」概念、
   無**轉換自帶誤差憑證**、無多級轉換誤差可加性。

---

## 2. 機制：HCtx 層級上下文塔（創新型上下文機制）

**核心思想**：上下文不是一個向量，而是一座**四層塔**，層與層之間以可執行的態射連接；
每層可獨立換「形態」（表示），每次動態換形**自帶誤差憑證**；整座塔的品質以
Blackwell 序（層級間）與充分性缺口（塔對預測）雙重量測。

```moonbit
///| 層級標籤（靜態；層數是超參數，不開放擴充——用普通 enum）。
pub enum CtxLevel {
  L0Surface  // 表面：token ring / sheaf 滑動視窗
  L1Fast     // 快層：StateDyn.xf（驚奇門控 ρ_t）
  L2Slow     // 慢層：StateDyn.xs + 槽庫（K 商表示）
  L3Spectral // 譜層：NTF bond r / tcore 打包（幾何尾巴）
}

///| 形態標籤（動態集合——形態是開放的，下游可增；見 §8 extenum 說明）。
pub extenum CtxForm
extenum CtxForm += { Dense, Strided, Bsr, Tcore, Envelope, Sparse, Slots, Slice }

///| HCtx 塔（單一載體統一四層；各欄位皆為既有型別的視圖/擁有體）。
pub(all) struct HCtx {
  ring : Array[Int32]      // L0：token 環（attn.KvRing 同構）
  win  : Array[Int32]      // L0：sheaf 視窗（decode 同構，長 W）
  fast : @markov.Kernel    // L1：1×H 快狀態（StateDyn.xf 之視圖）
  slow : @markov.Kernel    // L2：1×H 慢狀態（StateDyn.xs 之視圖）
  slots : @markov.Kernel   // L2：1×K 槽質量（push_partition 之結果）
  spec : NtfLayer          // L3：譜層（σ, u, q, bond r, 尾巴 ρ）
  form : CtxForm           // 當前主形態（各層可異質，此欄記錄 L1 主形態）
  cert : Double            // 累積動態轉換憑證（§7：可加）
  surp : Double            // 上一步驚奇度（驅動門控與升降）
}
```

**三個創新點**（相對現狀）：

1. **上下文即層（Context-as-Sheaf）**：把 L0 滑動視窗升級為真正的層論對象——
   局部截面（窗口狀態）在重疊處相容則**唯一黏合**，不相容則以 **H¹ 障礙類**
   （`sheaf/cech.mbt::cech_h1_dim`）給出**衝突證書**。解碼器現有的 8-token
   滑窗檢查（`fn_restrict`/`fn_eq`）從「逐對比對」升級為「黏合＋障礙」。
2. **層級間 Blackwell 序**：定義 E_k = 「歷史 → 第 k 層上下文」的實驗核，則
   **粗層 ⪯ 細層**（存在 garbling：分區投影即馬可夫核）。高驚奇時保留細層、
   低驚奇時沿序降層壓縮——**資訊量隨驚奇度單調升降**（把 `blackwell.mbt` 的
   搜尋與 R-pin/R-rows 證偽首次套用到上下文塔）。
3. **形態轉換代數**：所有「換表示」收斂到一個介面 `hctx_morph`，分靜態（精確）
   與動態（有界）兩態，動態轉換**攜帶可執行誤差憑證且多級可加**（§7）。

---

## 3. 層級定義（層級及跨層態射）

| 層 | 載體 | 時間尺度 | 解析度 | 載入（更新） | 跨層態射 |
|----|------|----------|--------|--------------|----------|
| **L0 表面** | ring + 視窗 | 每 token | token id | 每步推入 | `gate`：tok → u（既有 `lm/embed` 軟門控） |
| **L1 快** | `fast` 1×H | ρ_t ∈ [0.02,0.25]（驚奇門控） | H=256 語意狀態 | 每步 | `π₁₂`：`@ops.mk_partition` 分區（細→粗）；`lift`（粗→細） |
| **L2 慢** | `slow` + `slots` 1×K | ρ₂=0.02、槽 EMA λ | K=16 槽 | 每步（槽）／每 M 步（慢） | `π₂₃`：對槽過渡核做 NTF 譜摘要（`ntf_fuse_geo`）；`readout`：K̂ 重建 |
| **L3 譜** | `spec`（tcore 打包） | 事件驅動（Δρ̄ 超閾／每 M 步） | bond r 模態 | 低頻 | 回投 L2（`ntf_lens` get/put） |

**驚奇度為全塔調度器**（自上而下）：
`surp = @fep.e_surprise`（L0 預測）→ 門控 ρ_t（既有 Ssm5，向下影響 L1/L2）→
**新增**：決定 L3 是否重建、決定是否動態降形（低驚奇 → 稀疏/商/切片）、
決定是否升層（高驚奇 → 細化、停用切片）。帶**遲滯帶**（hysteresis）防震盪。

**退化一致性**（採用前提——不破壞既有行為）：關閉 L2/L3、槽權 w_slot=0、
ρ 固定時，HCtx 逐步遞推與 `Ssm5`/`StateDyn` **逐位相等**（仿 T-lm-ssm-3 的
退化等價，命名 **T-hctx-0**）；只留 `fast` 時與 `Ctx.update` 貝氏路徑交換
（`Ctx` 為 L1 的先驗視圖）。這是機制可漸進落地的保險絲。

---

## 4. 定理（T-hctx-1..7；每條給可執行殘差，循本庫慣例）

### T-hctx-0 退化一致性（落地保險絲）
配置 (L2 off, L3 off, w_slot=0, ρ 固定) 時 `hctx_step` ≡ `ssm5_step` ≡ `state_step`，
逐位殘差 < 1e-15；只開貝氏視圖時 `hctx_predict` ≡ `Ctx.predict`。
*殘差*：`hctx_degenerate_residual(cfg) = max|HCtx − 既有載體|`。

### T-hctx-1 上下文層黏合（Context-as-Sheaf）
對重疊窗口 W₁=[a,b]、W₂=[b,c] 之局部上下文截面 s₁、s₂：
(i) 相容（重疊處 `fn_eq`）⟹ **唯一黏合**存在（`fn_glue` 殘差 = 0，唯一性由
    `fn_glue_unique` 機械核驗）；
(ii) 不相容 ⟹ 障礙類非零：以窗口覆蓋跑 `cech_delta0/cech_delta1`，
    `cech_h1_dim > 0` 給**衝突證書**（正例：同一 token 位置兩窗口狀態矛盾；
    負例：相容黏合 H¹ = 0）。
*推廣關係*：T4-behav-1（原始軌跡）→ 本條（**上下文狀態**為截面）。
*殘差*：`hctx_glue_residual`、`hctx_conflict_witness`。

### T-hctx-2 層級 Blackwell 序（資訊單調）
令 E_k : History → C_k 為「取第 k 層上下文」的實驗核。則對相鄰層：
**E_k ⪯ E_{k+1}**——存在馬可夫核 g 使 `E_k = g ∘ E_{k+1}`（g = 分區投影 /
槽平均 / 譜讀出，由構造給出），以 `blackwell_le` + `garbling_residual` 驗證；
**嚴格性見證**：高驚奇樣本上 `I(C_{k+1}; next) > I(C_k; next)`（`mutual_info`），
低驚奇樣本上可相等（證偽用例：打亂細層額外位元 → 序殘差 > 0 被 R-pin 識破）。
*用途*：降層 = 沿序 garbling，**資訊不增**是可執行定理而非設計假設。

### T-hctx-3 預測充分性（ε-充分刻度）
定義充分性缺口 `Δ_k = NLL(next | C_k) − NLL(next | full-window)`（計數模型，
`lm/pretrain.mbt` 機制）。則：
(i) `Δ_k ≥ 0`；(ii) **隨層單調不增** `Δ_{k+1} ≤ Δ_k`（數據處理不等式，
C_k 為 C_{k+1} 之函數）；(iii) 塔完整時 `Δ_L3 ≤ ε`。
*用途*：給「上下文夠不夠」一個可執行刻度——**選最小 k 使 Δ_k ≤ ε** 即最省層級。
*殘差*：`hctx_sufficiency_gap(k)`，與逐層 `mutual_info` 交叉核對。

### T-hctx-4 跨層兩時間尺度奴役
L1（快，α_f 隨 ρ_t）追蹤 L2 提升 `lift(slow)`（慢，α_s）：沿用 `ntf_slave` 數學——
絕熱消去界 `|f − lift(s)| ≤ (α_s/α_f)‖lift(s) − a‖_∞`、跨層 Lyapunov 單調、
吸引流形偏離 O(dt)。*創新*：奴役對象由「譜模態」換成「上下文層」，
α_f/α_t 由驚奇門控動態給出（ρ_t 已有，直接複用）。
*殘差*：`hctx_adiabatic_bound`、`hctx_lyapunov_violation`（離散修正照 30f.3 教訓：
先壓 O(dt) 再量標度）。

### T-hctx-5 靜態形態轉換保義（零拷貝/物化皆精確）
(i) **零拷貝**（Dense ⇄ Strided ⇄ ZView ⇄ Envelope，`recode_zero_copy` 改貼
    `CtxForm` 標籤）：`physical_equal` 見證 + 所有觀測（predict/surprise/e_gfe）
    殘差 **= 0**（同緩衝）；
(ii) **物化**（Dense → Bsr / Tcore / Slots，一次性佈局轉換）：
    `bsr_residual = 0`、`tcore_quad_residual < 1e-12`、槽表與稠密逐項一致。
*推廣*：T-enc-4 / T-zc-4 由「Kernel 編碼」推廣到「**上下文形態**」。

### T-hctx-6 動態形態轉換有界（憑證定理）
每個動態轉換 `hctx_morph_dyn(form′, bound)` 回傳 (新形態, 憑證 c) 且
**實際觀測差 ≤ c**（a posteriori 核驗，非先驗宣稱）：
| 轉換 | 憑證 c | 來源 |
|------|--------|------|
| 稀疏化（閾值 τ） | ‖μ − μ_sparse‖₁ ≤ τ | 閾值定義 + 歸一化 |
| 商壓縮（槽） | 預測 L¹ 差 ≤ r（粗粒化缺陷） | T5-qc-2 既有界 |
| active-set 切片 | 捕獲質量 ≥ m（`decoder_slice_mass` 既有） | 切片質量 |
| 降層（Blackwell garble） | 0 ≤ 預測差 ≤ Δ_k − Δ_{k+1} | T-hctx-3 缺口差 |
*殘差*：`hctx_cert_validity = max(0, 實際差 − c)`（必須 = 0）。

### T-hctx-7 憑證可加性（多級轉換誤差組合）
對動態轉換鏈 `f_n ∘ … ∘ f_1`：**總憑證 = Σ c_i**，且實際總差 ≤ Σ c_i
（把 T5-qc-4「商鏈缺陷可加」推廣到**任意動態形態鏈**：稀疏→商→切片→降層）。
*用途*：塔在一次推理內多次降形時，憑證欄 `cert` 遞增即可，無需重算全量差。
*殘差*：`hctx_cert_composition = max(0, 實際鏈差 − Σc_i)` = 0。

### T-hctx-8 驚奇度門控升降單調（含遲滹無環）
(i) 驚奇度 ↑ ⟹ 保留/升至更細層（層指標非降）；(ii) 低驚奇降層；
(iii) **遲滹帶下無震盪**：層切換次數 ≤ 1 + TV(surprise)/帶寬（可執行上界）。
*推廣*：T-lm-ssm-1（ρ_t 單調）→ 本條（**層選擇**單調 + 無環）。

---

## 5. 算法（對應函式簽名，MoonBit 風格）

```moonbit
/// 建塔：由既有載體組裝（零拷貝視圖為主）。
pub fn hctx_build(ring, win, dyn : StateDyn, part : Partition, spec : NtfLayer) -> HCtx

/// 一步遞推：L0 推入 → 驚奇 → 門控 ρ_t → L1/L2 更新 →（條件）L3 重建。
pub fn hctx_step(c : HCtx, tok : Int32, gc : GateCfg) -> HCtx

/// 查詢（自適應預算）：在預算內選最細可行層；回傳 (預測, 實際使用層, 憑證)。
pub fn hctx_query(c : HCtx, budget : Double) -> (@markov.Kernel, CtxLevel, Double)

/// 形態轉換（§7）：static = 零拷貝/物化（精確）；dyn = 有界 + 憑證。
pub fn hctx_morph(c : HCtx, to : CtxForm, mode : MorphMode) -> (HCtx, Double)

/// 充分性刻度（T-hctx-3）：Δ_k 與逐層 CMI。
pub fn hctx_sufficiency(c : HCtx, data : Array[Int32], k : CtxLevel) -> Double

/// 衝突證書（T-hctx-1）：滑窗截面 → H¹ 維數（0 = 可黏合）。
pub fn hctx_conflict(c : HCtx) -> Int32
```

**複雜度設計**（循本庫底層慣例）：L1 每步一次 `bsr_matvec`（既有，O(nnz)）；
L2 槽 O(H)；L3 僅事件驅動（Δρ̄ > 閾才 `ntf_fuse_geo`，攤銷 O(r·(H+K))）；
查詢 active-set 切片沿用 decode 的 125ms → 6ms 經驗。

---

## 6. 定理 → 三空間 → eDSL 落點（循「不另開範疇」慣例）

| 空間 | 算法特化 | 對應定理 | eDSL 落點（+4 → 總 107） |
|------|----------|----------|---------------------------|
| **正交** | 視窗截面正交化（窗口狀態 Gram–Schmidt 基）→ 黏合坐標 | T-hctx-1 | cat4 `e_ctx_glue`（高階 #23，`sheaf/edsl4.mbt`） |
| **對偶** | Blackwell garbling = 對偶態射（R-pin/R-rows 證偽即對偶反例） | T-hctx-2 | cat1 `e_ctx_order`（高階 #27，`edsl.mbt`） |
| **商** | 槽商 / 譜截斷 = 上下文的商形態；憑證即商缺陷 | T-hctx-3/6/7 | cat3 `e_ctx_refine`（高階 #19，`fep/edsl3.mbt`） |
| （底層） | 形態轉換引擎（recode + BSR + tcore 歸一） | T-hctx-5 | cat1 `e_ctx_morph`（**底層** #28） |

> 計數連動：`edsl_export() = 22`、`edsl4_export() = 23`、`edsl3_export() = 19`、
> 總數 T-dsl-5 103 → **107**（86 高階 + 21 底層）；`cmd/main` +8 條 → 178。

---

## 7. 動態或靜態轉換成其他形態（核心問題④的正面回答）

### 7.1 轉換格（lattice）

```
                     ┌── 靜態·零拷貝（精確，cost≈0）──────────────┐
                     │  Dense ⇄ Strided ⇄ ZView ⇄ Envelope        │  physical_equal
                     │  （recode_zero_copy 改貼 CtxForm 標籤）      │  觀測殘差 = 0
                     └────────────────────────────────────────────┘
                                │（一次性物化，語意仍精確）
                     ┌── 靜態·物化（精確，cost=一次搬運）──────────┐
                     │  Dense → Bsr（每步 matvec 提速）             │  bsr_residual = 0
                     │  Dense → Tcore（不物化 FMA、雙緩衝）         │  tcore < 1e-12
                     │  Dense → Envelope（跨範疇管線）              │  iface 零拷貝
                     └────────────────────────────────────────────┘
                                │（運行期、語意有意近似）
                     ┌── 動態·有界（近似，自帶憑證 c）─────────────┐
                     │  → Sparse（閾值 τ）        c = ‖Δμ‖₁ ≤ τ    │
                     │  → Slots（商 π）           c = 粗粒化缺陷 r  │
                     │  → Slice（active-set）     c = 1 − 捕獲質量  │
                     │  → 降層（Blackwell garble）c = Δ_k − Δ_{k+1} │
                     │  反向：→ Dense/Fine（升層，c 歸零）           │
                     └────────────────────────────────────────────┘
```

### 7.2 決策規則（何時動、何時靜）

| 條件 | 選擇 | 理由（定理支撐） |
|------|------|------------------|
| 資料要跨範疇/管線流動 | **靜態零拷貝**（Envelope 重鑄） | T-hctx-5(i)：觀測殘差精確 0，零成本 |
| 同一上下文反覆被算（每步 matvec） | **靜態物化一次**（BSR/Tcore） | 攤銷搬運；T-ntf-tcore-3 流量比 < 1 |
| 計算預算不足 / 低驚奇（穩態） | **動態降形**（稀疏/商/切片/降層） | T-hctx-6：憑證 c 可執行核驗；T-hctx-2：沿序降資訊不減不可逆損失有界 |
| 高驚奇（意外輸入） | **升層/細化**（c → 0，回到精確形態） | T-hctx-8：層選擇隨驚奇單調；寧可花算力保 fidelity |
| 一次推理內多次降形 | 遞增 `cert` 欄 | T-hctx-7：Σc_i 可加，無需重算 |
| 需要嚴格語意（定理報告/測試） | 只允許**靜態**兩態 | T-hctx-5 殘差 = 0 可斷言；動態僅進實測報告 |

### 7.3 與既有機制的對接（不重複發明）

- 靜態零拷貝 → 直接擴充 `encoding.mbt::recode_zero_copy` 支援 `CtxForm`
  （新標籤 `TAG_CTX` 或複用 TAG_STRIDED/ARENA 視形態而定）；
- 靜態物化 → `@sheaf.bsr_from_dense`、`ntf_tcore`、`push_partition` 全部既有；
- 動態有界 → 稀疏化與切片新寫（各 ~40 行），商壓縮與降層分別委派
  `@ops.e_coarsen` 與 `blackwell_le`（**單一真實來源**，循 30f.5 去重慣例）；
- 誤差憑證核驗 → 全量參考計算僅在**測試與定理報告**做（生產路徑只算 c）。

---

## 8. MoonBit 最新語法運用建議（v0.10.19 / moon 0.1.20261207 核查）

README「已核查、暫不採用」清單維持不變者照舊（`declare let` 以外的糖為避免為改而改）；
**本機制建議新採用三項**（有結構性理由，非為改而改）：

| 語法 | 版本 | 本機制用途 | 風險 |
|------|------|------------|------|
| **`extenum CtxForm`**（分拆宣告式） | v0.10.19 | 形態集合是**開放的**（下游套件可增形態不破壞匹配）——普通 enum 做不到；這正是 v0.10.19 分拆 `pub extenum E` + `extenum E += {...}` 的設計場景 | 舊合寫法 deprecated；用新分拆式即可 |
| **`#derive(Debug, Eq, Hash)` 屬性式** | v0.10.19 | `CtxLevel`/`CtxForm`/`HCtx` 的派生（測試用 `assert_eq`、快照用 `debug_inspect`，循 AGENTS.md 慣例） | 無——`moon fmt` 自動遷移 |
| **`guard` 前置條件** | 既有 | `hctx_morph`/`hctx_step` 的維度與範圍檢查（取代部分 `abort` 字串） | 軟關鍵字；僅新檔使用，不動舊檔 |

**維持不採用**（與 README 一致）：`declare let`（頂層值——本機制配置走函式返回即可）、
`reb"..."`（語料走既有 gzip 管線）、`moon prove`（實驗性——T-hctx 條目先以
可執行殘差落地，證明助手留待 1.0 後）、列表推導/`errdefer` 等糖。
**已知遷移風險照舊**：JS 後端 `Array` 佈局變更——本機制只用索引與 `length()`，不受影響。
另外核對：`Int32` 顯式寬度、`///|` block、`moon info`/`moon fmt` 收尾——全部沿用。

---

## 9. 驗證策略與落地分期

**測試**（ID 沿用定理 ID 慣例，新檔 `hctx_test.mbt` + `lm/hctx_*_test.mbt`）：
- T-hctx-0：退化逐位等價（配置掃描：L2×L3×w_slot×ρ）；
- T-hctx-1：相容黏合殘差 = 0、衝突例 H¹ > 0（正負見證對）；
- T-hctx-2：`blackwell_le` 双向 + 嚴格性 CMI 見證 + R-pin 證偽例；
- T-hctx-3：Δ_k 掃描單調 + 與 `mutual_info` 交叉核對；
- T-hctx-4：α_s/α_f 標度（照 30f.3：先壓 O(dt)）；
- T-hctx-5：零拷貝 physical_equal + 物化殘差；
- T-hctx-6/7：憑證有效性與可加性（鏈式掃描）；
- T-hctx-8：腳本化驚奇序列 → 層切換次數上界。

**閘門**：`moon check --deny-warn`、`moon fmt` diff、
`moon test --target all`（+debug/release）、`moon run cmd/main`（+8 條）。

**分期**（每期獨立可合併、測試全綠）：
1. **P1 核心 + 靜態**：`hctx.mbt`（struct/step/morph-static）+ T-hctx-0/5；
2. **P2 序與黏合**：Blackwell 層序 + sheaf 黏合/H¹ + T-hctx-1/2；
3. **P3 動態憑證**：稀疏/切片/降層 + 憑證可加 + T-hctx-6/7/8；
4. **P4 充分性與奴役**：Δ_k 刻度 + 跨層奴役 + T-hctx-3/4；
5. **P5 eDSL 與文件**：4 條語法 + 計數連動（103→107、170→178）+ README/THEORY 增補。

**評測**：`moon run lm/demo5 --release`（不需解除預訓練暫停）報告
Δ_0..Δ_3、層切換次數、累積憑證 cert、衝突證書——作為第八輪實測段。

---

## 10. 一句話總結

> 把散落在 `Ctx`／`StateDyn`／`Ssm5`／`Thinker` 的四個上下文載體統一成**四層塔**，
> 以 **Blackwell 序**量層級間資訊、以 **充分性缺口 Δ_k** 量塔的品質、以 **sheaf 黏合 +
> H¹** 量窗口衝突、以**自帶憑證的形態轉換**回答「動態還是靜態換形」——
> 靜態求精確（零拷貝/物化，殘差 = 0），動態求有界（憑證可加，Σc_i），
> 全部沿用本庫「定理 → 三空間 → eDSL → 可執行殘差」的既有方法論。
