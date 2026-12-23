# PROPOSAL — HCtx 層級上下文機制：雙向光學主動推論版（第八輪候選 v2）

> **勘誤（2026-12-23）**：本文以 `cech_h1_dim > 0` 作為「窗口衝突證書」，此主張**不成立**。
> 函式層是鬆弛層，任意覆蓋都有 dim H⁰ = |X|、H¹ = 0；舊版會在某些覆蓋算出非零 H¹，那是
> `cech_delta0`／`cech_delta1` 的實作錯誤（同一交集的多個點被加總成一行），現已修正。
> 偵測局部截面矛盾應比對重疊處（`fn_eq`）或看 `fn_glue` 是否有解。

> **基線**（承接儲存點 `8d09563518227a4daf84859767d69132f7a36a2e` 實測）：
> 工具鏈 `moon 0.1.20261207`；`moon check --deny-warn` 0 錯 0 警；
> `moon test --target all` native **374/374** 全綠；`moon run cmd/main` **170/170** 定理全過。
> 語法基線核對：官方最新語言版 **v0.10.19**（2026-11-05），1.0 RC 已宣佈（編譯器穩定，
> 正式版 2027-02-18）——本提案之語法採用建議見 §9。
>
> **v2 核心增補與修正**：
> 1. **新增「雙向光學主動推論」架構**（`CtxLens` 跨層 `get`/`put`、精確度加權預測誤差回傳、預期自由能 `G(π)` 驅動層級切換／動態換形／回溯），並新增 **T-hctx-9**、**T-hctx-10** 與 eDSL 語法 `e_ctx_optic`；
> 2. **統一 L0–L3 粗細索引方向**（L0 表面最細 → L3 譜層最粗），對齊 T-hctx-2/3 不等式與選層規則；
> 3. **拆解雙通道憑證 `CtxCert { l1, nll }`**，消除 L¹ 距離與 NLL（nats/bits）直接相加的量綱混用；
> 4. **`hctx_morph` 補齊 `level : CtxLevel` 參數**、`HCtx.forms` 支援逐層異質形態；修正「遲滯」錯字並對齊定理與 `cmd/main` 計數。
>
> 本文件回答五個問題：**① 創新型上下文機制、② 層級、③ 雙向光學主動推論、④ 定理或算法運用、⑤ 動態或靜態轉換成其他形態**。

---

## 1. 現狀盤點：上下文已存在於四個載體（查閱代碼結論）

代碼中「上下文」目前分散在四個互不統一的載體中，各自帶定理但**跨載體無序結構、無充分性指標、無統一轉換介面、亦無雙向主動推論閉環**：

| 載體 | 檔案 | 結構 | 時間行為 | 現有定理 |
|------|------|------|----------|----------|
| **貝氏記憶** `Ctx` | `optics/residual.mbt` | `{mu: 先驗, f: 似然}` | `update(y)` 逐觀測後驗 | T2-rs-1/2（全概率復原、貝氏恆等） |
| **多詞狀態** `StateDyn` | `lm/state.mbt` | 雙時間尺度 leaky（xf 快 H=256 / xs 慢）× OpenSys 串聯 × BSR 稀疏 | 固定 ρ、ρ₂ 遞推 | T-lm-state-1..4（串聯/BSR/閉式/決定性） |
| **驚奇門控** `Ssm5` | `lm/ssm.mbt` | 動態 ρ_t × 槽庫（K=16 商表示）× L 層殘差堆疊 | 驚奇度 EMA 門控 ρ_t | T-lm-ssm-1..5（門控單調/靜態極限/退化/槽庫/零拷貝） |
| **思考快照** `Thinker` | `lm/think.mbt` | 快照堆疊 `snaps[]` + 殘差史 `r_hist` + 表面 ring | 回溯/接受/棄權 | T-lm-think-1..4（規劃/回溯/決定性/colgen） |

另有三處**層級／光學素材**與三處**轉換素材**已備妥但未被統一：

- 層級素材：`attn/` KvRing（表面環）、`lm/decode.mbt` sheaf 滑動視窗（8 token 截面）、
  `lm/pretrain.mbt` 槽庫分區、`optics/ntf*.mbt` 譜層（bond r、幾何尾巴、tcore 打包）；
- 光學與自由能素材：`optics/residual.mbt` 貝氏更新、`optics/ntf_lens` get/put 態射、
  `@fep.surprisal` 與 `@fep.g_expect`（變分／預期自由能）；
- 轉換素材：`encoding.mbt` 編碼標籤 + `recode_zero_copy`（靜態零拷貝）、
  `sheaf/perf4.mbt` BSR / `ntf_tcore` 打包（靜態物化）、`ops/coarsen.mbt` 商壓縮
  與 `lm/decode.mbt` active-set 切片（動態有界）。

**四個缺口**（本提案的動機）：
1. **無跨載體序結構**——無法回答「哪個上下文表示更資訊豐富」（Blackwell 序已存在於 `blackwell.mbt` 但未套用到上下文層級）；
2. **無充分性指標**——NLL 有報但無 `I(下一步; 過去 | 上下文)` 這類「上下文夠不夠」的可執行刻度（`kproduct.mbt::mutual_info`、`blanket.mbt::blanket_cmi` 已備）；
3. **轉換各自為政**——BSR、商壓縮、切片、recode 零散，無統一「形態」概念、無**量綱一致的誤差憑證**、無多級轉換誤差可加性；
4. **層間僅單向更新、缺乏主動推論閉環**——跨層僅做被動壓縮或驚奇閾值門控，未把層間邊界統一為帶精確度的雙向光學（`get`/`put`），亦未將「換形／升降層／回溯」納入最小化預期自由能 `G(π)` 的統一政策選擇。

---

## 2. 機制：HCtx 層級上下文塔（創新型上下文機制）

**核心思想**：上下文不是一個向量，而是一座**四層雙向光學塔**。
- **層間方向約定**（全文件統一）：**L0 表面最細 → L1 快 → L2 慢／槽 → L3 譜層最粗**。
- **雙向光學**：相鄰層由 `CtxLens` 連接——**自頂向下（`get`）**提供先驗與預測生成，**自底向上（`put`）**傳遞精確度加權的預測誤差並執行貝氏後驗更新。
- **主動推論閉環**：整座塔以**最小化變分自由能 `F`** 完成感知更新，以**最小化預期自由能 `G(π)`** 決定結構行動（升層、動態降形、重建譜層、回溯），並把動態換形憑證直接耦合進 `G(π)` 的模糊度項。

```moonbit
///| 層級標籤（靜態；L0 最細 → L3 最粗）。
#derive(Debug, Eq, Hash)
pub enum CtxLevel {
  L0Surface  // 表面（最細）：token ring / sheaf 滑動視窗
  L1Fast     // 快層：StateDyn.xf（驚奇門控 ρ_t）
  L2Slow     // 慢層：StateDyn.xs + 槽庫（K 商表示）
  L3Spectral // 譜層（最粗）：NTF bond r / tcore 打包（幾何尾巴）
}

///| 形態標籤（動態集合——形態是開放的，下游可增；見 §9 extenum 說明）。
#derive(Debug, Eq, Hash)
pub extenum CtxForm
extenum CtxForm += { Dense, Strided, Bsr, Tcore, Envelope, Sparse, Slots, Slice }

///| 雙通道動態轉換憑證（避免 L¹ 距離與 NLL 量綱混用）。
#derive(Debug, Eq)
pub(all) struct CtxCert {
  l1  : Double // 預測分佈 L¹（總變差）上界：稀疏 / 商 / 切片
  nll : Double // NLL 充分性缺口增量（nats）：降層（Blackwell garble）
}

///| 雙向光學介面（預測生成 get × 精確度加權更新 put）。
pub(all) struct CtxLens[S, O] {
  get  : (S) -> O       // 前向：高層先驗 -> 低層預測（或抽象摘要方向）
  put  : (S, O) -> S    // 反向：(當前狀態, 實際觀測/預測誤差) -> 更新後狀態
  prec : Double         // 精確度權重（precision，對應逆方差 / 置信度）
}

///| 主動推論候選政策（把結構調整與外部行動統一進 G(π)）。
#derive(Debug, Eq)
pub enum ActivePolicy {
  Stay
  MorphDyn(CtxLevel, CtxForm)
  UpgradeLayer(CtxLevel)
  RebuildL3
  Backtrack
}

///| HCtx 塔（單一載體統一四層與雙向光學狀態）。
pub(all) struct HCtx {
  ring  : Array[Int32]      // L0：token 環（attn.KvRing 同構）
  win   : Array[Int32]      // L0：sheaf 視窗（decode 同構，長 W）
  fast  : @markov.Kernel    // L1：1×H 快狀態（StateDyn.xf 之視圖）
  slow  : @markov.Kernel    // L2：1×H 慢狀態（StateDyn.xs 之視圖）
  slots : @markov.Kernel    // L2：1×K 槽質量（push_partition 之結果）
  spec  : NtfLayer          // L3：譜層（σ, u, q, bond r, 尾巴 ρ）
  forms : Array[CtxForm]    // 各層當前形態（長 4，支援異質形態）
  prec  : Array[Double]     // 各層邊界精確度權重（L0↔L1, L1↔L2, L2↔L3）
  cert  : CtxCert           // 累積雙通道動態轉換憑證（§8：分量各自可加）
  surp  : Double            // 上一步驚奇度（驅動門控與自由能估算）
  vfe   : Double            // 當前塔變分自由能 F
}
```

**四個創新點**（相對現狀）：
1. **上下文即層（Context-as-Sheaf）**：L0 滑動視窗升級為層論對象——局部截面在重疊處相容則**唯一黏合**，不相容則以 **H¹ 障礙類**（`sheaf/cech.mbt::cech_h1_dim`）給出**衝突證書**。
2. **層級間 Blackwell 序**：`E_k = 歷史 → C_k`，**粗層 ⪯ 細層**（`E_{k+1} ⪯ E_k`），降層即沿序 garbling；資訊量隨層級單調變化且可機械證偽。
3. **雙向光學主動推論**：跨層邊界統一為 `CtxLens`（`get` 先驗預測 / `put` 精確度加權更新），感知步最小化 `F`，行動／結構步最小化 `G(π)`，與 `optics/residual.mbt`、`ntf_lens`、`@fep.g_expect` 原生銜接。
4. **形態轉換代數（雙通道憑證）**：所有「換表示」收斂到 `hctx_morph(c, level, to, mode)`，靜態精確（殘差 = 0）、動態有界且區分 `(l1, nll)` 量綱可加。

---

## 3. 層級定義與雙向光學邊界

| 層 | 載體 | 時間尺度 | 解析度（細→粗） | 反向 `put`（底→頂：更新／抽象） | 前向 `get`（頂→底：先驗／預測） |
|----|------|----------|-----------------|----------------------------------|----------------------------------|
| **L0 表面** | ring + 視窗 | 每 token | token id（**最細**） | 每步推入 + 預測誤差 `δ₀` | `pred₀`：預測下一 token 分佈 |
| **L1 快** | `fast` 1×H | ρ_t ∈ [0.02, 0.25] | H=256 語意狀態 | `gate`：tok/δ₀ 精確度加權更新 `fast` | `lift₁₀`：輸出語意預測與驚奇基準 |
| **L2 慢** | `slow` + `slots` 1×K | ρ₂=0.02、槽 EMA λ | K=16 槽 | `π₁₂`：`@ops.Partition` 分區更新槽 | `lift₂₁`：慢先驗約束 L1（絕熱奴役目標） |
| **L3 譜** | `spec`（tcore 打包） | 事件驅動（Δρ̄/G 超閾） | bond r 模態（**最粗**） | `π₂₃`：對槽過渡核做 NTF 摘要（`ntf_fuse_geo`） | `readout₃₂`：譜重建回投 L2（`ntf_lens` get） |

**退化一致性**（採用前提——落地保險絲）：
關閉 L2/L3、槽權 `w_slot=0`、ρ 固定、精確度權重固定、且僅允許 `Stay` 政策時，HCtx 逐步遞推與 `Ssm5`/`StateDyn` **逐位相等**（**T-hctx-0**）；僅啟用貝氏視圖時與 `Ctx.update` 路徑交換。

---

## 4. 雙向光學主動推論（Bi-Optic Active Inference）

```
  L3 譜層 (最粗先驗)
     │ get (readout₃₂ / 譜預測)          ▲ put (π₂₃ / 譜誤差回傳)
     ▼                                  │
  L2 慢層 + 槽庫                        │
     │ get (lift₂₁ / 慢先驗)            ▲ put (π₁₂ / 分區精確度更新)
     ▼                                  │
  L1 快層 (H=256)                       │
     │ get (lift₁₀ / 預測分佈)          ▲ put (δ₀ = o − pred₀, 精確度 π₀)
     ▼                                  │
  L0 表面 (ring / sheaf 視窗) ◄── 觀測 o_t / 主動推論政策 π* = argmin G(π)
```

### 4.1 感知步（Perception：VFE 最小化）
每當新 token `o_t` 到達：
1. **前向預測（`get` sweep，L3 → L0）**：由高層先驗逐層下傳預測，計算預測分佈與預測誤差 `δ₀`、驚奇度 `surp = @fep.surprisal`。
2. **反向更新（`put` sweep，L0 → L3）**：依各邊界精確度 `prec[k]` 做精確度加權的貝氏／預測編碼更新——
   - 精確度高（信賴低層新證據）→ L1/L2 較大幅度更新（等同高學習率／大 `ρ_t`）；
   - 精確度低（高層先驗強、低層視為雜訊）→ 維持高層先驗穩定，誤差在低層吸收。
3. **變分自由能記帳**：更新 `vfe = F(s, o_t)`（準確度項 + 複雜度 KL 項），核驗 `F' ≤ F`（T-hctx-10(i)）。

### 4.2 行動與結構選擇（Action：GFE 最小化）
把原本「驚奇度超過閾值就升層／降層」的啟發式規則，升級為統一的**預期自由能**最小化：

$$G(\pi) = \underbrace{\mathrm{Risk}(\pi)}_{\text{偏離目標/預測誤差}} + \underbrace{\mathrm{Ambiguity}(\pi) + \lambda_1 c_{\mathrm{l1}}(\pi) + \lambda_2 c_{\mathrm{nll}}(\pi)}_{\text{模糊度 + 動態換形憑證代價}} + \underbrace{\lambda_{\mathrm{cost}}\,\mathrm{Cost}(\pi)}_{\text{計算預算代價}}$$

- **`MorphDyn(level, form)`**：省下 `Cost(π)`，但增加動態憑證懲罰 `λ₁·c_l1 + λ₂·c_nll`；低驚奇時 `G` 下降而自動採用稀疏／商／切片／降層。
- **`UpgradeLayer(level)`**：清空對應憑證代價，降低 `Risk`/`Ambiguity`，高驚奇時勝出。
- **`RebuildL3`**：僅當高層先驗漂移使預期 `Risk` 超過重建成本時觸發（取代硬編碼 `Δρ̄` 閾值）。
- **`Backtrack`**：當 sheaf 衝突證書 `H¹ > 0`（T-hctx-1）推高 `Ambiguity` 時，委派 `Thinker` 快照堆疊回溯。

### 4.3 憑證與主動推論的耦合價值
動態降形不再只是「省算力但不知道損失多大」，而是讓**憑證 `(c_l1, c_nll)` 直接變成主動推論的模糊度成本**——系統會在算力預算、預測準確度與結構簡潔度之間做可執行的單一目標權衡。

---

## 5. 定理（T-hctx-0..10；每條給可執行殘差，循本庫慣例）

> 計數說明：`T-hctx-0` 為退化保險絲（**僅進測試套件**）；`T-hctx-1..10` 共 **10 條**進 `cmd/main`（170 → **180**）。

### T-hctx-0 退化一致性（落地保險絲，測試限定）
配置（L2 off、L3 off、`w_slot=0`、ρ 固定、固定精確度、政策鎖定 `Stay`）時，`hctx_step` ≡ `ssm5_step` ≡ `state_step`，逐位殘差 `< 1e-15`；僅開貝氏視圖時 `hctx_predict` ≡ `Ctx.predict`。
*殘差*：`hctx_degenerate_residual(cfg) = max|HCtx − 既有載體|`。

### T-hctx-1 上下文層黏合（Context-as-Sheaf）
對重疊窗口 `W₁=[a,b]`、`W₂=[b,c]` 之局部上下文截面 `s₁`、`s₂`：
(i) 相容（重疊處 `fn_eq`）⟹ **唯一黏合**存在（`fn_glue` 殘差 = 0，`fn_glue_unique` 機械核驗）；
(ii) 不相容 ⟹ `cech_h1_dim > 0` 給出**衝突證書**（正例：同位置狀態矛盾；負例：相容黏合 `H¹ = 0`）。
*殘差*：`hctx_glue_residual`、`hctx_conflict_witness`。

### T-hctx-2 層級 Blackwell 序（資訊單調，方向統一為 L3 ⪯ L2 ⪯ L1 ⪯ L0）
令 `E_k : History → C_k` 為「取第 k 層上下文」的實驗核（L0 最細、L3 最粗）。則對相鄰層：
**`E_{k+1} ⪯ E_k`**——存在馬可夫核 `g_k` 使 `E_{k+1} = g_k ∘ E_k`（`g_k` = 分區投影 / 槽平均 / 譜讀出），以 `blackwell_le` + `garbling_residual` 驗證；
**嚴格性見證**：高驚奇樣本上 `I(C_k; next) > I(C_{k+1}; next)`（`mutual_info`），證偽用例打亂細層額外位元後被 R-pin 識破。

### T-hctx-3 預測充分性（ε-充分刻度，方向統一）
定義充分性缺口 `Δ_k = NLL(next | C_k) − NLL(next | full-window)`（計數模型，`lm/pretrain.mbt`）。在真實分佈／無過擬合前提下：
(i) `Δ_k ≥ 0`；(ii) **隨粗化單調不減** `Δ_0 ≤ Δ_1 ≤ Δ_2 ≤ Δ_3`（因 `C_{k+1}` 為 `C_k` 之函數，數據處理不等式）；(iii) **選最大 k 使 `Δ_k ≤ ε`** 即最粗且仍 ε-充分的最省層級。
*有限樣本註記*：實測計數模型若發生小幅過擬合，`Δ_k` 可能出現輕微經驗負值，報告中與理論界分列。
*殘差*：`hctx_sufficiency_gap(k)`。

### T-hctx-4 跨層兩時間尺度奴役
L1（快，α_f 隨 ρ_t 與邊界精確度）追蹤 L2 提升 `lift(slow)`（慢，α_s）：沿用 `ntf_slave` 數學——絕熱消去界 `|f − lift(s)| ≤ (α_s/α_f)‖lift(s) − a‖_∞`、跨層 Lyapunov 單調、吸引流形偏離 `O(dt)`。
*殘差*：`hctx_adiabatic_bound`、`hctx_lyapunov_violation`（先壓 `O(dt)` 再量標度）。

### T-hctx-5 靜態形態轉換保義（零拷貝／物化皆精確）
(i) **零拷貝**（Dense ⇄ Strided ⇄ ZView ⇄ Envelope，`recode_zero_copy` 改貼 `CtxForm` 標籤）：`physical_equal` 見證 + 觀測殘差 **= 0**；
(ii) **物化**（Dense → Bsr / Tcore / Slots）：`bsr_residual = 0`、`tcore_quad_residual < 1e-12`、槽表逐項一致。

### T-hctx-6 動態形態轉換有界（雙通道憑證定理）
動態轉換 `hctx_morph(c, level, to, Dyn(bound))` 回傳 `(新形態, CtxCert)`，且對測試參考核驗**實際觀測差 ≤ 對應通道憑證**：

| 轉換 | 通道 | 憑證分量 | 來源 |
|------|------|----------|------|
| 稀疏化（閾值 τ） | `l1` | `‖μ − μ_sparse‖₁ ≤ τ` | 閾值定義 + 歸一化 |
| 商壓縮（槽） | `l1` | 預測 L¹ 差 ≤ `r`（粗粒化缺陷） | T5-qc-2 既有界 |
| active-set 切片 | `l1` | `1 − 捕獲質量 ≤ 1 − m` | `decoder_slice_mass` |
| 降層（Blackwell garble） | `nll` | `0 ≤ 缺口差 ≤ Δ_{k+1} − Δ_k` | T-hctx-3 缺口差 |

*殘差*：`hctx_cert_validity = (max(0, 實際L¹差 − c.l1), max(0, 實際NLL差 − c.nll))`（在測試與定理報告中斷言 = `(0, 0)`；生產路徑免全量參考計算）。

### T-hctx-7 憑證分量可加性（多級轉換誤差組合）
對動態轉換鏈 `f_n ∘ … ∘ f_1`：**`cert_total = (Σ c_i.l1, Σ c_i.nll)`**，且實際總 L¹ 差 ≤ `Σ c_i.l1`、實際總 NLL 缺口差 ≤ `Σ c_i.nll`（各自滿足三角不等式／望眼鏡和，避免量綱混用）。
*殘差*：`hctx_cert_composition = (0, 0)`。

### T-hctx-8 驚奇度門控升降單調（含遲滯無環）
(i) 驚奇度 ↑ ⟹ 保留／升至更細層（層指標 `k` 非升）；(ii) 低驚奇降層；
(iii) **遲滯帶下無震盪**：層切換次數 `≤ 1 + TV(surprise) / 帶寬`。

### T-hctx-9 雙向光學一致性（Lens Laws × 貝氏反演）**【v2 新增】**
對跨層邊界光學 `L = (get, put, prec)`：
(i) **GetPut（零誤差不動點）**：`put(s, get(s)) = s`（預測精準命中時零擾動，殘差 = 0）；
(ii) **PutGet（高精確觀測一致性）**：`prec → ∞` 穩態極限下 `get(put(s, o)) = o`（殘差 `< 1e-12`）；
(iii) **貝氏組合律**：對 `optics/residual.mbt` 共軛／離散後驗視圖，`put(put(s, o₁), o₂)` 與聯合似然更新等價，且相鄰層光學組合 `L₀₁ ∘ L₁₂` 滿足結合律。
*殘差*：`hctx_lens_getput`、`hctx_lens_putget`、`hctx_lens_bayes_commute`。

### T-hctx-10 主動推論自由能單調性（VFE 下降 × GFE 政策最優）**【v2 新增】**
(i) **感知步（VFE 下降）**：每次精確度加權 `put` 更新使變分自由能不增：`F(s', o_t) ≤ F(s, o_t)`；
(ii) **行動／換形步（GFE 選擇）**：`hctx_act` 選定 `π* = argmin_π G(π)` 滿足 `G(π*) ≤ G(π_base)` 且 `G(π*) − min_π G(π) = 0`，並將 `CtxCert` 正確計入 `Ambiguity`；
(iii) **退化一致**：固定精確度與成本權重、停用 `RebuildL3`/`Backtrack` 時，政策切換行為退化為 T-hctx-8 遲滯門控。
*殘差*：`hctx_vfe_delta = max(0, F' − F)`、`hctx_gfe_regret`。

---

## 6. 算法（對應函式簽名，MoonBit 風格）

```moonbit
///| 建塔：由既有載體組裝（零拷貝視圖為主）。
pub fn hctx_build(
  ring : Array[Int32],
  win  : Array[Int32],
  dyn  : StateDyn,
  part : Partition,
  spec : NtfLayer,
) -> HCtx

///| 雙向光學單步（L0→L3 put 誤差回傳 + L3→L0 get 先驗予測，更新 vfe）。
pub fn hctx_optic_sweep(c : HCtx, tok : Int32, gc : GateCfg) -> (HCtx, Double)

///| 主動推論選策（評估 G(π)，將 cert 耦合進 Ambiguity）。
pub fn hctx_act(c : HCtx, budget : Double, cfg : ActiveCfg) -> (ActivePolicy, Double)

///| 一步完整閉環：optic_sweep → act → 套用政策（含動態換形/升層/重建/回溯）。
pub fn hctx_step(c : HCtx, tok : Int32, gc : GateCfg, cfg : ActiveCfg) -> HCtx

///| 查詢（自適應預算）：在預算內選最細可行層；回傳 (預測, 實際使用層, 雙通道憑證)。
pub fn hctx_query(c : HCtx, budget : Double) -> (@markov.Kernel, CtxLevel, CtxCert)

///| 形態轉換（補齊目標層參數，支援逐層異質形態）。
pub fn hctx_morph(
  c     : HCtx,
  level : CtxLevel,
  to    : CtxForm,
  mode  : MorphMode,
) -> (HCtx, CtxCert)

///| 充分性刻度（T-hctx-3）：Δ_k。
pub fn hctx_sufficiency(c : HCtx, data : Array[Int32], k : CtxLevel) -> Double

///| 衝突證書（T-hctx-1）：滑窗截面 → H¹ 維數（0 = 可黏合）。
pub fn hctx_conflict(c : HCtx) -> Int32
```

**複雜度設計**：L1 每步一次 `bsr_matvec`（O(nnz)）；L2 槽 O(H)；L3 僅在 `hctx_act` 選定 `RebuildL3` 時觸發（攤銷 O(r·(H+K))）；`hctx_act` 候選政策集大小為常數（≤ 8），開銷可忽略。

---

## 7. 定理 → 三空間 → eDSL 落點（循「不另開範疇」慣例）

| 空間 | 算法特化 | 對應定理 | eDSL 落點（+5 → 總 **108**） |
|------|----------|----------|------------------------------|
| **正交** | 視窗截面正交化 → 黏合坐標 | T-hctx-1 | cat4 `e_ctx_glue`（高階 #23，`sheaf/edsl.mbt`） |
| **對偶** | Blackwell garbling = 對偶態射；**雙向光學 get/put = 前後向對偶** | T-hctx-2 / T-hctx-9 | cat1 `e_ctx_order`（高階 #27，`edsl.mbt`）＋ cat1 `e_ctx_optic`（高階 #28，`edsl.mbt`） |
| **商** | 槽商 / 譜截斷 = 商形態；雙通道憑證耦合 GFE 模糊度 | T-hctx-3/6/7/10 | cat3 `e_ctx_refine`（高階 #20，`fep/edsl.mbt`） |
| （底層） | 形態轉換引擎（recode + BSR + tcore 歸一） | T-hctx-5 | cat1 `e_ctx_morph`（**底層** #29） |

> 計數連動：總數 T-dsl-5 103 → **108**（87 高階 + 21 底層）；`cmd/main` +10 條（T-hctx-1..10）→ **180**。

---

## 8. 動態或靜態轉換成其他形態

### 8.1 轉換格（lattice）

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
                                │（運行期、語意有意近似，由 G(π) 驅動）
                     ┌── 動態·有界（近似，雙通道憑證 (l1, nll)）────┐
                     │  → Sparse（閾值 τ）        l1 = ‖Δμ‖₁ ≤ τ   │
                     │  → Slots（商 π）           l1 = 粗粒化缺陷 r │
                     │  → Slice（active-set）     l1 = 1−捕獲質量   │
                     │  → 降層（Blackwell garble）nll = Δ_{k+1}−Δ_k │
                     │  反向：→ Dense/Fine（升層，憑證歸 (0, 0)）    │
                     └────────────────────────────────────────────┘
```

### 8.2 決策規則（統一由 `hctx_act` 執行）

| 條件 | 選擇 | 定理支撐 |
|------|------|----------|
| 資料跨範疇/管線流動 | **靜態零拷貝**（Envelope 重鑄） | T-hctx-5(i)：殘差精確 0 |
| 同一上下文反覆被算 | **靜態物化一次**（BSR/Tcore） | 攤銷搬運；T-ntf-tcore-3 |
| 計算預算緊／低驚奇（穩態） | **動態降形**（Sparse/Slots/Slice/降層） | T-hctx-6/7/10：`G(π)` 自動權衡省算力與雙通道憑證 |
| 高驚奇（意外輸入） | **升層／細化**（憑證歸零） | T-hctx-8/10：`Risk` 壓過成本項 |
| 滑窗截面衝突（`H¹ > 0`） | **`Backtrack`**（委派 `Thinker` 快照回溯） | T-hctx-1 + T-hctx-10 |
| 需要嚴格語意（定理報告／測試） | 僅允許**靜態**兩態 | T-hctx-5 殘差 = 0 可斷言 |

---

## 9. MoonBit 最新語法運用建議（v0.10.19 / moon 0.1.20261207 核查）

| 語法 | 版本 | 本機制用途 | 風險 |
|------|------|------------|------|
| **`extenum CtxForm`**（分拆宣告式） | v0.10.19 | 形態集合開放（下游可增形態不破壞匹配） | 用分拆式 `pub extenum` + `extenum +=` |
| **`#derive(Debug, Eq, Hash)` 屬性式** | v0.10.19 | `CtxLevel` / `CtxForm` / `CtxCert` / `ActivePolicy` 派生 | 無——`moon fmt` 自動遷移 |
| **`guard` 前置條件** | 既有 | `hctx_morph` / `hctx_optic_sweep` 維度與精確度檢查 | 僅新檔使用，不動舊檔 |

維持不採用：`declare let`、`reb"..."`、`moon prove`（1.0 後再評）。JS 後端 `Array` 佈局變更不受影響（本機制僅用索引與 `length()`）。

---

## 10. 驗證策略與落地分期

**新增測試重點**：
- `T-hctx-0`：配置掃描退化逐位等價（僅進測試套件）；
- `T-hctx-1/2`：相容黏合殘差 = 0 vs 衝突 `H¹ > 0`；`E_{k+1} ⪯ E_k` 驗證 + R-pin 證偽；
- `T-hctx-3/4`：`Δ_0 ≤ … ≤ Δ_3` 單調（附有限樣本偏差欄位）；絕熱奴役 `O(dt)` 標度；
- `T-hctx-5/6/7`：零拷貝 `physical_equal`；雙通道憑證 `(l1, nll)` 有效性與鏈式可加；
- `T-hctx-8`：腳本化驚奇序列 → 遲滯帶切換上界；
- **`T-hctx-9`**：GetPut 殘差 = 0、高精確 PutGet 殘差 `< 1e-12`、貝氏組合交換性；
- **`T-hctx-10`**：每步 VFE 單調不增、GFE 遺憾值 = 0、憑證增量確實影響政策翻轉、退化回 T-hctx-8。

**分期**（每期獨立可合併、測試全綠）：
1. **P1 核心 + 靜態**：`hctx.mbt`（`HCtx`/`CtxCert`/`hctx_morph` 帶 `level`）+ T-hctx-0/5；
2. **P2 序與黏合**：Blackwell 層序（L3 ⪯ L0）+ sheaf 黏合/`H¹` + T-hctx-1/2；
3. **P3 動態雙通道憑證**：稀疏/切片/降層 + `(l1, nll)` 可加 + T-hctx-6/7/8；
4. **P4 充分性與奴役**：`Δ_k` 刻度 + 跨層奴役 + T-hctx-3/4；
5. **P5 雙向光學主動推論**：`CtxLens`、`hctx_optic_sweep`、`hctx_act`（GFE 耦合 `CtxCert`）+ T-hctx-9/10；
6. **P6 eDSL 與文件**：+5 語法（103→108）、`cmd/main` +10 條（170→180）+ README/THEORY 增補。

**評測**：`moon run lm/demo5 --release` 報告 `Δ_0..Δ_3`、層切換次數、累積雙通道憑證 `(l1, nll)`、衝突證書 `H¹`、**平均變分自由能 `VFE` 與政策選擇分佈**——作為第八輪實測段。

---

## 11. 一句話總結

> 把散落在 `Ctx`／`StateDyn`／`Ssm5`／`Thinker` 的四個上下文載體統一為**四層雙向光學塔**（L0 最細 → L3 最粗）：
> 橫向以 **sheaf 黏合 + H¹** 抓窗口衝突，縱向以 **`CtxLens`（`get` 預測／`put` 精確度更新）** 做自由能感知、
> 以 **Blackwell 序** 與 **充分性缺口 `Δ_k`** 校準資訊量、以**雙通道憑證 `(l1, nll)`** 耦合進 **預期自由能 `G(π)`** 主動決定靜態／動態換形與回溯——
> 全部沿用本庫「定理 → 三空間 → eDSL → 可執行殘差」的既有方法論。
