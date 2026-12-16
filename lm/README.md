# lm — 文字前端＋語言模型層（第四輪：多詞上下文狀態）

> 本套件在 `markov` 模組內，依賴根套件（Kernel/Arena/ZView/zc_*）、`fep`、`ops`、`sheaf`。
> 全部程式以 MoonBit 方塊式 `///|` 風格撰寫；不引入任何外部套件（僅 core math/hashmap/env）。
> 對話模板（項目 7）刻意不建；第四輪只要求特殊 token。

## 模組一覽

| 模組 | 檔案 | 內容 | 對應任務項 |
|------|------|------|-----------|
| 正規化器 | `norm.mbt` | `normalizeText`：UTF-8 清理、標點正規化、全形轉半形、空白摺疊、ASCII 小寫 | ① |
| 預分詞 | `norm.mbt` | `preTokenize`：詞／標點／空白分界＋特殊 token（`<think>` 等 5 個，不可切分） | ②④ |
| BPE 詞表＋分詞器 | `bpe.mbt` | `bpe_train`（2048 merges＋字元＋5 特殊）、`bpe_tokenize`、`bpe_special_id`、`bpe_token_string` | ③④ |
| 詞嵌入 | `embed.mbt` | `embed_new/row/zview/get/set`：Arena 上的 V×d Kernel 視圖（d=128） | ④ |
| 輸出投影 | `head.mbt`＋`head2.mbt` | `head_new`（舊）／`head_new2`（第四輪：截斷嶺迴歸 top-256＋自然梯度校準 sypack×CG） | ⑤ |
| 解碼器 | `decode.mbt` | `decoder_new_dyn/generate`：leaky 狀態遞推＋sheaf 視窗檢查＋active-set 切片 e_gfe | ⑥ |
| 多詞狀態 | `state.mbt` | `StateDyn`：雙時間尺度 leaky × `ops.opsys_series` 串聯 × `sheaf.Bsr` 稀疏 | ①② |
| 預訓練管線 | `pretrain.mbt` | `lm_pretrain`：語料→BPE→PPMI 嵌入→k-means（H=256）→gate→T 過渡核→狀態→head2 | 整線 |
| 內嵌語料 | `corpus_data.mbt` | Alice in Wonderland（Gutenberg #11 公版）全文 144602 chars | 資料 |
| 示範程式 | `demo/main.mbt` | 跑整線並輸出 `@@HEADER/@@PRETRAIN/@@SPECIAL/@@VAL/@@FIDELITY/@@STATE/@@CONSIST/@@SAMPLE/@@GEN/@@WINDOW` | 展示 |

## 設計要點（第四輪）

### ① 正規化（`normalizeText`）
- 智慧引號 `‘’“”„` → `'`/`"`；破折號 `—–‒―−` → `-`；`…` → `.`；中文標點 → ASCII；NBSP/全角空格 → `' '`；
- 全形 `U+FF01–FF5E` → ASCII（−0xFEE0）並摺疊大寫；丟棄控制字元/C1/私用區/零寬/BOM/FFFD/非字元；
- 其餘 Unicode 空白統一為 `' '`；連續空白摺疊、去頭尾；ASCII 大寫 → 小寫。
- 回傳 `(String, NormStats)`，統計可審計。

### ② 預分詞（`preTokenize`）＋特殊 token（第四輪）
- 詞字元＝ASCII 英數／底線；非 ASCII 排除 CJK 標點區後為詞字元；
- **特殊 token**：`<think>` `</think>` `<answer>` `</answer>` `<eos>`（5 個；`special_tokens()`）；
  遇 `<` 時對表做最長優先字面比對，命中則整體成一個 piece（`pieceClass` 回傳 3）——不可切分；
- `bpe_train` 把特殊 token 排除於字元統計與合併之外；`bpe_encode_piece` 對特殊 piece 直接
  回傳其 id（詞表佈局：字元 0..C−1、合併 C..C+M−1、特殊 C+M..C+M+S−1、`<unk>` 最後）；
  `bpe_special_id(b, name)` 查 id；`bpe_token_string` 對特殊 id 回字面。
- 詞表大小（Alice 語料）：45 字元＋2048 merges＋5 特殊＋unk = **2099**。

### ③ BPE（2048＋字元＋特殊）
- 與第一輪相同（頻次合併、平手字典序、最小 rank 貪心分詞），僅詞表擴充 5 特殊槽位。

### ④ 詞嵌入（Arena 視圖；d=128）
- V×d 表以 `arena_alloc` 一次性配在 Arena 池上；`embed_row` 1×d `subkernel`、`embed_zview` `zrow` ZView；
- 訓練：PPMI（右向：tok_i → tok_{i+1}；上下文列＝最高頻 C=128 token）→ LCG 決定性投影 ℝ^128 → 行列歸一。

### ⑤′ 輸出投影（`head2.mbt`；第四輪升級）
第一輪 `head_new`（全域嶺迴歸）在 H=256、d=128 下病態（Python 原型 NLL 70–90、|logit| 數千）。改為：
1. **截斷嶺迴歸**：每狀態只看權重 `w_o = cnt[h][o] + α·p1[o]` 最大的 top-K（K=256）token，
   建加權 Gram `G_h = Σ_{top-K} w_o e_o e_oᵀ`、右項 `b_h = Σ w_o e_o r_o`（`r_o = ln likes[h][o] − ln p1[o]`），
   相對嶺 `λ_h = ridge_frac·tr(G_h)/d`（ridge_frac=0.03），`@fep.solve_linear` 解 `(G_h + λ_h I) w_h = b_h`；
2. **自然梯度校準**（world 的 `zc_linc_into` 套路移植）：計數權重最大的 n_cal=32 狀態，
   目標 `t_h = likes[h]`、模型 `p_h = softmax(W_h Eᵀ + log p1)`；
   梯度 `g = Eᵀ(p−t)`；費雪 `F = Eᵀ diag(p) E − (Eᵀp)(Eᵀp)ᵀ`（只取 p 最大 Kf=128 個 token 的**截斷費雪**），
   對角阻尼 0.05；F 以 **`@fep.sypack_pack` 打包上三角**（半存儲），**CG**（`@fep.e_sypack` 做 packed matvec，
   `head2_cg_solve`）解 `F Δ = g`；`W_h ← W_h − 0.5·Δ`；3 輪。
3. **投影似然** `likes_proj[h] = softmax(W_h Eᵀ + log p1)`；`@fep.e_logtab` 查表對數機率、`head_proj_fidelity` 忠實度。

### ① 多詞上下文狀態（`state.mbt`；第四輪核心）
把 v1 的單詞記憶 `mu := gate(token)` 升級為**帶遺忘因子的連續狀態遞推**：
- `u_t = gate(tok_t)`（V×H 軟門控，H=256）；
- **快層**：`x₁' = A₁ x₁ + (1−ρ) u`，`A₁ = ρ·I + γ·Tᵀ`（ρ=0.1 快層遺忘；T＝訓練段狀態過渡核，
  列歸一＋閾值 0.15 稀疏；γ=0.1 過渡回饋）；
- **慢層**：`x₂' = ρ₂ x₂ + (1−ρ₂) x₁'`（ρ₂=0.02），`y = w₂ x₂' + (1−w₂) x₁'`（w₂=0.5，等價 d2s·x₁' + w₂ρ₂·x₂）；
- **`@ops.opsys_series(s1, s2)`**：把兩層寫成 `OpenSys{ns,ni,no,a,b,c,d}` 串聯（2H=512 狀態）；
  串聯矩陣 A 以 **`@sheaf.bsr_from_dense` 分塊稀疏（bs=8）** 存儲，每步一次 `@sheaf.bsr_matvec`
  （`x' = A·x + B·u`；B 兩段對角縮放 O(H)）；`series_residual` 1e-15、`e_bsr` 殘差 ~1e-16；
- `μ_t = 歸一((1−mix)·u_t + mix·y_t)`（mix=0.1）——供計數頭與解碼的狀態分佈；
- ⚠ 權衡（誠實記錄）：`T` 的**行歸一方向**影響很大（列歸一版 count NLL 3.4753；行歸一版 3.6466 較差）；
  回饋 γ 在驗證 NLL 上既不加分也不減分（3.475 → 3.475）——它存在是為了語意（狀態帶前文過渡），
  但**整體 leaky 級聯仍略遜於 gate-only**（3.475 vs 3.51 是不同 NLL 口徑；同口徑下 gate-only 3.5107、
  leaky 級聯 3.5161 stride3）。此為用戶硬需求（遺忘因子、多詞狀態）所付的代價。

### ⑥ 解碼器 v3（`decode.mbt`；第四輪）
- **leaky 狀態遞推**：每步 `mu = state_step(dyn, gate(o))`（取代 v2 `mu := gate(token)`）；
- **sheaf 滑動視窗檢查**（`decoder_window_residual`）：最近 8 token 為函式層截面，
  `@sheaf.fn_restrict` 取重疊段、`@sheaf.fn_eq` 判等：週期 1（洪泛）→ 1.0、週期 2（ABAB）→ 0.5；
  採樣前對候選 `o` 乘 `decoder_candidate_penalty`（立即重複 ×0.25／三連 ×0.1／重複 bigram ×0.5／trigram ×0.25）；
- **active-set 切片 e_gfe**：H=256×V=2099 全量 `e_gfe` ~125ms/步不可行 → 取 μ 的 top-16 狀態×
  混合分佈 top-256 token 切片 Fep（`build_slice_fep`），`select_g`/`e_gfe`/`g_collapse_residual` 全在切片上
  （≈6ms/步，快 20×）；`decoder_slice_mass` 回報捕獲質量（狀態 0.67、token 0.85@mu0）；
- 一致性自檢 c1–c4 同 v2（切片上做；小模型切片=全量）。

### 預訓練管線（`pretrain.mbt`；第四輪）
語料→正規化→預分詞→BPE→unigram→PPMI（右向，C=128）→LCG 投影 d=128→k-means（H=256，
jitter 平手破除 `((v·131+h·17)%997)·1e-9`，**首中心取最高頻非零嵌入**（修 Python 原型零列 bug））
→gate softmax(cos/τ=0.08)→**T 過渡核**（訓練段 leaky 快狀態支撐累積，t_sup=1e-3）→**StateDyn**（OpenSys 串聯＋BSR）
→計數似然→**head_new2**（截斷嶺＋NG 校準）→驗證 NLL（leaky 狀態 μ）。

## 實測（第四輪：`moon run lm/demo --release`，wasm，`results/lm_demo_v4.log`）

| 指標 | v1（第一輪） | **v4（第四輪）** |
|------|-------------|------------------|
| 語料 | 144602 chars | 同 |
| 詞表 | 2094（45 字元＋2048＋unk） | **2099**（＋5 特殊） |
| token | 64708 | 同（特殊未出現於語料） |
| d／H | 16／16 | **128／256** |
| 驗證 NLL unigram | 4.1119 | 4.1120 |
| 驗證 NLL 計數混合 | 3.9292 | **3.4753** |
| 驗證 NLL 投影混合 | 3.9646 | **3.6041** |
| 投影忠實度 | 2.52e-4 | 4.84e-4 |
| 串聯殘差／BSR 殘差 | — | 1.3e-15／8.9e-16 |
| T BSR 塊數／省存儲 | — | 198 塊／true（bs=8） |
| 解碼 c1..c4 | true／8.9e-16／1.0e-13／1.75 | true／8.9e-16／2.2e-15／1.91 |
| 切片捕獲質量（狀態／token） | — | 0.6747／0.8445 |
| 生成 120 token | g=3.073、surp=3.056 | g=2.679、surp=3.055、penalties=2、floods=0 |
| 執行時間 | 預訓練 2.8s | 預訓練 24.3s（wasm release 全線 29.6s） |
| 測試 | 26 | **39**（＋13：norm-6/bpe-6/state-1..4/head2-1..3/dec-6..7/pre-6..7） |

**Python 原型（同語料、逐位對應）**：count NLL 3.4747（stride1）／3.5161（stride3）；ridge 投影 3.6790→NG 3.6176（stride3）；gate-only 3.5107。MoonBit 實測 3.4753／3.6041 與原型高度一致（微小差異來自 T 閾值塊數 174→198／NG 排序平手與稀疏時序）。

**效能**：全量 `@fep.e_gfe` S=256×O=2094 每次 124–133ms（bench 實測，不可每步用）；
active-set 切片（k=16×K=256×5 動作）`select_g+e_gfe` 100 次 602ms（≈6ms/步，快 20×）；
BSR 稀疏 matvec 100 次 1ms；全詞表混合+exp 100 次 3ms。

## 失敗與權衡（誠實記錄）

1. `post_out` 貝氏濾波在長序列塌縮成 delta → 改編碼器回饋（v1 起）；
2. 溫度帶過寬時 argmin G 永遠選最尖銳列 → 收窄至 1.0 附近（v1 起）；
3. 全域嶺迴歸 (EᵀWE+ridge I) 在 d=128 病態 → **截斷嶺迴歸**（top-256 token 加權 Gram＋相對嶺）；
4. 對稱／雙向／skip-gram PPMI 皆劣於右向 PPMI（NLL 6→15）→ 定右向；
5. 共享無權重 Gram 投影失敗（NLL 6–16，不可用）；kmeans 無 jitter 時 153–250 空叢集 → 加確定性 jitter；
6. **leaky 狀態／滑窗本質上不如單 gate**（同口徑 3.516 vs 3.511；更重的遺忘更差）：語料/模型容量所限；
   用戶硬需求仍實作，ρ 取小值 0.1（快層）＋0.02（慢層）；
7. T 的**列歸一**是關鍵（行歸一 3.6466 vs 列歸一 3.4753）；T 閾值 0.15 → 198/256 塊（bs=8）省存儲且 NLL 不變；
8. 全量 e_gfe 太慢（125ms/步）→ active-set 切片（top-16 狀態×top-256 token）；
9. 對話模板（項目 7）依指示暫不建。

## 測試清單（39 條）

| 檔案 | 條數 | 內容 |
|------|------|------|
| `norm_test.mbt` | 6 | T-lm-norm-1..6（含第四輪 norm-6 特殊 token） |
| `bpe_test.mbt` | 6 | T-lm-bpe-1..6（含 bpe-6 特殊 token 不可切分） |
| `embed_test.mbt` | 3 | T-lm-emb-1..3 |
| `head_test.mbt` | 3 | T-lm-head-1..3（舊 head_new） |
| `head2_test.mbt` | 3 | T-lm-head2-1..3（截斷嶺、NG 校準、packed CG） |
| `state_test.mbt` | 4 | T-lm-state-1..4（串聯等價、BSR 等價、遺忘歸一、決定性） |
| `decode_test.mbt` | 7 | T-lm-dec-1..7（含 dec-6 sheaf 視窗、dec-7 leaky 記憶） |
| `pretrain_test.mbt` | 7 | T-lm-pre-1..7（含 pre-6 特殊進詞表、pre-7 動力學審計） |
