# lm — 文字前端＋語言模型層（第五輪：驚奇度門控 SSM×槽庫、<think> 閉環、線上 NG、8192 BPE）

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
| 內嵌測試片段 | `corpus_fixture.mbt` | McGuffey 公版讀本前 12000 字元（僅單元測試與 demo；已移除舊 Alice 語料） | 資料 |
| 示範程式 | `demo/main.mbt` | 跑整線並輸出 `@@HEADER/@@PRETRAIN/@@SPECIAL/@@VAL/@@FIDELITY/@@STATE/@@CONSIST/@@SAMPLE/@@GEN/@@WINDOW` | 展示 |
| 驚奇度門控 SSM | `ssm.mbt` | `Ssm5`：動態 ρ（驚奇門控）＋L 層 BSR 殘差堆疊＋慢層粗粒化槽庫（`@ops.e_coarsen`） | ⑤-1..3 |
| `<think>` 閉環 | `think.mbt` | 多步規劃＋矛盾偵測＋回溯（accept/abstain）＋列生成憑證（`@ops.e_colgen`） | ⑤-4 |
| 線上自然梯度 | `online.mbt` | `OnlineNg`：`@fep.sypack_pack`/`@fep.e_sypack`＋CG 快權重 ΔW（推理期適應） | ⑤-5 |
| 增量 BPE（第六部份：256 位元組基底） | `bpe_big.mbt` | `bpe_word_freq`（串流計頻）、`bpe_train_freq`（最大堆增量合併）、`bpe_encode_prefix`（串流編碼） | ⑤-6 |
| 語料 I/O | `corpus/corpus.mbt` | gzip＋async fs＋utf8；`lm/data/en_k8.txt.gz`（McGuffey 1–6＋CKLA 6–8，約 250 萬詞） | ⑤-7 |
| 第五輪預訓練 | `pretrain5.mbt` | `Lm5Config`/`lm5_pretrain`/`lm5_val_nll`/`lm5_online_context_adapt`/`lm5_edsl_witness` | 整線 |
| 第五輪示範／訓練 | `demo5/main.mbt`、`train/main.mbt` | 片段演示（`@@HEADER/@@PRETRAIN5/...`）；大語料 runner（`moon run lm/train --release --target native`，讀 `lm/data/en_k8.txt.gz`） | 展示 |
| 分詞器（第六部份） | `norm.mbt`、`bpe.mbt`、`bpe_big.mbt` | `normalizeText`（保留大小寫）→`preTokenize`→`bpe_encode_piece`（位元組基底、零 unk）；`bpe_decode` 整段解碼；`special_tokens()`（18 個）＋`legacy_special_alias()`（舊 5 個平滑遷移） | 第六部份 |
| 語法硬遮罩（第六部份） | `grammar.mbt` | `grammar_new`（ZDD 編碼合法括號狀態族）、`grammar_step`、`grammar_mask_logits`（解碼時硬遮罩 logits） | 第六部份 |
| 因子化嵌入（§5.1） | `factor_embed.mbt` | `factor_emb_new`（葉表 274×d）、`factor_token_vec`（BPE 樹葉之和）、`factor_logits`（綁定輸出頭）；參數量與詞表大小無關 | §5.1 |

## 第六部份術語對照（詞表與分詞器更新）

| 術語 | 本套件中的實作 | 說明 |
|---|---|---|
| 分詞器 | `normalizeText` → `preTokenize` → `bpe_encode_piece` | 正規化保留大小寫；預分詞切開詞／標點／空白；BPE 編碼 |
| 詞元（token） | BPE id | 0–255 位元組、合併子詞、18 個特殊詞元 |
| 詞表（vocab） | `bpe_vocab(b)` ＝ 256 ＋ merges ＋ 18 | `<unk>` 為最後一個 id，但位元組基底下實際不會產生 |
| 詞嵌入 | `factor_emb_new`（§5.1） | 葉表 274×d；詞元向量＝樹葉之和；**v4／v5 管線仍用舊 V×d `embed.mbt`，尚未切換** |
| 最佳化器 | 校準步（`cal_lr`、`cal_damp`，`pretrain.mbt`／`pretrain5.mbt`） | 本套件**沒有梯度法**（無 Adam／SGD）；所謂優化是自然梯度式校準 |
| 標籤平移 | 下一詞元目標 `toks[i+1]` | 每個位置 i 預測 i+1（`lm_pretrain`、`lm5_pretrain`） |
| 特殊詞元 | `special_tokens()`（18）、`legacy_special_alias()` | 規範名稱；舊 `<think>`、`<answer>`、`<eos>` 讀入時改寫為 `<|think|>` 等 |
| 子詞切分 | `bpe_train`／`bpe_train_freq`（合併）＋`bpe_encode_piece`（最小 rank 配對） | piece 內不跨詞／標點邊界；特殊詞元不切分 |
| 上下文視窗 | v4／v5 的 `n_ctx`（PPMI 上下文欄，top-csz） | 注意**不是**注意力視窗；注意力視窗（128／512）在 `attn/` 與 `sheaf` 的窗口檢查 |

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

## 設計要點（第五輪）

### ⑧ 驚奇度門控 SSM（`ssm.mbt`）
把第四輪的固定遺忘因子升級為三層結構 `Ssm5`：
1. **驚奇度門控（動態 ρ）**：`s̄_t = ema·s̄_{t−1} + (1−ema)·surp_t`；`g_t = σ((s̄_t − s0)/τ_s)`；
   `ρ_t = ρ_min + (ρ_max − ρ_min)(1 − g_t)`（高驚奇 → 門開 → 遺忘加快）。
   `surp_t = −ln Σ_h μ_{t−1}[h]·likes1[h][o_t]`（教師 head1；`@fep.e_surprise` 同式）。
   每層狀態以 `state_step_rho`（BSR 稀疏 matvec＋動態 ρ 修正）遞推；ρ_t ≡ ρ 時與 v4 `state_step`
   逐位等價（T-lm-ssm-2）。
2. **慢層粗粒化槽庫（SlotBank）**：分割 π : {0..H−1} → {0..K−1}（`@ops.mk_partition`，k-means 最遠點分槽）、
   商核 Ḡ = `@ops.coarsen_kernel(T, π)`、缺陷 r = `@ops.e_coarsen(T, π)`（lumpability 審計）；
   每步 z = π_*(μ) → 駐留 m ← λ·m + (1−λ)·z → z' = m·Ḡ → lift[h] = z'[π(h)]/|π(h)| →
   μ ← (1−w_slot)·μ + w_slot·lift。
3. **多層 BSR 殘差堆疊（ResNet 式）**：`z₁=u；acc=u`；逐層 `h_l = state_step_rho(layer_l, z_l, ρ_t)`、
   `r_l = h_l − z_l`、`acc += r_l`（`@fep.e_scratch` 就地）、`z_{l+1} ← h_l`；
   `μ = normalize(acc)`；∑r_l 有界（|r_l|₁ ≤ 2）。L=1、w_slot=0 時退化為單層（與 v4 等價）。
   ⚠ 第一版把 `z_{l+1}=r_l`（signed 差分）饋入下一層 → 殘差爆炸（6e8）；改「下一層輸入＝前一層輸出」後有界（~0.02–0.06）。

### ⑨ `<think>` 主動推理閉環（`think.mbt`）
world/ 四機制移植進 LM 思考段：
- **多步規劃**：每步 active-set 切片 Fep（top-16 狀態×top-256 token），動作 a = 溫度列（temps），
  `G(a) = @fep.e_gfe`；受限母問題 LP（`@ops.cg_solve`）＋定價列生成憑證（`@ops.e_colgen`）。
- **矛盾偵測**：sheaf 滑動視窗殘差（`@sheaf.fn_restrict`/`fn_eq`）∨ 層殘差（`@fep.e_gfe` 塌縮殘差 > τ_layer）；
  連續 persist 步超標 ⇒ 觸發回溯。
- **矛盾回溯**：回溯點 jmax = 殘差歷史視窗 argmax；反事實餘量 margin = ln p(o_alt) − ln p(o_chosen)；
  margin > τ_attr ⇒ accept（截斷、還原 `DecSnap`、強制大步替代）；否則 abstain。

### ⑩ 推理期線上自然梯度（`online.mbt`）
`OnlineNg`：`p_h(o) = softmax_o((W_h + ΔW_h)·e_o + ln p1[o])`（投影似然＋快權重 ΔW，零初始化）；
每步對質量最大 n_cal 狀態 h：`g_h = (1/mass)·Eᵀ(p̄ − t̄)`、
`F_h = Eᵀ diag(p̄|top-Kf) E − (Eᵀp̄)(Eᵀp̄)ᵀ + damp·I` → `@fep.sypack_pack` 上三角打包 →
CG（`@fep.e_sypack` packed matvec）解 `F_h Δ = g_h` → `ΔW_h ← ΔW_h − lr·Δ`。
`online_new_for_model5`/`lm5_online_context_adapt(m, ol, ctx, steps)` 一鍵端到端。

### ⑪ 增量 BPE（8192）與大語料（`bpe_big.mbt`、`corpus/`、`train/`）
- **串流計頻**：`bpe_word_freq(corpus)`（迭代器＋pushback 特殊 token 比對，不展開 Char 陣列）→
  `HashMap[String,Int32]`；3024 萬 piece、10.5 萬唯一詞。
- **增量合併**：`bpe_train_freq(wfreq, 8192)`：最大堆（自寫 binary heap，lazy 驗證）＋
  配對計數表按出現次數 f·m 遞減/加新；與 v4 `bpe_train` 等價（T-lm-bpebig-1）。
- **串流編碼**：`bpe_encode_prefix(corpus, b, max_tokens)` 嚴格截斷。
- **語料**（第六部份，取代舊 Gutenberg 80 本）：`lm/data/en_k8.txt.gz`（McGuffey 讀本 1–6 公版＋CKLA 6–8 Grade 6–8 教材 CC BY-NC-SA；約 250 萬詞、解壓 14.8MB）；`lm/corpus` 套件提供 `load_gzip_text`/`exists`/`size_of`（async fs＋gzip＋utf8）。高中（9–12）待定。
- ⚠ 大語料記憶體：`to_array()` 展開 75.8M 字元（≈300MB）曾致 OOM；全部改串流迭代。
  另 `lm5_val_nll` mode 0（unigram）改為直接掃描（不建 μ 序列）；狀態模式建議 stride≥16
  （stride=1×400k val tokens×256 維 ≈ 819MB）。

## 實測（第五輪）

### Alice 小語料（`moon run lm/demo5 --release --target native`，`/home/user/results/lm_demo5_native.log`）

| 指標 | v4（第四輪） | **v5（第五輪，demo5）** |
|------|-------------|--------------------------|
| 詞表 | 2099 | 2099（demo5 以 n_merges=2048 上限） |
| 驗證 NLL unigram | 4.1120 | 4.1120 |
| 驗證 NLL 計數（Ssm5 L=2/K=16/w=0.05） | 3.4753（v4 StateDyn） | 3.4939 |
| 驗證 NLL 投影 | 3.6041 | 3.6079 |
| 退化配置（L=1、K=0、ρ 固定 0.1） | — | **3.475348065039075（與 v4 逐位相等，T-lm-p5-1）** |
| mean_rho（動態） | 固定 0.1 | 0.1275 |
| 層殘差均值 ssm_res_mean | — | 0.0309 |
| 槽缺陷 slot_defect | — | 0.9915（e_coarsen 一致） |
| 解碼一致性 c1..c4 | true／8.9e-16／2.2e-15／1.91 | true／8.9e-16／4.9e-15／1.93 |
| 生成 120 token g_mean／surp | 2.679／3.055 | 2.648／2.861（penalties=3、floods=0） |
| `<think>` 規劃 | — | accept=2、backtracks=2、res_max=0.0467、lp_gap=0 |
| 線上 NG（3 步） | — | loss 3.5751 → 3.2898（Δ=0.2853，cg_resid=1.9e-11） |
| eDSL 見證 | — | coarsen=0.9915、sypack=0、bsr=2.2e-16、odsys=1.4e-17、zview=0、colgen_gap=0 |
| 執行時間 | 預訓練 24.3s | 預訓練 9.8s（native release 全線 34.5s） |

掃描（Alice、w_slot/L 取捨）：L1-K0-fixed: 3.47535（＝v4）；L1-K0-dyn: 3.47822；L2-K0-dyn: 3.49214；
L4-K0-dyn: 3.52199；L2-K16-w.25: 3.56427；L2-K16-w.05: 3.49386；L2-K16-w.02: 3.48776；L1-K16-w.25: 3.54806。
→ L（多層）與槽都會輕微加 NLL；取 **L=2、K=16、w_slot=0.05** 為折衷（機制在、代價 <0.02 nats）。

### 大語料預訓練（`moon run lm/train --release --target native`，`/home/user/results/lm5_train.log`）

| 指標 | 值 |
|------|----|
| 語料 | 80 本 Gutenberg：75,785,887 chars（gzip 28.5MB → 解壓 77.1MB） |
| BPE | 8192 merges（3014 萬 piece、10.5 萬唯一詞；vocab=8349） |
| tokens／train_n | 2,000,000／1,600,000（`bpe_encode_prefix` 截斷，前 471 萬 chars） |
| 模型 | d=128、H=256、L=2 層、K=16 槽、bs=8（234 塊，t_saves=true） |
| 驗證 NLL（stride 16；399,999 樣本） | unigram 4.7232／**計數 3.8782**／投影 4.2540 |
| mean_rho／ssm_res_mean／slot_defect | 0.0864／0.0239／0.9846 |
| 解碼 c1..c4 | true／4.4e-16／2.2e-15／1.99 |
| 生成 120 token | g_mean=3.161、surp_mean=3.652、penalties=2、floods=0 |
| `<think>` | accept=3、backtracks=3、res_max=0.0518、lp_gap=0 |
| 線上 NG（3 步） | 4.1724 → 3.5004（Δ=0.6719，cg_resid=2.4e-8） |
| eDSL 見證 | coarsen=0.9846、sypack=0、bsr=4.4e-16、odsys=1.4e-17、zview=0、colgen_gap=0 |
| 時間 | 預訓練 382s（全線 483s；native release） |

**與 v4 對照**：v4 基準（Alice、2K BPE、d=128/H=256、v4 StateDyn）count NLL 3.4753；
v5 在 80 本語料、8192 BPE、Ssm5（L=2＋槽）下 count NLL 3.8782；注意語料/詞表不同。
同語料同詞表的嚴格對照是退化等價（T-lm-p5-1）：L=1、無槽、ρ 固定時與 v4 逐位相等。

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

## 測試清單（lm 59 ＋ lm/corpus 2 ＝ 61 條）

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
| `ssm_test.mbt` | 6 | T-lm-ssm-1..6（動態 ρ 單調、靜態極限、L=1 退化、槽庫缺陷、k-means 分槽、zero-copy 審計） |
| `think_test.mbt` | 4 | T-lm-think-1..4（規劃長度、矛盾回溯、決定性、colgen 憑證） |
| `online_test.mbt` | 4 | T-lm-online-1..4（適應下降、sypack/CG 等值、零步不動、上下文編碼） |
| `bpe_big_test.mbt` | 3 | T-lm-bpebig-1..3（與 v4 等價、串流頻次 = 預分詞、8192 截斷＋roundtrip） |
| `pretrain5_test.mbt` | 3 | T-lm-p5-1..3（退化等價、機制審計、詞表與截斷） |
| `corpus/corpus_test.mbt` | 2 | T-lm-corpus-1..2（en_k8 語料讀取、缺檔抛錯） |
| `grammar_test.mbt` | 3 | T-lm-gram-1..3（ZDD 轉移、巢狀規則、硬遮罩） |
| `factor_embed_test.mbt` | 4 | T-lm-fac-1..4（參數量、樹葉合成、綁定輸出頭、可重現） |

## 預訓練暫停（第六輪內部整頓）

**狀態：暫停**。單一開關 `lm/pause.mbt` 之 `pretrain_paused()`（現為 `true`）：

- `moon run lm/train` 立即印出 `@@PAUSED` 與替代入口後退出，不再耗時預訓練；
- `lm_pretrain`／`lm5_pretrain` 等函式與已訓練狀態**凍結保留、行為不變**，
  測試照常運行（可重現性不受影響），`lm/demo`／`lm/demo5` 解碼示範不受影響；
- 理由：級聯/回饋未改善 held-out NLL（見上文「失敗與權衡」），算力改投
  神經張量融合層（`ntf.mbt`：自由能學習 + 正交投影儲存，T-ntf-1..10）；
- 重啟：把 `pretrain_paused()` 改回 `false`。
