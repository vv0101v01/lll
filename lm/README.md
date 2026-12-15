# lm — 文字前端＋語言模型層（六模組）

> 本套件在 `markov` 模組內，依賴根套件（Kernel/Arena/ZView/zc_*）與 `fep`。
> 全部程式以 MoonBit 方塊式 `///|` 風格撰寫；不引入任何外部套件（僅 core math/hashmap/env）。
> 對話模板（項目 7）刻意不建。

## 模組一覽

| 模組 | 檔案 | 內容 | 對應任務項 |
|------|------|------|-----------|
| 正規化器 | `norm.mbt` | `normalizeText`：UTF-8 清理、標點正規化、全形轉半形、空白摺疊、ASCII 小寫 | ① |
| 預分詞 | `norm.mbt` | `preTokenize`：詞／標點／空白分界，piece 不混類別 | ② |
| BPE 詞表＋分詞器 | `bpe.mbt` | `bpe_train`（2048 merges＋字元）、`bpe_tokenize`、`bpe_token_string`、`bpe_score_table` | ③ |
| 詞嵌入 | `embed.mbt` | `embed_new/row/zview/get/set`：Arena 上的 V×d Kernel 視圖（1×d 列、ZView） | ④ |
| 輸出投影 | `head.mbt` | `head_new`：計數似然＋嶺迴歸投影（`zc_matmul_into`）＋`@fep.e_logtab` 對數機率 | ⑤ |
| 解碼器 | `decode.mbt` | `decoder_new/generate`：`@fep.e_gfe` 選動作＋Kernel 採樣＋一致性自檢 | ⑥ |
| 預訓練管線 | `pretrain.mbt` | `lm_pretrain`：語料→BPE→PPMI 嵌入→k-means 狀態→gate→head | 整線 |
| 內嵌語料 | `corpus_data.mbt` | Alice in Wonderland（Gutenberg #11 公版）全文 144602 chars | 資料 |
| 示範程式 | `demo/main.mbt` | 跑整線並輸出 `@@HEADER/@@PRETRAIN/@@VAL/@@FIDELITY/@@CONSIST/@@SAMPLE/@@GEN` | 展示 |

## 設計要點

### ① 正規化（`normalizeText`）
防髒字元污染統計：
- 智慧引號 `‘’“”„` → `'`/`"`；破折號 `—–‒―−` → `-`；`…` → `.`；
  中文標點 `。、` → `.,`、`《》〈〉「」『』` → `"`；NBSP/全角空格 → `' '`；
- 全形 `U+FF01–FF5E` → ASCII（−0xFEE0）並摺疊大寫；
- 丟棄：控制字元（除 `\t\n\r`）、C1、私用區、`U+FFFD/FEFF/200B–200F/00AD`、非字元；
- 其餘 Unicode 空白統一為 `' '`；連續空白摺疊、去頭尾；ASCII 大寫 → 小寫。
- 回傳 `(String, NormStats)`，統計可審計（dropped/spaces_collapsed/ascii_lowercased/mapped_punct）。

### ② 預分詞（`preTokenize`）
- 詞字元＝ASCII 英數／底線；非 ASCII 排除 CJK 標點區（U+3000–303F、U+FF00–FF65）後其餘視為詞字元；
- 連續詞字元成一個 piece；標點與空白各為單字元 piece（空白已摺疊）；
- ⇒ BPE 合併永不跨「詞／標點／空白」邊界（`pieceClass` 測試）。

### ③ BPE（2048＋字元）
- 詞表大小 = 字元表 C（排序唯一）＋ M=2048 merges ＋ `<unk>`；id 0..C−1 字元、C..C+M−1 子詞、C+M = unk。
- 合併分數表 `scores[r]`＝訓練快照頻次；平手以 `(a,b)` 字典序小者優先（確定性）。
- 分詞器：`normalizeText` → `preTokenize` → 每 piece 起始為字元序列 → 反覆合併「最小 rank」配對（與訓練次序一致，輸出唯一）；未登錄字元 → `<unk>`。
- `bpe_token_string` 遞迴展開子詞；`bpe_score_table` 回傳 `(rank,a,b,score)`。

### ④ 詞嵌入（Arena 視圖）
- 整個 V×d 表以 `@markov.arena_alloc` 一次性配置在 Arena 池上（`TAG_ARENA`）；
- `embed_row(e,id)` → 1×d `subkernel`；`embed_zview(e,id)` → `zrow` ZView（別名同一緩衝）；
- `embed_aliases_arena` 用 `physical_equal` 見證別名（寫視圖即寫 Arena）。
- 訓練：PPMI（上下文＝最高頻 C=64 token）→ 決定性 LCG 隨機投影 ℝ^d（d=16）→ 行列歸一。

### ⑤ 輸出投影（似然核）
- 狀態 s ∈ 0..H−1（H=16，k-means 語意聚類）；輸出 o ∈ 0..V−1。
- 計數似然 `likes[h]`：`cnt[h][o]` 以軟門控 `gate(tok)` 加權計數，再以 `α·p1` 平滑。
- 投影似然 `likes_proj[h]`：對殘差 `r_h = ln likes[h] − ln p1` 做加權嶺迴歸 `(EᵀWE+λI)w_h = EᵀWr_h`（`@fep.solve_linear`），
  再以 `zc_matmul_into` 算 `Z = E·Wᵀ`（H×V，寫進既有緩衝），`softmax(Z + log p1)` 得投影分佈。
- 對數機率：`head_logprob_tab` 以 `@fep.e_logtab`（`mk_logtab(1e-6,1,4096)`）查表；
  `head_surprisal` 以 `@fep.e_surprise` 算 −ln p；誤差受 `logtab_error_bound` 約束。
- `head_proj_fidelity` 審計投影與計數似然的平均絕對偏差。

### ⑥ 解碼器（Fep＋Kernel 採樣＋一致性）
- 動作 a ∈ 0..A−1：解碼溫度列 `τ ∈ {0.9,0.95,1.0,1.1,1.25}`，`likes_a[h][o] ∝ likes[h][o]^(1/τ)`。
- pref = unigram p1；`mk_fep(mu, likes_a, pref)`。
- 每步：`@fep.select_g`（argmin G）、`@fep.e_gfe`（G 值）、`@fep.predict_out`（Q 核）→ 逆 CDF LCG 採樣 → 下一步 mu := `gate(token)`（自我一致回饋）。
  *註*：不採 `post_out` 貝氏濾波——實測長序列會塌縮成 delta（catastrophic collapse），見下方討論。
- 一致性自檢 `decoder_consistency`：
  (c1) Q 為隨機核；(c2) `g_collapse_residual` ≈ 0（G = E_Q[−ln ν]）；
  (c3) `g_decomp_residual` ≈ 0（G = E[C] − E[A]）；
  (c4) Monte Carlo 2048 樣本之經驗驚奇度均值與 `e_gfe` 的 z-score < 5。
- 生成全程記錄 `c2_max`；每步 `surp_mean` 與 `g_mean` 同量級（G 塌縮為 H(Q)）。

## 預訓練結果（`moon run lm/demo --release`，wasm）

```
@@HEADER corpus_chars=144602
@@PRETRAIN vocab=2094 tokens=64708 train_n=51766 ms=2822
@@VAL nll_unigram=4.111922266272535 nll_count=3.929247856308762 nll_proj=3.9645898257467365 val_tokens=12941
@@FIDELITY proj_fidelity=0.0002521661967352222
@@CONSIST c1=true c2=8.88e-16 c3=1.04e-13 c4=1.75
@@GEN g_mean=3.0728 c2_max=4.44e-16 surp_mean=3.0560 acts=120
```

- 詞表：45 字元＋2048 merges＋unk = 2094；token 64708（壓縮 2.21 chars/token）；
- 驗證 NLL（後 20% 段）：unigram 4.112 → 計數混合 3.929 → 投影混合 3.965（投影頭幾乎無損）；
- 生成 120 token 自帶一致性：塌縮殘差 4.4e-16；G 均值 3.073 vs 經驗驚奇度 3.056。

## 失敗與權衡（誠實記錄）
1. **`post_out` 濾波塌縮**：以貝氏濾波更新狀態分佈，長序列上 mu 迅速退化成 delta（實測第 60 步後只生成空白與引號）；改以 `gate(token)` 編碼器回饋，句子連貫度大幅改善。
2. **溫度帶過寬**：τ 帶 {0.6..1.8} 時 argmin G（= 熵最小）永遠選最尖銳列，退化為重複高頻 token；收窄至 1.0 附近後分佈均衡。
3. **小樣本過擬合**：3000 字元（1464 train tokens）時計數似然（3.83）略遜 unigram（3.77）；12000 字元以上反超。這是維度詛咒/稀疏性，不是錯誤。
4. **投影不是語言模型本體**：投影頭只是低秩對數線性逼近（d=16）；它維持了 NLL 但生成多樣性有限。
5. **嵌入維度 d=16 與狀態數 H=16**：為了執行時效（wasm release 全程 2.8s 預訓練）；加大可提升效果。

## 測試（26 項，`moon test lm`）
- `norm_test.mbt`：T-lm-norm-1..5（標點、全形、控制丟棄、預分詞、冪等）
- `bpe_test.mbt`：T-lm-bpe-1..5（展開一致、編解碼來回、邊界不黏、確定性、2048 上限）
- `embed_test.mbt`：T-lm-emb-1..3（Arena 別名、視圖偏移、跨視圖一致）
- `head_test.mbt`：T-lm-head-1..3（似然核列隨機、投影忠實度、logtab/surprisal 界）
- `decode_test.mbt`：T-lm-dec-1..5（形狀、崩縮/分解殘差、MC 自檢、生成合法性、確定性）
- `pretrain_test.mbt`：T-lm-pre-1..5（管線不變量、NLL 排序、決定性、嵌入幾何、端到端解碼）
