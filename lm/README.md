# lm — 文字前端與語言模型層（修訂三版：語料審查與應用級分詞）

> 本套件在 `markov` 模組內，依賴根套件、`fep`、`ops`、`sheaf`，以及 core math／hashmap／env。
> 全部程式以 `///|` 區塊撰寫；不引入外部框架。預訓練仍暫停（見 `pause.mbt`），本文件只記錄現況。

## 一、模組一覽

| 模組 | 檔案 | 內容 |
|------|------|------|
| 正規化 | `norm.mbt` | `normalizeText`：控制字元清理、標點統一、空白摺疊；保留大小寫 |
| 預分詞 | `norm.mbt` | `preTokenize`：詞、數字（逐位）、縮寫、詞尾（ing／ed／ly）、符號、空白、特殊 token |
| 特殊 token | `norm.mbt` | `special_tokens()`：31 個；`legacy_special_alias()` 遷移舊 5 個 |
| 詞表目標 | `norm.mbt` | `brain1_vocab()`＝16,384、`brain2_vocab()`＝32,768、`merges_for_vocab()` |
| BPE（小） | `bpe.mbt` | `bpe_train`、`bpe_encode_piece`、`bpe_decode`、`bpe_vocab` 等 |
| BPE（大） | `bpe_big.mbt` | `bpe_word_freq`（計頻，與 `preTokenize` 同切分）、`bpe_train_freq`（增量最大堆）、`bpe_encode_prefix` |
| 因子化嵌入 | `factor_embed.mbt` | §5.1 葉表（256 位元組＋31 特殊＝287 葉）；詞向量＝葉向量和；輸出頭綁定 |
| 文法（ZDD 形式） | `grammar.mbt` | 11 個家族位元；13 種合法同時開啟組合；`grammar_mask_logits` 硬遮罩 |
| 預訓練（v4） | `pretrain.mbt` | 無梯度 PPMI 校準；預設 Brain-1 詞表 16,384 |
| 預訓練（v5） | `pretrain5.mbt` | SSM×槽庫；自然梯度校準（費雪截斷 Kf=128、共軛梯度）；預設 Brain-2 詞表 32,768 |
| 語料 I/O | `corpus/` | `load_gzip_text`（wasm／native） |
| 語料審查 | `audit/` | `moon run lm/audit --release --target native`：逐項量測（見第四節） |
| 測試用文字 | `sample_text.mbt` | `sample_text(reps)`：30 句確定性生成器，僅供測試與 demo |
| 訓練入口 | `train/` | 合併 en_k8 與 PD 補充語料；目前受 `pause.mbt` 暫停 |

## 二、分詞規則（應用級，第七部份）

- **正規化**：控制字元丟棄；彎引號、破折號、省略號統一為 ASCII；項目符號 `•` `‣` `◦` 映射為空白；全形 ASCII 轉半形；空白摺疊。**不做**大小寫摺疊、重音摺疊或連字展開（§6 限定）。
- **詞字元**：ASCII 字母、數字、底線；非 ASCII 中的字母（重音字母、連字 ﬁ、西里爾、希臘、CJK）亦為詞字元；Latin-1 標點與符號、一般標點、箭頭、數學、CJK 符號、圖形符號**不是**詞字元，各自成一個 piece。
- **數字**：逐位切分（`2026` → `2`、`0`、`2`、`6`），數字詞表不會膨脹。
- **縮寫**：`'s` `'t` `'re` `'ve` `'ll` `'d` `'m` 整段一個 piece（`don't` → `don`、`'t`）。
- **詞尾**：純 ASCII 字母詞，長度 ≥5，以 `ing`（詞幹 ≥3）、`ed`（詞幹 ≥3）、`ly`（詞幹 ≥4）結尾時切出詞尾；例外表（如 `thing`、`family`、`speed`、`only`）保持整詞。大小寫保留（`Running` → `Runn` ＋ `ing`）。
- **特殊 token**：最長優先，整體一個 piece，不可切分。

## 三、特殊 token（31 個）

- 規範 18（第六部份）：`<|system|> <|user|> <|assistant|> <|think|> </think> <|tool_call|> </tool_call> <|tool_result|> </tool_result> <|search|> </search> <|information|> </information> <|answer|> </answer> <|eos|>` ＋引用一對 `<|cite|> </cite>`（名稱為 agent 決定）。
- 新增 13（第七部份，agent 決定）：`<|pad|> <|bos|> <|sep|>`（批次與序列）；`<|tool_args|> </tool_args>`（工具參數）；`<|tool_error|> </tool_error>`（工具失敗）；`<|plan|> </plan>`、`<|verify|> </verify>`（規劃與驗證）；`<|backtrack|>`、`<|abstain|>`（回溯與棄答）。
- 舊 5 個平滑遷移（`legacy_special_alias`）。
- 文法家族 11 位：0 工具呼叫、1 工具結果、2 搜尋、3 資訊、4 答案、5 思考、6 引用、7 規劃、8 驗證、9 工具參數、10 工具錯誤。合法同時開啟組合 13 種；規劃、驗證只能在思考內；思考不得與答案並開；引用只能在答案內。

## 四、詞表與語料（實測）

- **詞表**：Brain-1 ＝ 256 位元組＋16,097 合併＋31 特殊 ＝ **16,384**；Brain-2 ＝ 256＋32,481＋31 ＝ **32,768**（unk 不計入）。
- **語料**：`lm/data/en_k8.txt.gz`（14.68M 字元，約 250 萬詞；內含 McGuffey 公版讀本與 CKLA 6–8 導讀及單元文本）＋ `lm/data/supp_pd_science.txt.gz`（Darwin《物種起源》、Huygens《Treatise on Light》，Gutenberg 公版，約 19.4 萬英文詞）。合併後約 299 萬詞，詞頻 41,000 餘個唯一 piece。
- **授權**：CKLA 第三方版權讀本（CC BY-NC-SA 4.0）**非商業限制**，未過濾，不可 commit、不可再分發；`en_k8` 目前未 commit。Utah 英語 10B 第三方全文未過濾，未入語料。

### 量測結果（合併語料，`moon run lm/audit --release --target native`）

| 項目 | Brain-1（16,384） | Brain-2（32,768） |
|------|------|------|
| 詞元總數 | 6,390,762 | 約 6.3M（同語料） |
| 每 piece 詞元比 | 1.021 | 1.005 |
| 詞出現中單一詞元比例 | 96.7% | 99.2% |
| 詞出現中 ≥3 詞元比例 | 0.88% | 0.19% |
| 出現 ≥30 次且 ≥3 詞元的詞 | 0 | 0 |
| 無損往返（不重複 piece） | 全部通過 | 全部通過 |
| unk 命中 | 0 | 0 |

- 詞尾切分：ing 65,709、ed 74,799、ly 26,081 次（合併語料）。
- **覆蓋缺口**（高中學術詞探針 30 個）：補充前 25 個出現、補充後 26 個；仍缺 `derivative`、`electron`、`polynomial`、`isotope`；化學與數學詞頻極低（`atom` 2、`equation` 1、`molecule` 0）。須以 CC／OER 或公版來源另行補足。

## 五、審查結論（§5.1、§5.2、§6 對照）

- **詞嵌入**：因子化葉表 287×d（d=128 時 36,736 參數），對稠密 V×d（2,097,152）約少 57 倍。**未完成**：v4 `pretrain.mbt` 與 v5 仍以 `embed_new`（稠密表）訓練，尚未接入 `factor_embed`。
- **最佳化器**：v4 為無梯度 PPMI 校準；v5 為自然梯度（`calibrate_ng`：費雪矩陣截斷 Kf=128、共軛梯度解、3 輪、lr 0.5、阻尼 0.05），不是 Adam／SGD。
- **標籤平移**：兩版皆以 `toks[i]` 為輸入、`toks[i+1]` 為目標，正確。
- **上下文視窗**：`n_ctx` 是 PPMI 上下文欄數（最高頻 token），**不是**序列注意力窗。稠密記憶體 Brain-1 為 16–64 MB，Brain-2 為 32–128 MB（f64）。序列注意力窗 128／512 在 `attn/` 另行實作。
- **特殊詞元**：31 個皆有獨立 id；語料中出現頻次為 0，平滑後仍為合法 id。

## 六、測試與驗證

- `moon test -p markov/lm`：107/107 通過（含 T-lm-norm-5/6/7、T-hctx-*）。
- `moon test --target all` 與 `--release`：wasm 504、wasm-gc 500、js 500 全部通過；native 504 中 492 通過、
  12 個 panic 測試回報 unsupported。
- `moon check --deny-warn` 通過。

## 七、未完成（誠實清單）

1. `factor_embed` 取代 v4／v5 的稠密嵌入（規劃 §5.1）。
2. 文法（`grammar`）接入 `decode.mbt` 的硬遮罩。
3. Utah 第三方全文過濾；初高中補齊（用戶自行於 Hugging Face 找付費資源）。
4. Brain-2 的 `token_ratio` 重算（Brain-1 已依 r ≈ 0.639 重算）。
5. 化學、數學、學術英語詞彙的 CC／OER 或公版來源。
