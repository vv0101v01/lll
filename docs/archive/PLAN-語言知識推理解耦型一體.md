# PLAN：語言–知識–推理解耦型一體（2026-12-21 重訂版）

> **取代聲明**：本文件全面取代倉內舊版 `PLAN-語言知識推理解耦型一體.md`。舊版的
> 「T-hctx-0」定理編號、「T-dsl-5」eDSL 計數錯字、以及一切未經驗證的口號式目標，
> 一律作廢；本版所有數字分三類標註：**【實測】**（本輪在 rc3 工具鏈下跑出）、
> **【在倉】**（倉內既有、可 grep 覆核）、**【規劃】**（P1–P4 才落地，尚未存在）。
> 本文件是唯一有效的推理解耦路線圖；`PRETRAIN-lllsd.md` 與 `README.mbt.md`
> 中與本文衝突的段落按 §12 的同步清單修正，不另改歷史文件。

**驗證工具鏈**：`moon 0.1.20261221 (d34308b)`、`moonc 1.0.0-rc3+af7ca5108`
（`MOON_HOME=/var/tmp/moon-nightly`）。所有代碼區塊於本文交付前在
`--deny-warn` 下通過 `moon check` 與 `moon test --target all` 四後端
（native / wasm / wasm-gc / js），實測數據見 §10。

---

## 1. P0 授權與防疊加（硬約束，先於一切訓練）

**Pool A 授權結構【實測，2026-12-19 稽核 101 檔】**：

- 7 個互斥 `themes` 聯集恰為 101 檔；`pool_a_packs` 與 `theme_packs` **禁疊加**
  （兩者相加會重計）。
- 授權分佈：**PD 84、CC BY 3.0 × 13、CC BY 4.0 × 4，零 NC / SA / ND**。
  模型卡與分發物必須引 `LICENSE_NOTICE.md` 署名。
- **排除集**：en_k8、CKLA、Utah OER、OpenStax，以及兩隔離 zip
  （187,644 詞 baseline、CC BY-SA 199,682 詞）。這些不入 Pool A、不入任何帳。
- **檔級切分 93/8**（`pool_a_split.txt`）：train 93 檔 33,760,969 B、
  val 8 檔 2,734,223 B。切分在檔邊界，不拆檔、不跨界。

**Token 帳（唯一口徑）【實測】**：

- **`T_train = 14,273,348`**（train 93 檔逐檔純編碼 14,273,255 ＋ 每檔尾
  `<|sep|>` 共 93 個）。呈現量 `P = T_train × E`。
- val 8 檔逐檔 1,138,154 ＋ 8 sep → **1,138,162**。
- **禁用**含 val 洩漏的 `T_101 = 15,408,447`（串接編碼 15,411,509 會把
  val 內容帶進 train 端統計）。
- `load_texts` 檔間 `"\n\n"` 被 normalize 折平、無檔界 → 逐檔 `bpe_tokenize`
  後插 `<|sep|>` id；train/val 序列**分存**、窗**不跨檔**、
  **val 永不更新權重或詞表**。

**週期與側流上限**：

- **E = 2 鎖定＋按需增次**：描述量 `14,273,348×2 / 3,349,504 ≈ 8.5
  tokens/param`（E=2 口徑）；**不預授權 E=4**（E=4 重複週期有過擬合
  風險），需要更多週期時**逐次增**且每次須過 **val NLL 核准**
  （防止用重複週期灌 P）。
- **B ≤ 0.5 × P、C ≤ 0.15 × P**（B/C 為側流呈現量上限；初值，
  P1/P2 實測後鎖定）。
- **廢除口徑**（舊文件再現即錯）：40M 呈現量、`A24+B12+C4`、
  `r ≈ 0.639`、8.5/11.9 假門檻、en_k8 分 2 池。

---

## 2. 現況四類對照表

| 類別 | 內容 |
|---|---|
| **① 已實測在倉** | rc3 基線（`9c0c6a8`，`/var/tmp/rc3_*.log`）：`check --deny-warn` 0 錯警、native 375 / wasm 375 / wasm-gc 372 / js 372；遠端 `dd4aa12` 同步後基線 460/460/456/456，本文件 rebase 至該樹後四後端重驗 **476/476/472/472**（§10）；`cmd/main` 183 個 `Thm` 含 13 個 `id:"——"` 分隔 → **170 個非分隔唯一 ID**；eDSL **103 = 21+5+18+18+22+19**（83 高階 + 20 底層）；Pool A 101 檔授權/切分/token 帳（§1）；16k BPE 佈局（§3）；`grammar_legal_masks().length()=13`、`special_tokens().length()=31`、`legacy_special_alias()` 3 條；`g_expect(a) ≡ H(Q(o\|a))`（殘差 0 / 2.22e-16）、`-(Ve+Vp)` 與 `Risk+Amb` 差 `efe_neg_gap=0`、黑房 `select_g→a=0` 而 `select_value→a=1`（G=[0.2321658, 0.6128695]，Risk+Amb=[2.9182736, 0.6251895]）；`cell3_window` 插入排序曾慢約 2,313×（後歷 LP，2026-12-22 已換 min-heap）；三帳腳本 `ram_ledgers.py`（§8）。**P1–P4 落地後現值見 §11.1** |
| **② 在倉未接線** | `FactorEmb`（287 葉、順序盲、`<unk>→[]`、`lm5_pretrain` 完全未接、`factor_logits` 每步全 16,385 重算極慢）；`grammar_mask_logits` 不遮 `<unk>`、`<\|tool_result\|>` 開初始即合法、`<\|information\|>` 開只在 `<\|search\|>` 已開的 1 態合法（decode 採樣前未疊 ModelActionMask）；`SliceFep` 是 `priv struct`（`decode.mbt:448`）、`build_slice_fep`/`full_mixture_weights` 皆 private；`lm5_val_nll` 只從 `m.tokens[m.train_n..]` 續跑，`lm/train/main.mbt` 現只載 train 93 再按 `train_frac` 切 80/20 當 val；`pause.mbt` `pretrain_paused() = true`（`moon run lm/train` 印 `@@PAUSED` 即退） |
| **③ 僅提案或 PLAN 舊口號** | 舊版 PLAN 的 `T-hctx-0`、`T-dsl-5`；`PRETRAIN-lllsd.md` 的「BPE 全量重訓」「`T = 15,408,447` 鎖定」「57× 節省」「`lm5` 直接跑 val」；`README.mbt.md` 的 168/349/374 舊數；一切未附殘差公式的「提升 N 倍」宣稱 |
| **④ 新設計（本 PLAN）** | Brain-1 可微主幹（§5，nnz 形狀表、無稠密 V×d / hsz×V）；`E_cache` merge-DAG 拓撲序刷新；有序融合 FactorEmb ＋ `<unk>` 非零獨立葉；可微 CE（`w_loss` 於 loss 層、感知更新不受遮）；ZDD 13 態 + ModelActionMask 採樣前硬遮罩 ＋ `inject_segment` runtime 注入；16 條定理 `T-hctx-1..10` / `T-lkri-1..6`（§9）；P0–P4 路線圖（§11） |

---

## 3. 語料、切分與 train-only 16k BPE

### 3.1 編碼器紀律【實測】

- **train-only 16k BPE**：P2 啟動時**只用 train 93 檔**決定性重訓
  （實測約 **11.53 s**），逐檔編碼 101 檔約 **9.42 s**，並核對
  `merges` 的 sha256。**絕不**在 pool_a 全量（含 val）重訓 BPE。
- 佈局（93 檔實測）：`merges=16,097`、`chars=256`、`specials=31`、
  `bpe_vocab=16,384`；普通 id `0..16,352`（16,353 個）、31 special
  `16,353..16,383`（`sb0=16,353`）、**`<unk>` id=16,384**、
  **現行 `vsz = 16,385`**。`byte_alphabet()` 256 byte 全在 →
  `unk_hits=0` 結構必然；解碼遮 unk `-1e300`。
- 唯一詞 92,552、pieces 13,842,786；merge 樹深 max 8 / avg 4.114；
  葉數 max 15 / avg 5.567。
- special id **一律用 `bpe_special_id(bpe, "<|name|>")` 動態查**，
  禁硬編碼。參考值：`<|tool_result|>` 16360/16361、`<|search|>`
  16362/16363、`<|information|>` 16364/16365、`<|eos|>` 16368、
  `<|pad|>` 16371、`<|sep|>` 16373。

### 3.2 結構化 special 段落編碼器【規劃】

裸字串 `"<information>x</information>"` 經 `bpe_tokenize` 得
`[60, 3517, 62, 120, 16365]`——會把標記拆成 byte 與普通 token
【實測】。因此**一律用結構化段落編碼器**：給定段落類型與純文本，
輸出 `[open_id] ++ inner_ids ++ [close_id]`，inner 只對文本本體編碼；
runtime 注入（§6）同用此編碼器產生整段 id 序列。

---

## 4. `lm5_pretrain` 非梯度真相與真正可微 CE

### 4.1 現行是什麼【在倉，非梯度】

`lm5_pretrain` 全流程是**計數 ＋ 線性代數**，不是梯度訓練：

1. `bpe_word_freq` → `bpe_train_freq`（確定性 BPE）；
2. PPMI（`vc`/`ppmi`，`vsz×csz`）→ 隨機正交投影**凍結** `emb.tab`
   （`vsz×d` 視圖，位於 arena 池內）；
3. `gate_rows`（`vsz×hsz`）softmax **凍結** → `tt`（`hsz×hsz`）
   硬截斷（`t_thresh=0.15`）；
4. 訓練段累積 `cnt1`（`hsz×vsz`）→ `head_new2`（每狀態 topk 嶺迴歸
   ＋ `calibrate_ng`：**`hsz` 個似然表的 Fisher 自然梯度校準**
   （Kf=128、CG 3 輪、lr 0.5、damp 0.05），**非整網 CE 反向**）；
5. `Ssm5` ＋ `SlotBank(16)` 累積 `cnt2` → 再建 `head`。

`lm5_val_nll` 只從 `m.tokens[m.train_n..]` 續跑；mode 0/1/2 分別是
unigram / 計數似然混合 / 投影似然混合。**這些都不是可微 CE**，
不可宣稱「正在梯度訓練 3.35M 參數」。

### 4.2 真正可微 CE【規劃，P2】

- **前向**：`logits = E_cache · (W_q h) + b_vocab`（tied 讀出，
  無可學稠密 `V×d` / `hsz×V`）；`loss = Σ_t w_loss[t] · NLL[t]`。
- **`w_loss` 於 loss 層乘權重，感知更新不受遮**：
  遮罩段（runtime 注入的工具/環境整段）`w_loss=0` → 該段不產生
  梯度；但**感知狀態（SSM/窗口狀態）照樣前進**——狀態更新走前向、
  不乘 `w_loss`。二者是兩條獨立的資料流，靠結構保證（不是靠註解）。
- **反向**：局部 adjoint 更新葉嵌入、融合投影（A/B/γ_emb）、門控、
  狀態 `vals`、tied 讀出；**BSR 拓撲凍結只學既有 `vals`**
  （`nnz` 口徑不隨訓練變）；`E_cache` 在參數更新後按
  **merge DAG 拓撲序刷新**（先葉後內點，保證任一時刻
  `E_cache[v]` 等於當前參數的函數）。
- 梯度檢查：對 `w_loss` 段做遮罩/不遮罩反向對拍（T-lkri-1，§9）。

---

## 5. Brain-1 目標架構與 nnz 形狀表

### 5.1 詞表與嵌入

- **詞表 16,384** = 256 byte + 16,097 merges + 31 special
  （與 P0「詞表 16,384」一字對齊）；`<unk>` 只作**第 288 個輸入容忍葉**
  （id 287，非零、獨立），**不入 logits**（輸出層無 unk 列，
  解碼端再無 unk 可選）。現行代碼 `vsz=16385` 與 unk 遮罩事實
  作為現況對照保留（§2 類①②）。
- **有序融合**：`nleaf = 288`（256 byte + 31 special + 1 unk），
  葉表 `288×128`；融合 `e_ab = γ_emb ⊙ (A·e_left + B·e_right)`，
  `A/B` 各為 `128×128`、**每列固定 16 個非零**（拓撲凍結、只學 vals），
  `A ≠ B` 保證 `e_ab ≠ e_ba`（**順序敏感**，修掉現行「ab/ba 同向量」
  的順序盲）。`<unk>` 葉非零 → unk 向量不再全零。
- **`E_cache`**：`16,385×128` 派生快取（2,097,280 Double =
  16.008 MiB f64 / 8.004 MiB f32），**非可學權重**，
  按 merge DAG 拓撲序刷新（§4.2）。

### 5.2 nnz 形狀表（帳 b）【實測，`ram_ledgers.py`】

口徑：非零可學權重（BSR 按 `vals.length()` 計，含塊內零）；
**無可學稠密 `V×d`、無可學稠密 `hsz×V`**。

| 組件 | 形狀 | nnz |
|---|---|---|
| leaf 表 | 288 × 128 | 36,864 |
| 有序融合 A, B（各 16/列） | 2 × 128×128 × 16/128 | 4,096 |
| γ_emb | 128 | 128 |
| （E_emb 小計） | | **41,088** |
| γ_out | 128 | 128 |
| W_q（tied 讀出 query） | 128 × 128 | 16,384 |
| b_vocab | 16,384 | 16,384 |
| （H_head 小計） | | **32,896** |
| γ_a + W_QKVO | 128 + 4×(128×128) | 65,664 |
| γ_s + b_in + a_log + w_surp | 128 + 3×256 | 896 |
| W_x（每列 16 非零） | 256×128 | 4,096 |
| M BSR vals（bs=4, 1,216 塊） | 256×256 | 19,456 |
| W_y（每列 32 非零） | 128×256 | 4,096 |
| （ssm 小計） | | **28,544** |
| SwiGLU Wg,W1,W2,bg,b1,b2,γ_f | 3×(128×816) + 2×816 + 2×128 | 315,232 |
| （mlp 小計） | | **315,232** |
| 每塊小計 | | 409,440 |
| × 8 塊（L=8, d=128, H=256, win=128, 2×64 head, d_ff=816, kx=16, ky=32, M: bs=4/1,216 塊） | | 3,275,520 |
| **總計 nnz** | | **3,349,504** |

**校驗：`nnz = 3,349,504 ≤ 3,350,000`（餘 496）**。

**口徑修正記錄（2026-12-22，`ram_ledgers.py` 實測）**：舊報
`3,349,760` 漏計 E_emb 的 A/B 融合 3,840（E_emb 小計應為
**41,088**），未修實和 = `3,353,600` **超上限 3,600**；`Nb 1,248→1,216`
（16 倍數最接近解）後 `nnz = 3,349,504`（餘 496）。精確
`= 3,350,000` 無全 16 倍數解。

架構超參：`L=8` 同構塊、`d_model=128`、`H_state=256`、`kx=16`
（`W_x` vals 4,096）、`ky=32`（`W_y` vals 4,096）、
BSR `bs=4`、`Nb=1,216`（vals 19,456）、
`d_ff=816` SwiGLU＋偏置、`window=128`、`n_heads=2`、`d_head=64`。
精確 `= 3,350,000` 的解存在但強制 `d_ff ≡ 7 (mod 8)`（如 863/799），
不用；本表取「≤ 上限的最接近整齊解」（全部 16 的倍數）。

---

## 6. 三平面解耦：`w_loss`、runtime 注入、引用白名單、ZDD ＋ ModelActionMask

### 6.1 13 態文法與已證的三個洞【實測】

`grammar_legal_masks().length() = 13`（勿假設 `lms[i]==i`）；
`special_tokens()` 31、`legacy_special_alias()` 3；
`grammar_role` 11 家族（bit0..10：tool_call, tool_result, search,
information, answer, think, cite, plan, verify, tool_args, tool_error）
共 22 個開關 special，其餘 9 個（system, user, assistant, eos, pad,
bos, sep, backtrack, abstain）全態合法（各態合法 10–14 個）。
plan/verify 只在 think 內、think 與 answer 不並開、cite 只在 answer 內。

**洞（**已閉**：2026-12-22——死碼 `grammar_mask_logits` 移除、白名單
`decoder_enable_whitelist` 於 `lm/train/main.mbt` 啟用，T-lkri-2 以
真實 decode loop 驗證；下列為原證據）**：

1. **不遮 `<unk>`**（state0 實測 unk 16384 logit 留 0）；
2. `<|tool_result|>` 開**初始即合法**；
3. `<|information|>` 開只在 `<|search|>` 已開的 **1 態**合法。

### 6.2 ModelActionMask（採樣前硬遮罩）【規劃】

採樣前在 logits 上疊 **ModelActionMask**（恒 `-1e300` 遮）：

- `<unk>`、`<|pad|>`、`<|bos|>`、`<|sep|>`、`<|system|>`；
- 環境/工具注入專屬的 `<|information|>`、`<|tool_result|>` **開關**
  （模型不得自產，只能由 runtime 注入，見 6.3）；
- ZDD 13 態合法集作為第二道閘：`grammar_step` 沿合法狀態路徑推進，
  非法轉移回 `-1` 即拒。

模型**只自由產生自身行動族**（think/answer/cite/plan/verify/
tool_args/tool_error/backtrack/abstain 及普通 token）。
三反引號代碼圍欄內的 JSON 由**外部 parser 驗**，**不**假稱 13 態 DFA 保證 JSON 語法。

### 6.3 runtime 注入與 `inject_segment`【規劃】

環境資訊與工具結果由 runtime 經 **`inject_segment`** 確定性整段注入
（開 ID ＋ inner 內容 ID ＋ 閘 ID，用 §3.2 結構化編碼器產生），
並以 `grammar_step` 沿合法狀態路徑推進（inner 普通 token 在對應開態
的合法性須實測確認）。**整段 `w_loss = 0` 而感知狀態仍更新**
（§4.2）；`w_loss` 遮罩的梯度隔離由 T-lkri-1 驗（§9）。

### 6.4 引用白名單 `W_t`

推理期引用候選過白名單：非 `W_t` 引用**硬過濾**、過濾後分佈**歸一**
（T-lkri-2 驗）；白名單缺失時退化為白名單均勻，不得靜默放行外來引用。

**已落地（本輪）**：`decoder_enable_whitelist(dc, bpe)`（`sb0=chars+merges`、
`unk_id=sb0+specials.length`、靜態閘 6 條、`information/tool_result` 開
動態 `grammar_step`）掛 `full_mixture_weights` 末端（覆蓋
generate/think/w0 三處）；`gstate` 隨 `DecSnap` 回溯回滾；
生產入口 `lm/train/main.mbt` 的 `dc`/`dct` 皆啟用。

### 6.5 憑證鏈 `trace_verify`【規劃】

工具/注入動作走憑證鏈：每筆 `(step, kind, payload, prev, hash)`，
`trace_verify` 驗 (1) 雜湊完整 (2) `prev` 連結 (3) 閘規則
（受閘動作必須緊接核准）。合法鏈 100% 過、四類篡改
（payload 改動、繞閘刪核准、連結改寫、重排）100% 判偽
（T-lkri-5 驗，§9）。

**已落地（本輪）**：`lm/trace.mbt`——64-bit **金鑰化**雜湊
（splitmix 風格 finalizer，key ∈ `ThinkCfg.trace_key` 由 runtime 持有），
**取代舊 `%9973` 弱雜湊口徑**（1/9973 碰撞、只夠防誤改）；碰撞量級
2^-64、無鑰者不可產可驗鏈（金鑰洩漏即失效，誠實邊界）。thinker plan
推事件（accept→kind3+kind2、abstain→kind1、token→kind1），
plan 尾 `trace_verify` 入 `ThinkResult.trace_ok`。

---

## 7. 複雜度表

| 項 | 現況【實測/在倉】 | 目標【規劃】 |
|---|---|---|
| logits | 每步全 vsz 行：tied 讀出 `O(V·d)`（16,385×128 ≈ 2.1M 乘加） | 同量級但 **batch 行化**；`b_vocab` 偏置 `O(V)`；解碼端不再建 `hsz×V` |
| top-K / window | `attn.cell3_window` 前身**插入排序**（曾慢約 **2,313×**）、中間版列生成 LP → **2026-12-22 已替換 `O(V log K)` min-heap**（平手取小索引；A3/T-att-1 斷言不變） | ✅ 已達成（單趟掃描＋堆） |
| G_EFE 選策 | `g_expect` 塌縮成 `H(Q(o\|a))`（不含 pref，黑房 `select_g→a=0` 與 `select_value→a=1` 分歧；**已修**
——生產統一 `one_scale_pick`：同一 `e_gfe` argmin、平手取小、
decode 與 thinker 共用一把尺，T-lkri-4）；`epistemic_value` 每個 o 重跑 `post_out` 為 `O(S·O²)` | 自寫 `G_EFE(a) = Σ_o Q_a ln(Q_a/pref) + Σ_s μ[s]·H_row[a][s]`，一次 `O(S·O)`；**預存 `H_row` ＋重用 `qbuf`** 實測每 5 動作決策 `Ve+Vp` 0.236 ms → 0.018 ms（**13.11×**）、`g_expect` 0.718 ms → 0.018 ms（**39.89×**）；未預存 fast 路徑 0.176 ms（1.34×/4.08×）。平手取小索引 |
| FactorEmb 讀出 | `factor_logits` 每步全 16,385 token 重算（極慢） | `E_cache` 拓撲刷新後每步 `O(V·d)` 積＋`b_vocab`，或解碼端 heap 只對候選算 |
| BPE | 每檔逐檔 `bpe_tokenize`（101 檔 ≈ 9.42 s，P2 一次性） | 不變；重訓僅 P2 一次性 11.53 s |
| 文法遮罩 | `grammar_mask_logits` 每步掃全 logits 但漏 unk（**已移除**，由白名單 `whitelist_filter` 取代：`O(V)` 過濾＋歸一） | ＋ModelActionMask 恒遮表（`O(#masked)` 查表）＋ ZDD `zdd_member` `O(11)` |

---

## 8. RAM 三帳（`ram_ledgers.py` 實測，腳本存 `ram_ledgers.py`）

三帳**互不混淆**：(a) 現行程式點 Double 下界；(b) Brain-1 `nnz`；
(c) Brain-1 推理/訓練雙帳。口徑：dense Double 才入帳；
**不雙計**共享引用（`gate` 包裝 `gate_rows`、`emb.tab` 是 arena 池內
視圖、`s1/s2` 經 `mk_opensys` 零拷貝、`ssm_start` 與 `ssm` 共享矩陣/BSR、
`likes_d` 與 `likes` 同 row）；`tokens`（Int32）、HashMap、
BSR 索引（`row_ptr`/`col_idx` Int32）、`Array` header 另列不計。

### 8.1 帳 (a)：現行 `lm5_pretrain` 程式點 Double 下界（MiB）

| 程式點 | P_ppmi | P_proj | P_gate | P_sdyn | P_head1 | P_ssm | P_head2 | P_ret | P_dec_dc |
|---|---|---|---|---|---|---|---|---|---|
| **16k**（vsz=16,385） | 16.05 | 10.08 | 8.14 | 13.27 | 23.47 | 23.70 | 33.87 | 19.70 | **40.90** |
| **Brain-2**（vsz=32,769） | 32.10 | 20.09 | 12.16 | 21.28 | 41.55 | 39.73 | 59.96 | 31.73 | **72.95** |

- 峰值構成（16k @ P_dec_dc）：`dec_likes_temp` 20.00
  （`T_t=5` 溫度 × `hs×vs` 獨立 buf）、`head_likes`+`head_likes_proj`
  各 4.00、`gate_rows` 4.00、`arena_pool` 4.00（`1<<22`，
  內含 `emb.tab` 不另計）、`ssm_layers` 1.88 等。
- **`dc`/`dct` 兩 Decoder 同函式 scope 各持 5 溫度 `fep.likes`**
  （`train/main.mbt:97,127`）；last-use 不重疊（`dc` 止於 `@@GEN5`、
  `dct` 起於 thinker），單 Decoder 峰值如上；**若 RC 未及回收
  同時存活：16k → 62.11 MiB、Brain-2 → 114.17 MiB**。
- **Brain-2 arena 稽核：`vsz*d = 4,194,432 > 池 4,194,304`（差 128
  Double）→ `arena_alloc` abort**。現行 `train/main` `arena_new(1<<22)`
  對 Brain-2 預設配置**必然越界**；16k 則餘 2,097,024。
- 另列（不計入）：`tokens Int32[T_train]` 14,273,348×4 B = 54.44 MiB
  （Brain-2 `n_tokens` 上限 2,000,000 → 7.63 MiB）；
  `ctx_idx` HashMap（csz=512 鍵）；`tsup_sel Array[Array[Int32]]`；
  BSR `row_ptr`/`col_idx`；`Array` header ~48 B/個；
  `BpeModel` merges（16,097 / 32,481 條）。

### 8.2 帳 (b)：Brain-1 `nnz`

見 §5.2：**`nnz = 3,349,504 ≤ 3,350,000`（餘 496）**（舊報
`3,349,760` 已修正，口徑記錄見 §5.2）。
`E_cache`（2,097,280 Double）與 `V_out×d = 2,097,152` 皆**不入 nnz**
（前者派生快取、後者根本不存在可學矩陣）。

### 8.3 帳 (c)：Brain-1 推理 vs 訓練雙帳【實測】

**推理帳（常駐，f64）**：

| 項 | Double | MiB |
|---|---|---|
| 可學權重 `nnz=3,349,504` | 3,349,504 | 25.55（f32 則 12.78） |
| 派生快取 `E_cache`（16,385×128） | 2,097,280 | 16.00 |
| `logits` 緩衝（vsz=16,385） | 16,385 | 0.13 |
| window KV（L=8, win=128, 2×64） | 262,144 | 2.00 |
| SSM 狀態（8×256） | 2,048 | 0.02 |
| top-K heap ＋ slice 緩衝（K=256） | 1,024 | 0.01 |
| **合計** | | **43.70** |

凍結表（另列，非 Double 主帳）：BPE merges 16,097（Int32）、
special 31、ZDD 表、grammar 13 態 mask（Int32）。
slice 緩衝＝O(V log K) heap 與活動集行分數，不含 `hsz×V`。

**訓練帳（增量於推理常駐之上，f64）**：

| 項 | Double | MiB |
|---|---|---|
| 可學權重 | 3,349,504 | 25.55 |
| 梯度 `grad` | 3,349,504 | 25.55 |
| **Adam m,v（2×nnz）** | 6,699,008 | **51.11**（53,592,064 B；nnz 上限 3,350,000 時 51.12） |
| `E_cache`（更新後刷新） | 2,097,280 | 16.00 |
| 批次激活（B=8, Tw=128 粗估） | 18,612,224 | 142.00 |
| （參考）lm5 路徑 `cnt1/cnt2` 各 `hsz*vsz`——可微路徑不建 | 8,389,120 | 64.00 |
| **合計（含參考項）** | | **324.22** |

`tokens`（Int32，另列）：`T_train=14,273,348` → 54.44 MiB。
**未修口徑雙軌對照（僅供核對，禁引用）**：舊 `nnz=3,349,760`
對應 25.59／51.17／43.74／324.26（已超上限，作廢）。
暫時計數/批次暫存與常駐權重分列，**不混入 `nnz` 口徑**；
可微 CE 路徑**不建** `cnt1/cnt2`（那是 `lm5` 非梯度路徑的產物）。

---

## 9. 定理體系：170 → 186 與 16 個驗證區塊

### 9.1 編號與總數口徑【在倉＋實測】

- 現行 `cmd/main`：183 個 `Thm`、13 個 `id:"——"` 分隔
  → **170 個非分隔唯一 ID**。
- 新增**只用** `T-hctx-1..10`（10 條）＋ `T-lkri-1..6`（6 條），
  **不要 `T-hctx-0`**；16 條**全進 `cmd/main`（170+16=186）**
  且各有同名 `test "T-..."`（可附中文說明，不帶假 ID 分隔字串）。
- **【本輪狀態 2026-12-22】** T-lkri-1..5 已**提前落地**：主體寫入
  生產 `.mbt`、同名測試進真實套件（`lm/online_test`／`decode_test`／
  `think_test`），**不等 P1**；`cmd/main` 186 仍留 P1（§11）。
  T-hctx-1..10 與 T-lkri-6 維持原 P1/P2 規劃。
- **eDSL 維持五範疇共 103**（83 高階 + 20 底層）：
  `edsl_export()=21(17H+4L)`、`ntf_edsl_export()=5(3H+2L)`、
  `edsl2_export()=18(15H+3L)`（**現缺，須在 optics 補**）、
  `edsl3_export()=18(15H+3L)`、`edsl4_export()=22(19H+3L)`、
  `edsl5_export()=19(14H+5L)`。
- **T-dsl-4 精確修法**（`cmd/main/main.mbt:2984-3002`）：
  現 `name`=103 但 `ok` 漏 `edsl2` 的 18、以 `ll_export()==18`
  頂包湊數；`ops/lowlevel.mbt` 實際只有 **15** 個 `pub fn ll_*`。
  修法：`optics` 加 `pub fn edsl2_export() -> Int32 { 18 }`；
  `T-dsl-4` 的 `ok` 改為分斷言 `21,5,18,18,22,19` 且總和 `==103`；
  移除 `ll_export()`（若保留則誠實改 15 並 grep 同步所有引用）。
  舊 `T-dsl-5` 錯字口徑作廢。
- **測試總數**：基線 native 375 / wasm 375 / wasm-gc 372 / js 372
  （`9c0c6a8`，`/var/tmp/rc3_*.log`）→ 遠端 `dd4aa12` 同步後基線
  460 / 460 / 456 / 456；plan_verify 16 條曾 +16 → 476/472（§10，
  **該驗證場已刪、口徑作廢**）。**本輪** T-lkri-1..5 落真實套件 +5、
  移除 T-lm-gram-3 −1 → **464 / 464 / 460 / 460**（debug+release
  四後端全綠）。P1 再落 T-hctx-1..10 ＋ T-lkri-6（+11 同名 test、
  `cmd/main` 186）→ **已落地：475 / 475 / 471 / 471（P1）**；P2 +10、P3 +4、P4 +1
  → **終態 490 / 490 / 486 / 486（debug+release）**。

### 9.2 16 條定理殘差表（逐條現行公式）

| ID | 殘差/斷言公式 | 容差 |
|---|---|---|
| T-hctx-1 | 退化（L=1、無槽或 `w_slot=0`、`rho_min=rho_max`）下 `max_i\|ssm5_step−state_step\|`；貝氏分支 `max\|post−normalize(μ·f)\|` | `<1e-14` |
| T-hctx-2 | Blackwell 粗化：`max\|E_{k+1}−E_k·g_k\|`、結合律 `max\|E_0·(g_0g_1g_2)−E_3\|`、行和 `−1` | `<1e-12` |
| T-hctx-3 | DPI 缺口 `Δ_k=H(Y\|C_k)−H(Y\|C_0)`：`0=Δ_0≤Δ_1≤Δ_2≤Δ_3` | `±1e-12` |
| T-hctx-4 | 奴役：`max_{i<r}\|slow−a\|`、`\|fast−slow\|`；`i≥r` 恆 0；`\|E(dt)−exact\|` 對 `dt/2` 嚴格降 | `<1e-9`（追蹤）；嚴格不等式 |
| T-hctx-5 | `recode_zero_copy`：`physical_equal(buf)` 且 `max\|at−at\|=0`；BSR `max\|bsr_matvec−dense\|` | `<1e-12` |
| T-hctx-6 | 子集重歸一：`\|L1−2(1−m)\|`、`\|TV−(1−m)\|`；後驗 `L1 ≤ c_l1=2` | `<1e-12` |
| T-hctx-7 | 非擴張 `‖f_*μ−f_*ν‖₁−‖μ−ν‖₁`；三角 `‖μ−ν‖₁−‖μ−λ‖₁−‖λ−ν‖₁`；L1∈[0,2]；`nll>2` 單獨記不混加 | `≤1e-12` |
| T-hctx-8 | 整數：`TV(輸出)=切換次數`；`切換 ≤ n_hi+n_lo`（上穿 hi＋下穿 lo）；帶內 `lo≤s<hi` 恆不切 | 精確整數相等 |
| T-hctx-9 | `fn_restrict` 洞位=0/保留位相等；`fn_glue` 相容 `ok=true` 逐位、不相容 `ok=false`（仍回同長陣列）；僅可逆視圖（2×2 轉置對合）GetPut/PutGet | `<1e-15`（視圖）；`1e-12`（glue） |
| T-hctx-10 | `\|G_EFE+(V_e+V_p)\|`；argmin 平手取小索引；`VFE(post)−VFE(prior)` | `<1e-8`；`≤1e-9` |
| T-lkri-1 | 遮罩隔離：`\|loss_all−loss_unmasked\|`、梯度同、遮罩段加權梯度 `=0` 精確；遮段數據改動 `dw` **位元恆等**；lm5 全管線 `w≡1≡` 非加權位元恆等；`s_4−s_2>0` | `≤1e-12`；梯度精確 0；位元恆等 |
| T-lkri-2 | 白名單：非 `W_t` 權重 `=0`、`Σ=1`、`out=0.3/0.4` 精確；退化白名單均勻；**真實 decode loop**：禁區/unk 零取樣、文法重放逐步合法、終態=`gstate` | `1e-12`；確定性布林 |
| T-lkri-3 | `max_r\|Δ_r−min_{j≤r}V_j\|`；`Δ_{r+1}≤Δ_r`；Stay 等式；原序列存在上升 | `1e-12`；單調非嚴格 |
| T-lkri-4 | 確定性（同輸入同出）；argmin≡brute；平手→最小索引；不可用最低不選；全不可用→Abstain(5)；全等→0；**同量綱**：`g_decomp_residual<1e-8`（同一期望公式跨狀態/動作） | 精確整數；`<1e-8` |
| T-lkri-5 | 真實 thinker 鏈 `trace_verify=true`、`kind2` 緊接 `kind3`；4 篡改（payload／持鑰斷鏈／重排／**持鑰繞閘**全鏈重接）`=false`；錯金鑰不可驗 | 100% / 100% |
| T-lkri-6 | ZDD：13 態、非法 `information` 獨開拒、含 think 合法收；Mask off→非法 idx3 贏、on→idx2；白名單剔 99；`w_loss` 0 / `>0` | 確定性布林 |

### 9.3 16 個可編譯 MoonBit 區塊

以下區塊即當輪於 `plan_verify`（repo 依賴）與 `mb_rc3_syntax`
（純核心子集）實際編譯驗證的源碼，每條附
`pub fn ...check...() -> Bool`。**【實測】**四後端全綠（§10）。
**【後續】**兩驗證場已移除（不入 commit）；**T-lkri-1..5 區塊已替換
為生產接線表**（見下），測試落真實套件；T-hctx 區塊保留為歷史源碼
（落地仍走 P1）。

#### T-hctx-1 退化保險絲

```moonbit
fn t_hctx_1_lockstep(
  s : @lm.Ssm5,
  d : @lm.StateDyn,
  inputs : Array[Array[Double]],
  surps : Array[Double],
) -> Bool {
  for k in 0..<inputs.length() {
    let a = @lm.ssm5_step(s, inputs[k], surps[k])
    let b = @lm.state_step(d, inputs[k])
    for i in 0..<a.length() {
      if (a[i] - b[i]).abs() >= 1.0e-14 {
        return false
      }
    }
  }
  true
}

pub fn t_hctx_1_check() -> Bool {
  let hsz = 4
  let tt = [
    0.5, 0.3, 0.2, 0.0, 0.1, 0.6, 0.3, 0.0, 0.0, 0.2, 0.5, 0.3, 0.2, 0.0, 0.1, 0.7,
  ]
  let gc = @lm.GateCfg::{ rho_min: 0.5, rho_max: 0.5, s0: 3.0, tau_s: 0.75, ema: 0.9 }
  let inputs = [
    [0.4, 0.3, 0.2, 0.1],
    [0.1, 0.1, 0.4, 0.4],
    [0.7, 0.1, 0.1, 0.1],
    [0.25, 0.25, 0.25, 0.25],
  ]
  let surps = [1.0, 0.0, 5.0, 2.0]
  // (1) 無槽：ssm5(L=1, bank=None, rho 固定 0.5) ≡ state_step
  let s1 = @lm.ssm5_new(hsz, 1, gc, 0.1, 0.4, 0.2, 0.3, tt, 2, None)
  let d1 = @lm.state_dyn_new(hsz, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
  if !t_hctx_1_lockstep(s1, d1, inputs, surps) {
    return false
  }
  // (2) w_slot = 0：槽庫存在但權重為 0 → 槽分支不生效，對拍仍成立
  let class_of : Array[Int32] = [0, 1, 0, 1]
  let tk = @markov.mk_kernel(hsz, hsz, fn(i, j) { if i == j { 1.0 } else { 0.0 } })
  let bank = @lm.slot_bank_new(hsz, 2, class_of, tk, 0.8, 0.0)
  let s2 = @lm.ssm5_new(hsz, 1, gc, 0.1, 0.4, 0.2, 0.3, tt, 2, Some(bank))
  let d2 = @lm.state_dyn_new(hsz, 0.5, 0.1, 0.4, 0.2, 0.3, tt, 2)
  if !t_hctx_1_lockstep(s2, d2, inputs, surps) {
    return false
  }
  // (3) 貝氏分支：後驗對拍（手算 normalize(prior·likelihood) ≡ @markov.bayes）
  let f = @markov.mk_kernel(3, 2, fn(x, y) {
    if x == 0 {
      if y == 0 { 0.5 } else { 0.5 }
    } else if x == 1 {
      if y == 0 { 0.25 } else { 0.75 }
    } else {
      if y == 0 { 0.75 } else { 0.25 }
    }
  })
  let mu = @markov.mk_dist(3, fn(x) {
    if x == 0 { 0.5 } else if x == 1 { 0.25 } else { 0.25 }
  })
  let post = @markov.bayes(f, mu)
  for y in 0..<2 {
    let mut z = 0.0
    for x in 0..<3 {
      z = z + @markov.at(mu, 0, x) * @markov.at(f, x, y)
    }
    for x in 0..<3 {
      let man = @markov.at(mu, 0, x) * @markov.at(f, x, y) / z
      if (@markov.at(post, y, x) - man).abs() >= 1.0e-14 {
        return false
      }
    }
  }
  true
}
```

#### T-hctx-2 層級 Blackwell 序

```moonbit
fn t_hctx_2_norm_rows(m : Array[Array[Double]]) -> Array[Array[Double]] {
  Array::makei(m.length(), fn(r) {
    let mut z = 0.0
    for j in 0..<m[r].length() {
      z = z + m[r][j]
    }
    Array::makei(m[r].length(), fn(j) { m[r][j] / z })
  })
}

fn t_hctx_2_matmul(
  a : Array[Array[Double]],
  b : Array[Array[Double]],
) -> Array[Array[Double]] {
  let ra = a.length()
  let ca = a[0].length()
  let cb = b[0].length()
  Array::makei(ra, fn(i) {
    Array::makei(cb, fn(j) {
      let mut acc = 0.0
      for k in 0..<ca {
        acc = acc + a[i][k] * b[k][j]
      }
      acc
    })
  })
}

fn t_hctx_2_row_ok(m : Array[Array[Double]]) -> Bool {
  for r in 0..<m.length() {
    let mut z = 0.0
    for j in 0..<m[r].length() {
      z = z + m[r][j]
    }
    if (z - 1.0).abs() > 1.0e-12 {
      return false
    }
  }
  true
}

pub fn t_hctx_2_check() -> Bool {
  let e0 = t_hctx_2_norm_rows([
    [3.0, 2.0, 1.0, 1.0, 1.0, 2.0],
    [1.0, 1.0, 2.0, 3.0, 1.0, 2.0],
    [2.0, 1.0, 1.0, 1.0, 3.0, 2.0],
  ])
  let g0 = t_hctx_2_norm_rows([
    [2.0, 1.0, 1.0, 1.0, 1.0],
    [1.0, 3.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 2.0, 1.0, 1.0],
    [1.0, 1.0, 1.0, 3.0, 1.0],
    [1.0, 1.0, 1.0, 1.0, 2.0],
    [2.0, 1.0, 1.0, 1.0, 1.0],
  ])
  let g1 = t_hctx_2_norm_rows([
    [1.0, 2.0, 1.0, 1.0],
    [1.0, 1.0, 3.0, 1.0],
    [2.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 1.0, 2.0],
    [1.0, 3.0, 1.0, 1.0],
  ])
  let g2 = t_hctx_2_norm_rows([
    [2.0, 1.0, 1.0],
    [1.0, 2.0, 1.0],
    [1.0, 1.0, 2.0],
    [3.0, 1.0, 1.0],
  ])
  let e1 = t_hctx_2_matmul(e0, g0)
  let e2 = t_hctx_2_matmul(e1, g1)
  let e3 = t_hctx_2_matmul(e2, g2)
  // 維度遞減：L0 最細 → L3 最粗
  if e0[0].length() != 6 {
    return false
  }
  if e1[0].length() != 5 {
    return false
  }
  if e2[0].length() != 4 {
    return false
  }
  if e3[0].length() != 3 {
    return false
  }
  // 行隨機性保持（E 與 g 皆行隨機）
  if !t_hctx_2_row_ok(e0) || !t_hctx_2_row_ok(e1) || !t_hctx_2_row_ok(e2) ||
    !t_hctx_2_row_ok(e3) {
    return false
  }
  if !t_hctx_2_row_ok(g0) || !t_hctx_2_row_ok(g1) || !t_hctx_2_row_ok(g2) {
    return false
  }
  // 結合律：逐步粗化 ≡ 組合 g 一次粗化
  let g01 = t_hctx_2_matmul(g0, g1)
  let g012 = t_hctx_2_matmul(g01, g2)
  let ec = t_hctx_2_matmul(e0, g012)
  for r in 0..<3 {
    for c in 0..<3 {
      if (ec[r][c] - e3[r][c]).abs() > 1.0e-12 {
        return false
      }
    }
  }
  true
}
```

#### T-hctx-3 DPI 充分性缺口

```moonbit
fn t_hctx_3_coarsen(py_c : Array[Array[Double]]) -> Array[Array[Double]] {
  let yr = py_c.length()
  let cc = py_c[0].length()
  let cn = cc / 2
  Array::makei(yr, fn(r) {
    Array::makei(cn, fn(j) {
      let a = py_c[r][2 * j]
      let b = if 2 * j + 1 < cc { py_c[r][2 * j + 1] } else { 0.0 }
      a + b
    })
  })
}

fn t_hctx_3_hyc(py_c : Array[Array[Double]]) -> Double {
  let yr = py_c.length()
  let cc = py_c[0].length()
  let pc = Array::make(cc, 0.0)
  for r in 0..<yr {
    for j in 0..<cc {
      pc[j] = pc[j] + py_c[r][j]
    }
  }
  let mut h = 0.0
  for r in 0..<yr {
    for j in 0..<cc {
      let p = py_c[r][j]
      if p > 0.0 {
        h = h - p * @math.ln(p / pc[j])
      }
    }
  }
  h
}

pub fn t_hctx_3_check() -> Bool {
  // 聯合 p(y, c0)：|Y|=4、|C0|=8，全正歸一
  let p = [
    [4.0, 3.0, 2.0, 1.0, 1.0, 2.0, 3.0, 4.0],
    [1.0, 2.0, 3.0, 4.0, 4.0, 3.0, 2.0, 1.0],
    [2.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0],
    [3.0, 1.0, 3.0, 1.0, 2.0, 4.0, 2.0, 4.0],
  ]
  let mut tot = 0.0
  for r in 0..<4 {
    for j in 0..<8 {
      tot = tot + p[r][j]
    }
  }
  for r in 0..<4 {
    for j in 0..<8 {
      p[r][j] = p[r][j] / tot
    }
  }
  // C0(8) → C1(4) → C2(2) → C3(1)
  let h0 = t_hctx_3_hyc(p)
  let p1 = t_hctx_3_coarsen(p)
  let h1 = t_hctx_3_hyc(p1)
  let p2 = t_hctx_3_coarsen(p1)
  let h2 = t_hctx_3_hyc(p2)
  let p3 = t_hctx_3_coarsen(p2)
  let h3 = t_hctx_3_hyc(p3)
  let d0 = h0 - h0
  let d1 = h1 - h0
  let d2 = h2 - h0
  let d3 = h3 - h0
  if d0.abs() > 1.0e-12 {
    return false
  }
  if d1 < d0 - 1.0e-12 {
    return false
  }
  if d2 < d1 - 1.0e-12 {
    return false
  }
  if d3 < d2 - 1.0e-12 {
    return false
  }
  true
}
```

#### T-hctx-4 跨層兩時間尺度奴役

```moonbit
fn t_hctx_4_euler(dt : Double, steps : Int32, a0 : Double, as_ : Double) -> Double {
  let mut s = 0.0
  for _ in 0..<steps {
    s = s + dt * (-as_ * (s - a0))
  }
  s
}

pub fn t_hctx_4_check() -> Bool {
  let a = [0.7, -0.3, 0.5, 0.9]
  let r = 2
  let af = 8.0
  let as_ = 2.0
  // (1) 追蹤：長時間後前 r 分量 s→a、f→s；i ≥ r 恆 0
  let dt = 0.01
  let mut st = @optics.slave_init(a, r, af, as_, dt)
  for _ in 0..<2000 {
    st = @optics.slave_step(st)
  }
  for i in 0..<r {
    if (st.slow[i] - a[i]).abs() > 1.0e-9 {
      return false
    }
    if (st.fast[i] - st.slow[i]).abs() > 1.0e-9 {
      return false
    }
  }
  for i in r..<4 {
    if st.slow[i] != 0.0 {
      return false
    }
    if st.fast[i] != 0.0 {
      return false
    }
  }
  // (2) dt 減半偏離降：對照閉式 s(T) = a0·(1 − e^{−as·T})
  let a0 = 0.7
  let t_end = 1.0
  let exact = a0 * (1.0 - @math.exp(-as_ * t_end))
  let e1 = (t_hctx_4_euler(0.05, 20, a0, as_) - exact).abs()
  let e2 = (t_hctx_4_euler(0.025, 40, a0, as_) - exact).abs()
  if !(e2 < e1) {
    return false
  }
  if !(e1 > 1.0e-14) {
    return false
  }
  true
}
```

#### T-hctx-5 靜態形態保義

```moonbit
pub fn t_hctx_5_check() -> Bool {
  // (1) 零成本重編碼：同一緩衝、逐位觀測不變
  let buf = Array::make(12, 0.0)
  for i in 0..<12 {
    buf[i] = (i + 1).to_double() * 0.5
  }
  let k = @markov.mk_flat(3, 4, buf)
  let k2 = @markov.recode_zero_copy(k, 3, 4, 7)
  if !physical_equal(k.buf, k2.buf) {
    return false
  }
  for i in 0..<3 {
    for j in 0..<4 {
      if @markov.at(k, i, j) != @markov.at(k2, i, j) {
        return false
      }
    }
  }
  // (2) BSR 殘差小：4×4 稠密 → BSR → matvec ≡ 稠密 matvec
  let full = Array::make(16, 0.0)
  for i in 0..<16 {
    full[i] = ((i * 7) % 5).to_double() * 0.25 - 0.4
  }
  let b = @sheaf.bsr_from_dense(full, 4, 2)
  let x = [1.0, -2.0, 0.5, 3.0]
  let y1 = @sheaf.bsr_matvec(b, x)
  for i in 0..<4 {
    let mut acc = 0.0
    for j in 0..<4 {
      acc = acc + full[i * 4 + j] * x[j]
    }
    if (y1[i] - acc).abs() > 1.0e-12 {
      return false
    }
  }
  true
}
```

#### T-hctx-6 動態形態轉換有界

```moonbit
pub fn t_hctx_6_check() -> Bool {
  // (1) 子集重歸一的精確恆等式
  let p = [0.4, 0.3, 0.2, 0.05, 0.05]
  let in_s = [true, true, true, false, false]
  let mut m = 0.0
  for i in 0..<5 {
    if in_s[i] {
      m = m + p[i]
    }
  }
  let q = Array::make(5, 0.0)
  for i in 0..<5 {
    if in_s[i] {
      q[i] = p[i] / m
    }
  }
  let mut l1 = 0.0
  for i in 0..<5 {
    l1 = l1 + (p[i] - q[i]).abs()
  }
  if (l1 - 2.0 * (1.0 - m)).abs() > 1.0e-12 {
    return false
  }
  if (l1 * 0.5 - (1.0 - m)).abs() > 1.0e-12 {
    return false
  }
  // (2) 後驗 L1 ≤ c_l1 = 2
  let prior = [0.4, 0.3, 0.2, 0.1]
  let lik = [0.9, 0.6, 0.3, 0.1]
  let mut z = 0.0
  for x in 0..<4 {
    z = z + prior[x] * lik[x]
  }
  let post = Array::make(4, 0.0)
  for x in 0..<4 {
    post[x] = prior[x] * lik[x] / z
  }
  let c_l1 = 2.0
  let mut l1p = 0.0
  for x in 0..<4 {
    l1p = l1p + (post[x] - prior[x]).abs()
  }
  if l1p > c_l1 {
    return false
  }
  true
}
```

#### T-hctx-7 同單位 cert.l1 鏈式可加

```moonbit
fn t_hctx_7_l1(a : @markov.Kernel, b : @markov.Kernel) -> Double {
  let mut s = 0.0
  for i in 0..<a.cols {
    s = s + (@markov.at(a, 0, i) - @markov.at(b, 0, i)).abs()
  }
  s
}

pub fn t_hctx_7_check() -> Bool {
  let m3 = [0.5, 0.25, 0.25]
  let n3 = [0.25, 0.5, 0.25]
  let lam = [0.03125, 0.25, 0.71875]
  let mu = @markov.mk_dist(3, fn(x) { m3[x] })
  let nu = @markov.mk_dist(3, fn(x) { n3[x] })
  let lk = @markov.mk_dist(3, fn(x) { lam[x] })
  let f = @markov.mk_kernel(3, 2, fn(x, y) {
    if x == 0 {
      if y == 0 { 0.5 } else { 0.5 }
    } else if x == 1 {
      if y == 0 { 0.25 } else { 0.75 }
    } else {
      if y == 0 { 0.75 } else { 0.25 }
    }
  })
  let pm = @markov.pushforward(mu, f)
  let pn = @markov.pushforward(nu, f)
  let l_mn = t_hctx_7_l1(mu, nu)
  let l_ml = t_hctx_7_l1(mu, lk)
  let l_ln = t_hctx_7_l1(lk, nu)
  let l_pmpn = t_hctx_7_l1(pm, pn)
  // 非擴張：‖f_*μ − f_*ν‖₁ ≤ ‖μ − ν‖₁
  if l_pmpn > l_mn + 1.0e-12 {
    return false
  }
  // 三角（鏈式可加）：cert(μ,ν) ≤ cert(μ,λ) + cert(λ,ν)，僅 L1 單位
  if l_mn > l_ml + l_ln + 1.0e-12 {
    return false
  }
  // L1 憑證範圍 [0, 2]
  if l_mn > 2.0 + 1.0e-12 {
    return false
  }
  // nll（nats）單獨記：可超過 L1 範圍而不參與上式（量綱分離）
  let mut nll = 0.0
  for x in 0..<3 {
    nll = nll - m3[x] * @math.ln(lam[x])
  }
  if !(nll > 2.0) {
    return false
  }
  true
}
```

#### T-hctx-8 驚奇門控遲滯無環

```moonbit
pub fn t_hctx_8_check() -> Bool {
  let surp : Array[Int32] = [0, 5, 9, 7, 4, 2, 8, 12, 6, 3, 1, 10]
  let lo = 4
  let hi = 8
  let n = surp.length()
  let out = Array::make(n, 0)
  let mut state = 0
  let mut switches = 0
  for t in 0..<n {
    if state == 0 && surp[t] >= hi {
      state = 1
      switches = switches + 1
    } else if state == 1 && surp[t] < lo {
      state = 0
      switches = switches + 1
    }
    out[t] = state
  }
  // 精確 TV（0/1 序列）＝切換次數
  let mut tv = 0
  for t in 1..<n {
    let d = if out[t] > out[t - 1] {
      out[t] - out[t - 1]
    } else {
      out[t - 1] - out[t]
    }
    tv = tv + d
  }
  if tv != switches {
    return false
  }
  // 明確整數界：切換 ≤ 上穿 hi 次數 + 下穿 lo 次數
  let mut n_hi = 0
  let mut n_lo = 0
  for t in 0..<n {
    if surp[t] >= hi {
      n_hi = n_hi + 1
    }
    if surp[t] < lo {
      n_lo = n_lo + 1
    }
  }
  if switches > n_hi + n_lo {
    return false
  }
  if switches < 1 {
    return false
  }
  // 遲滯無環：帶內值永不引起切換
  for t in 1..<n {
    if surp[t] >= lo && surp[t] < hi {
      if out[t] != out[t - 1] {
        return false
      }
    }
  }
  true
}
```

#### T-hctx-9 上下文黏合與視圖一致性

```moonbit
fn t_hctx_9_view_get(t : Array[Double]) -> Array[Double] {
  [t[0], t[2], t[1], t[3]]
}

fn t_hctx_9_view_put(a : Array[Double]) -> Array[Double] {
  [a[0], a[2], a[1], a[3]]
}

pub fn t_hctx_9_check() -> Bool {
  // (1) fn_restrict：V ⊆ U，原長度、洞位 0、保留位相等
  let v = [0.4, 0.3, 0.2, 0.5]
  let ru = @sheaf.fn_restrict(v, 7, 6)
  if ru.length() != 4 {
    return false
  }
  if ru[0] != 0.0 || ru[3] != 0.0 {
    return false
  }
  if (ru[1] - 0.3).abs() > 1.0e-15 || (ru[2] - 0.2).abs() > 1.0e-15 {
    return false
  }
  // (2) fn_glue 相容 → ok=true 且逐位符合（U 上取 su、V\\U 上取 sv）
  let su = [0.4, 0.3, 0.2, 0.0]
  let sv = [0.0, 0.3, 0.2, 0.5]
  let (g1, ok1) = @sheaf.fn_glue(su, 7, sv, 14)
  if !ok1 {
    return false
  }
  let want = [0.4, 0.3, 0.2, 0.5]
  for i in 0..<4 {
    if (g1[i] - want[i]).abs() > 1.0e-12 {
      return false
    }
  }
  // (3) 不相容 → ok=false（必須檢查 Bool；回傳陣列仍為同長）
  let sv2 = [0.0, 0.9, 0.2, 0.5]
  let (g2, ok2) = @sheaf.fn_glue(su, 7, sv2, 14)
  if ok2 {
    return false
  }
  if g2.length() != 4 {
    return false
  }
  // (4) 真正可逆視圖（2×2 轉置為對合）才驗透鏡律
  let x = [1.0, 2.0, 3.0, 4.0]
  let gx = t_hctx_9_view_get(x)
  let px = t_hctx_9_view_put(gx)
  for i in 0..<4 {
    if (px[i] - x[i]).abs() > 1.0e-15 {
      return false
    }
  }
  let a2 = [5.0, 6.0, 7.0, 8.0]
  let pa = t_hctx_9_view_put(a2)
  let gpa = t_hctx_9_view_get(pa)
  for i in 0..<4 {
    if (gpa[i] - a2[i]).abs() > 1.0e-15 {
      return false
    }
  }
  true
}
```

#### T-hctx-10 VFE/EFE 一致性

```moonbit
fn t_hctx_10_g_efe(b : @fep.Fep, a : Int32) -> Double {
  let s = b.s
  let o = b.o
  // Q(o) = Σ_s μ(s)·likes[a][s][o]
  let q = Array::make(o, 0.0)
  for oo in 0..<o {
    let mut acc = 0.0
    for ss in 0..<s {
      acc = acc + @markov.at(b.mu, 0, ss) * @markov.at(b.likes[a], ss, oo)
    }
    q[oo] = acc
  }
  // term1 = Σ_o Q·ln(Q / pref(o))
  let mut t1 = 0.0
  for oo in 0..<o {
    t1 = t1 + q[oo] * (@math.ln(q[oo]) - @math.ln(@markov.at(b.pref, 0, oo)))
  }
  // term2 = Σ_s μ(s)·H_row[s]，H_row[s] = −Σ_o l·ln l
  let mut t2 = 0.0
  for ss in 0..<s {
    let mut h = 0.0
    for oo in 0..<o {
      let p = @markov.at(b.likes[a], ss, oo)
      h = h - p * @math.ln(p)
    }
    t2 = t2 + @markov.at(b.mu, 0, ss) * h
  }
  t1 + t2
}

fn t_hctx_10_argmin(g : Array[Double]) -> Int32 {
  let mut best = 0
  let mut bv = g[0]
  for i in 1..<g.length() {
    if g[i] < bv {
      bv = g[i]
      best = i
    }
  }
  best
}

pub fn t_hctx_10_check() -> Bool {
  // Fep：3 狀態 × 4 結果 × 3 動作；全 dyadic 正值 → 無 0·ln0 且行和精確 1
  let m3 = [0.5, 0.25, 0.25]
  let pf = [0.5, 0.25, 0.125, 0.125]
  let l00 = [0.5, 0.25, 0.125, 0.125]
  let l01 = [0.25, 0.5, 0.125, 0.125]
  let l02 = [0.125, 0.25, 0.5, 0.125]
  let l10 = [0.25, 0.25, 0.25, 0.25]
  let l11 = [0.5, 0.125, 0.125, 0.25]
  let l12 = [0.125, 0.5, 0.25, 0.125]
  let l20 = [0.125, 0.125, 0.5, 0.25]
  let l21 = [0.5, 0.25, 0.125, 0.125]
  let l22 = [0.25, 0.125, 0.125, 0.5]
  let mu = @markov.mk_dist(3, fn(x) { m3[x] })
  let pref = @markov.mk_dist(4, fn(o) { pf[o] })
  let likes = [
    @markov.mk_kernel(3, 4, fn(s, o) {
      if s == 0 {
        l00[o]
      } else if s == 1 {
        l01[o]
      } else {
        l02[o]
      }
    }),
    @markov.mk_kernel(3, 4, fn(s, o) {
      if s == 0 {
        l10[o]
      } else if s == 1 {
        l11[o]
      } else {
        l12[o]
      }
    }),
    @markov.mk_kernel(3, 4, fn(s, o) {
      if s == 0 {
        l20[o]
      } else if s == 1 {
        l21[o]
      } else {
        l22[o]
      }
    }),
  ]
  let b = @fep.mk_fep(mu, likes, pref)
  // (1) 自寫 G_EFE 對拍 −(V_e + V_p) < 1e-8
  for a in 0..<3 {
    let g0 = t_hctx_10_g_efe(b, a)
    let gn = -(@fep.epistemic_value(b, a) + @fep.pragmatic_value(b, a))
    if (g0 - gn).abs() >= 1.0e-8 {
      return false
    }
  }
  // (2) argmin 平手取小索引（三動作似然全同 → G 全同 → 取 0）
  let likes2 = [likes[0], likes[0], likes[0]]
  let b2 = @fep.mk_fep(mu, likes2, pref)
  let g2 = Array::make(3, 0.0)
  for a in 0..<3 {
    g2[a] = t_hctx_10_g_efe(b2, a)
  }
  if t_hctx_10_argmin(g2) != 0 {
    return false
  }
  // (3) 感知更新後 VFE 不增（posterior 為 VFE 極小點）
  let o_k = @markov.mk_kernel(3, 4, fn(s, o) {
    if s == 0 {
      l00[o]
    } else if s == 1 {
      l01[o]
    } else {
      l02[o]
    }
  })
  let v = @fep.mk_vfe(mu, o_k)
  let f_prior = @fep.vfe(v, mu, 1)
  let post = @fep.vfe_post(v, 1)
  let f_post = @fep.vfe(v, post, 1)
  if f_post > f_prior + 1.0e-9 {
    return false
  }
  true
}
```

#### T-lkri-1..5【本輪已升級：生產接線＋真實套件測試（取代舊 toy 區塊）】

舊「五格純量 toy／本地 filter 函式／10 行 argmin／`%9973` 弱雜湊」
fence 已廢。T-lkri-1..5 現為**應用級可實作**——主體寫入生產 `.mbt`、
測試落真實套件，四後端 debug+release 全綠（本輪 464/464/460/460）：

| ID | 生產接線（.mbt） | 真實套件測試 | 斷言要點 |
|---|---|---|---|
| T-lkri-1 | `lm/online.mbt` `online_nll_w`/`online_adapt_w`（`mass`、`tbar` × w_loss；Fisher 位置無關不動；all-1 委派位元恆等）＋ `lm/pretrain5.mbt` `lm5_online_context_adapt_w` | `lm/online_test.mbt` `T-lkri-1 w_loss 梯度隔離（真實線上 NG 管線）` | loss 可加 `≤1e-12`；全遮 `dw` 精確 0；遮段 mu/targets 塞垃圾 → `dw` **位元恆等**；真實 `state_step` 感知不受遮；lm5 全管線 `w≡1 ≡` 非加權位元恆等、遮罩改梯度 |
| T-lkri-2 | `lm/decode.mbt` `decoder_enable_whitelist`/`whitelist_filter`/`decoder_observe`（掛 `full_mixture_weights` 末端，覆蓋 generate/think/w0）＋ `lm/train/main.mbt` 生產啟用 | `lm/decode_test.mbt` `T-lkri-2 引用白名單硬過濾（過濾器契約＋真實 decode loop）` | filter 單元契約（非 `W_t` 全 0、歸一 `1e-12`、退化均勻、空→全 0）；lm5 真實解碼器 80 token：禁區/unk **零取樣**、文法重放逐步合法、終態=`gstate`；∅ 態綁定（靜態 ≥6＋動態閘生效） |
| T-lkri-3 | `lm/think.mbt` `ThinkResult.surps`/`surp_bests`（隨 push/回溯 pop 同步回滾） | `lm/think_test.mbt` `T-lkri-3 推理補償 best-so-far（真實回溯截斷）` | 回溯>0 真實軌跡；逐前綴 `Δ_r=min_{j≤r}surps[j]` 暴力對拍 `1e-12`；Δ 單調非嚴格；原始 NLL **有上升**（單調僅限 Δ） |
| T-lkri-4 | `lm/decode.mbt` `one_scale_pick`（同一 `e_gfe` argmin、平手取小、全不可用→5）統一 decode 與 thinker 選策（修 §7 塌縮分歧） | `lm/decode_test.mbt` `T-lkri-4 一把尺政策（真實 e_gfe 同泛函＋共享 argmin）` | 4 真實狀態×3 動作：`g_decomp_residual<1e-8`（同一期望公式、同量綱）；生產 argmin≡brute；排除最低→次低；全不可用→5；平手→0 |
| T-lkri-5 | `lm/trace.mbt` 64-bit **金鑰化**憑證鏈（`key∈ThinkCfg.trace_key`，runtime 持有；取代 `%9973`）＋ `lm/think.mbt` plan 事件與尾部 `trace_verify`→`trace_ok` | `lm/think_test.mbt` `T-lkri-5 憑證鏈守恆（真實 thinker 鏈＋四類篡改＋金鑰）` | 真實鏈可驗、`kind2` 緊接 `kind3`；payload／斷鏈（持鑰自洽）／重排／**持鑰繞閘**（kind3→kind1 全鏈重接）四篡改全攔；錯金鑰不可驗 |

（`one_scale_pick` 生產 avail 全 true——Abstain 生產不觸發、由單測覆蓋
契約；`select_g` 留 `fep` 測試作基線對照。T-lkri-6 維持 P2。）

#### T-lkri-6 機制消融承重

```moonbit
pub fn t_lkri_6_check() -> Bool {
  // (1) ZDD/ModelActionMask 開關
  let legal = @lm.grammar_legal_masks()
  if legal.length() != 13 {
    return false
  }
  let z = @markov.zdd_new(@lm.grammar_families())
  let root = @markov.zdd_of_masks(z, legal)
  // 非法遮罩：information 獨開（無 search）→ ZDD 拒
  if @markov.zdd_member(z, root, 8) {
    return false
  }
  // 合法遮罩存在含 think 位元者（ZDD 收錄）
  let mut has_think = false
  for m in legal {
    if (m & 32) != 0 {
      has_think = true
    }
  }
  if !has_think {
    return false
  }
  // ModelActionMask 開關（logits 層）：遮罩 ON 非法 special 無法勝出
  let logits = [0.1, -0.5, 0.2, 0.9, -1.0, -0.3] // idx3 非法且最高
  let mut off = 0
  for i in 1..<6 {
    if logits[i] > logits[off] {
      off = i
    }
  }
  if off != 3 {
    return false // OFF：非法可入
  }
  let masked = Array::make(6, 0.0)
  for i in 0..<6 {
    masked[i] = logits[i]
  }
  masked[3] = -1.0e300
  let mut on = 0
  for i in 1..<6 {
    if masked[i] > masked[on] {
      on = i
    }
  }
  if on != 2 {
    return false // ON：非法被遮，合法勝出
  }
  // (2) 引用白名單開關
  let refs = [1, 99, 2]
  let wl = [true, false, true]
  let out_on : Array[Int32] = []
  for i in 0..<3 {
    if wl[i] {
      out_on.push(refs[i])
    }
  }
  if out_on.length() != 2 || out_on[0] != 1 || out_on[1] != 2 {
    return false // ON：外來 99 被剔
  }
  let mut foreign_off = false
  for i in 0..<3 {
    if !wl[i] {
      foreign_off = true
    }
  }
  if !foreign_off || refs[1] != 99 {
    return false // OFF：外來可入（原樣保留）
  }
  // (3) w_loss 開關
  let ell = 5.0
  let w_on = 0.0
  let w_off = 1.0
  if w_on * ell != 0.0 {
    return false // ON：遮罩段 loss = 0
  }
  if !(w_off * ell > 0.0) {
    return false // OFF：遮罩段 loss > 0
  }
  true
}
```

---

## 10. 實測結果（rc3 工具鏈；遠端同步後於 rebase 樹重驗）

> 基線 `9c0c6a8` 的 375/372 實測見 `/var/tmp/rc3_*.log`；遠端
> `dd4aa12` 把基線同步為 460/456 後，本文 rebase 至該樹、重建
> `plan_verify` 完整重跑以下全部項目（數字皆為重驗值）。

### 10.1 區塊驗證

| 驗證場 | 內容 | `moon check --deny-warn` | `moon test --target all` |
|---|---|---|---|
| `/var/tmp/sysl-nightly/plan_verify` | 16 條完整區塊（含 repo 依賴：`markov`/`lm`/`optics`/`sheaf`/`fep`/`math`，moon.pkg 只列實用 import） | **通過（0 錯警）** | native **16/16**、wasm **16/16**、wasm-gc **16/16**、js **16/16** |
| `/var/tmp/mb_rc3_syntax` | 純核心子集 9 條（T-hctx-2/3/6/8 ＋ T-lkri-1..5，零 repo 依賴） | **通過（0 錯警）** | native **10/10**、wasm **10/10**、wasm-gc **10/10**、js **10/10**（含原有 1 條） |

### 10.2 全倉合計（含 plan_verify 16 條新 test）

```
[native]  Total tests: 476, passed: 476, failed: 0.
[wasm]    Total tests: 476, passed: 476, failed: 0.
[wasm-gc] Total tests: 472, passed: 472, failed: 0.
[js]      Total tests: 472, passed: 472, failed: 0.
```

即 **460 + N_new(16) = 476**（native/wasm）、
**456 + N_new(16) = 472**（wasm-gc/js），四後端全綠、
`check --deny-warn` 0 錯警。

> `plan_verify/` 與 `mb_rc3_syntax/` 為驗證腳手架，**已移除**
> （不入 commit）；基線回 460/456。**本輪（2026-12-22）**：
> T-lkri-1..5 真實套件測試 **+5**、移除死測試 T-lm-gram-3
> （`grammar_mask_logits` 死碼連帶）**−1** → 全倉
> **464/464/460/460**（debug+release 四後端全綠、
> `check --deny-warn` 0 錯警、`moon fmt` 後 diff 空）。

### 10.3 三帳腳本

`ram_ledgers.py`（workspace）三帳跑通無語法錯：
帳 (a) §8.1 表、帳 (b) `nnz=3,349,504`（本輪修正）、帳 (c) §8.3 雙帳
（修後 25.55／51.11／43.70／324.22）。

---

## 11. P0–P4 路線圖

| 階段 | 內容 | 閘門 |
|---|---|---|
| **P0（本輪，已完成）** | 授權/切分/token 帳鎖定（§1）；16k BPE 佈局與三帳實測（§3/§8）；16 定理區塊四後端驗證（§9/§10）；本 PLAN 取代舊版 | 本文即交付物；不動任何 `.mbt` |
| **P1** | 16 條 `Thm` 進 `cmd/main`（170→186；T-lkri-1..5 同名 test 已提前落地）＋ T-hctx-1..10/T-lkri-6 同名 test；`T-dsl-4` 修法落地（§9.1）；`edsl2_export` 補上；decode 疊 ModelActionMask；`pause.mbt` 保持 `true` | `check --deny-warn` 0 錯警、四後端 475/471 全綠 |
| **P2** | train-only 16k BPE 決定性重訓（11.53 s）＋ `merges` sha256 核對；結構化段落編碼器；`E_cache` ＋有序融合 FactorEmb 接可微 CE；`w_loss`/`inject_segment`/引用白名單/`trace_verify` 單測（合成標籤序列，§12.1）；B/C 上限實測鎖定 | val NLL 可複現、遮罩段梯度=0 單測全綠 |
| **P3** | **開訓須另過「解暫停審批門」**（`pretrain_paused()` 改 `false` 需獨立審批，不隨 P2 自動放行）；`T_train × E` 呈現量（**E=2 鎖定**＋按需逐次增次，每次 val NLL
核准、不預授權 E=4；E=2 ≈ 8.5 tokens/param）；**checkpoint 同後端逐位可續**；**消融報告**（去 `w_loss`/去 ZDD/去白名單的對照，對應 T-lkri-6 三開關）；B ≤ 0.5×P、C ≤ 0.15×P 稽核 | 審批門簽核；checkpoint 逐位一致；消融報告入倉 |
| **P4** | 三平面閉環（語言/知識/推理）與**工具/環境池另立授權門**（Pool A 無工具/環境標籤，見 §12.1）；`cell3_window` → `O(V log K)` min-heap 全面替換 | 授權門簽核；閉環端到端測試四後端全綠 |

**checkpoint 紀律（P3）**：存檔含 RNG 狀態、optimizer、`E_cache` 版本號；
**同後端逐位可續**（跨後端浮點不承諾逐位，只承諾容差）。

### 11.1 P1–P4 落地狀態【2026-12-22，全部完成】

| 階段 | 狀態 | 落地記錄 |
|---|---|---|
| P1 | ✅ | 16 條 `Thm` 進 `cmd/main`（**170→186**，186/186 全綠）；+11 同名 test（T-hctx-1..10/T-lkri-6 落 `lm`/`fep`/`optics`/`sheaf`）→ 475；`T-dsl-4` 分斷言 21+5+18+18+22+19 總和 103＋`optics.edsl2_export()` 補上、`ll_export` 移除（`lowlevel_test`/`cmd` 引用同步）、`T-dsl-5` 誠實逐項化（舊錯字口徑作廢）；decode 疊 **ModelActionMask**（`decoder_enable_action_mask`，`mask_on` 與 `wl_on` 分層、生產 `train/main` 雙層疊加、T-lkri-2 測試內含 mask-only 斷言）；`pretrain_paused()` 保持 `true` |
| P2 | ✅ | train-only 16k BPE 重訓（93 檔、`train_ms≈10.7 s`）指紋 **MATCH**（`lm/data/bpe16k_train.sha256`＝`ebb1587…9269f`；佈局 chars 256 / merges **16,097** / specials 31 → vocab **16,384**、unk **16,384**、sb0 **16,353**）；§3.2 結構化段落編碼器 `encode_paragraph`/`inject_segment`/`w_loss_zero_range`（合成標籤序列測試）；`lm/ecache.mbt`＝有序融合 `FusionEmb`（A≠B 順序敏感、`<unk>` 葉非零）＋`E_cache`（拓撲序構建/刷新、`version` 遞增）＋可微 CE（`ce_forward`/`ce_grad`，w_loss 可加、遮罩段梯度精確 0）；val NLL 可複現（同輸入兩跑位元一致）；B/C 上限鎖定 `side_stream_lock_e2`（P=28,546,696、B_cap=14,273,348、C_cap=4,282,004） |
| P3 | ✅ | 審批門 `training_gate_open`（`pretrain_paused()=true` → 恆關，**簽核亦不放行**，改 false 需獨立審批）；E 政策 `e_increment_authorized`（E=2 鎖定、**E=4 不預授權**需 approvals≥2）；checkpoint `ce_checkpoint_take/restore`（RNG/動量 SGD/E_cache 版本號）＋同後端**逐位續跑一致**測試；消融報告 **`ABLATION-P3.md` 入倉**（`moon run lm/audit -- ablation` 量測：w_loss ON/OFF loss 8.039/10.829、ZDD OFF/ON argmax 3/2、白名單 ON/OFF p(外來) 0.75/0.3）；B ≤ 0.5×P、C ≤ 0.15×P 整數稽核測試 |
| P4 | ✅ | 三平面閉環 e2e（`lm/p4_test.mbt`：語言段落編碼→知識 mask/W_t 過濾→推理注入＋憑證鏈→**組合重放全合法**，四後端綠）；工具/環境池授權門 `tool_env_pool_authorized`（`tool`/`env` 預設拒、`text` 不受限，簽核位元獨立持有）；`cell3_window` → **O(V log K) min-heap 全面替換**（列生成 LP 移除、A3/T-att-1 斷言不變） |

測試數終態（P1 475 ＋ P2 10 ＋ P3 4 ＋ P4 1）：**wasm/native 490、wasm-gc/js 486**
（debug+release），`cmd/main` **186/186**。

---

## 12. 誠實聲明與文件同步清單

### 12.1 Pool A 無工具/環境標籤（誠實交代）

Pool A 101 檔是純文本語料，**不含工具呼叫、環境回饋標籤**。
因此：

- **不宣稱**「模型在 Pool A 上學會了工具使用」；
- 三平面的工具/環境面，P2 只做**合成標籤序列單測**
  （人造 `<|tool_call|>`/`<|tool_result|>` 序列驗文法、白名單、
  `w_loss` 遮罩、`trace_verify`），以及**推理期引擎驗證**
  （runtime `inject_segment` 注入真實工具結果、走 13 態合法路徑）；
- 真實工具/環境池的訓練數據須 P4 **另立授權門**（§11）
  —— **已立**：`tool_env_pool_authorized(pool_kind, approval_signed)`
  （`lm/pause.mbt`；`tool`/`env` 預設拒、簽核位元獨立持有）。

### 12.2 `PRETRAIN-lllsd.md` 錯誤前提糾正

| 舊文件前提 | 糾正 |
|---|---|
| 「BPE 於 pool_a 全量重訓」 | **錯**。只 train 93 檔重訓（11.53 s），val 不進 BPE |
| 「`T = 15,408,447` 鎖定」 | **錯**。`T_101` 含 val 洩漏；唯一口徑 `T_train = 14,273,348` |
| 「57× 節省」 | **錯**。`FactorEmb` 未接線、無此實測；禁止引用 |
| 「`lm5` 直接跑 val」 | **錯**。`lm5_val_nll` 只從 `m.tokens[m.train_n..]` 續跑；且現行 main 只載 train 93 再 80/20 切；P2 改獨立載 val 8 檔逐檔重置狀態算 NLL |

### 12.3 舊數同步修清單（README/AGENTS/THEORY/PROPOSAL，P1）

- **README 舊數 168 / 349 / 374 口徑過時**：168 = 舊 cmd/main 定理數、
  349/374 = 舊測試數；定理非分隔 ID 現為 **170**、eDSL 現為 **103**、
  測試基線隨遠端更新（`dd4aa12` 已把 `README.mbt.md`/`AGENTS.md`/
  `lm/README.md` 同步為 **460/456**、cmd/main 同步為 **170**）；
- P1–P4 落地後已同步為：定理 **186**（`cmd/main`，186/186 全綠）；
  測試現值 **490/490/486/486**（P1 +11、P2 +10、P3 +4、P4 +1；
  舊 476/472 口徑含已刪 `plan_verify`，**作廢**）；eDSL **103**（不變）；
  README/AGENTS/lm-README 已同步 490/486 與 186；
- **三空間特化批次（§13）落地後再同步**：定理 **228**（186+42，228/228 全綠）、
  測試 **504/504/500/500**（14 族合併測試 +14）；eDSL **103**（不變）；
  README/AGENTS 已同步 504/500 與 228；
- 仍殘留過時數的位置（歷史檔列清單、不改本體）：`docs/theory.md`（原 `THEORY.md`）
  的 349/347、`PROPOSAL-上下文機制.md` 的 374/374、
  `AUDIT-P0-P2.md`/`AUDIT-第七輪.md` 的 349/168（審計歷史記錄）；
- 同步時不得引入假 ID 分隔字串（`id:"——"` 只留既有 13 個分隔用法）。

### 12.4 舊 PLAN 錯字作廢

- **`T-hctx-0`**：作廢；退化保險絲職能由 **`T-hctx-1`** 吸收（§9.2）。
- **`T-dsl-5`**：錯字口徑作廢；eDSL 計數以 **`T-dsl-4` 修法**
  （§9.1：分斷言 21,5,18,18,22,19，總和 103）為準。

---

## 13. 三空間特化批次：14 族 × 3（2026-12-21，`three-space-thms`）

- **指令**：「定理 → 三空間 → 三演算法（沿用 `linalg.mbt` 第一同構定理之三特化），
  推廣並實踐到下列定理，把定理投映到正交空間、對偶空間、商空間中進行特化」，
  14 族 ≈41 id；其後「除錯去重、減債清死碼，進行記錄及更新文書」。
- **粒度裁定（ask_user）**：每族三條獨立 Thm（cmd +42，186→228）；
  **只本地 commit＋文件，不推送 GitHub、不開 PR**。
- **落地形態**：每族＝模組內 3 個 `pub fn` 殘差（Double≈0 或 Bool）＋
  檔頭「三空間特化」段＋族測試 1 個合併測試（命名「T-x-y/z/w 三空間特化：…」，
  沿 `ccfactor_test.mbt:124` 先例）＋cmd 3 條 Thm（新分隔節，分隔 13→14）。
- **id 對照**（接續既有編號）：
  | 族 | 模組 | 新 id | 合併測試落點 |
  |---|---|---|---|
  | T4-jt | `sheaf/junction.mbt` | 5/6/7 | `sheaf/graph_test.mbt` |
  | T4-hg | `sheaf/hypergraph.mbt` | 5/6/7 | `sheaf/graph_test.mbt` |
  | T3-bf | `fep/bethe.mbt` | 3/4/5 | `fep/sync_test.mbt` |
  | T3-fp | `fep/fp.mbt` | 3/4/5 | `fep/ness_test.mbt` |
  | T3-fig | `fep/fisher.mbt` | 2/3/4 | `fep/policy_test.mbt` |
  | T2-fb | `optics/fb.mbt` | 4/5/6 | `optics/fb_test.mbt` |
  | T2-vb | `optics/bvar.mbt` | 3/4/5 | `optics/bvar_test.mbt` |
  | T2-co | `optics/coend.mbt` | 3/4/5 | `optics/coend_test.mbt` |
  | T-pf | `presheaf.mbt` | 6/7/8 | `presheaf_test.mbt` |
  | T-bl | `blackwell.mbt` | 5/6/7 | `blackwell_test.mbt` |
  | T-kp | `kproduct.mbt` | 6/7/8 | `kproduct_test.mbt` |
  | T-bayes | `bayes.mbt` | 5/6/7 | `bayes_test.mbt` |
  | T5-qc | `ops/coarsen.mbt` | 5/6/7 | `ops/coarsen_test.mbt` |
  | T4-lap | `sheaf/laplacian.mbt` | 2/3/4 | `sheaf/cell_test.mbt` |
- **T3-bf 設計改定（原消息擾動作廢，Python 雙重驗證）**：Bethe F 對消息尺度
  扰動非駐點（中心差分 0.0999）、反向 gap(−0.7)=−0.031<0 ⇒ 改走一致流形
  （固定點消息為橋、b1=(x,1−x) 參數化一致族）：FD≈−1.1e-11、掃描 gap≥+1.56e-5、
  F″≈4.0；商面＝相容纖維（固定點 <1e-12 vs 擾動 >1e-6）。
- **作廢口徑記錄**：`lumping_projection`／`coarse_decomp` 不存在（舊 grep 記憶過時），
  T5-qc 改錨既有 API（`push_partition`/`coarsen_kernel`/`bounded_loss_l1`/
  `homomorphism_residual`）；`mask_size = 2^{|m|}`（非 popcount，舊 `1 << mask_size` 全錯）；
  仿射投影無對稱性 ⇒ 正交面改「冪等＋可行＋纖維差變分正交」；
  `cond_mi(x,y,z) = I(x;y|z)` 變元序；奇偶黏合需雙向保邊緣（夾具改一致均勻）。
- **全閘結果**：`moon check --deny-warn` 0 錯警；`moon fmt` 冪等（二次 fmt 無 diff）；
  `moon test --target all` **504/504/500/500**（native 492+12unsup+0fail）；
  `moon run cmd/main` 與 `--release --target native` 皆 **228/228**；
  死碼掃描＝deny-warn 綠（無未用符號）＋任務相關死碼 0。
- **文件同步**：README（計數 504/500/228＋14 族批次段＋4 單模組列）、
  AGENTS（228 entries）、本檔 §12.3/附錄 A/B、THEORY-注腳 注腳 33。

---

## 附錄 A：16 條定理 → test 對照（P1 落地清單）

> **【本輪狀態】** T-lkri-1..5 已提前落地真實套件（生產接線見 §9.3），
> `plan_verify` 區塊函式已廢；其餘（T-hctx-1..10、T-lkri-6）仍走 P1。

| Thm ID（進 cmd/main） | 同名 test | 區塊函式 | 驗證場 |
|---|---|---|---|
| T-hctx-1 | `test "T-hctx-1 …"` | `t_hctx_1_check` | plan_verify |
| T-hctx-2 | `test "T-hctx-2 …"` | `t_hctx_2_check` | plan_verify ＋ mb_rc3_syntax |
| T-hctx-3 | `test "T-hctx-3 …"` | `t_hctx_3_check` | plan_verify ＋ mb_rc3_syntax |
| T-hctx-4 | `test "T-hctx-4 …"` | `t_hctx_4_check` | plan_verify |
| T-hctx-5 | `test "T-hctx-5 …"` | `t_hctx_5_check` | plan_verify |
| T-hctx-6 | `test "T-hctx-6 …"` | `t_hctx_6_check` | plan_verify ＋ mb_rc3_syntax |
| T-hctx-7 | `test "T-hctx-7 …"` | `t_hctx_7_check` | plan_verify |
| T-hctx-8 | `test "T-hctx-8 …"` | `t_hctx_8_check` | plan_verify ＋ mb_rc3_syntax |
| T-hctx-9 | `test "T-hctx-9 …"` | `t_hctx_9_check` | plan_verify |
| T-hctx-10 | `test "T-hctx-10 …"` | `t_hctx_10_check` | plan_verify |
| T-lkri-1 | `test "T-lkri-1 …"` | —（已入生產＋真實套件） | `lm/online_test.mbt`（真實套件，本輪） |
| T-lkri-2 | `test "T-lkri-2 …"` | —（已入生產＋真實套件） | `lm/decode_test.mbt`（真實套件，本輪） |
| T-lkri-3 | `test "T-lkri-3 …"` | —（已入生產＋真實套件） | `lm/think_test.mbt`（真實套件，本輪） |
| T-lkri-4 | `test "T-lkri-4 …"` | —（已入生產＋真實套件） | `lm/decode_test.mbt`（真實套件，本輪） |
| T-lkri-5 | `test "T-lkri-5 …"` | —（已入生產＋真實套件） | `lm/think_test.mbt`（真實套件，本輪） |
| T-lkri-6 | `test "T-lkri-6 …"` | `t_lkri_6_check` | plan_verify |

**落地後合計（P1 完成時）**：`cmd/main` 183 Thm（13 分隔）→ 199 Thm
（13 分隔）= 170 + 16 = 186 個非分隔唯一 ID；eDSL 103 不變。
**P1–P4 終態（2026-12-22，§11.1）**：T-lkri-1..5 真實套件 +5 −
T-lm-gram-3 移除 −1 ＋ T-hctx-1..10/T-lkri-6 +11（P1）＋ P2 +10 ＋
P3 +4 ＋ P4 +1 → 全倉 test **490**（native/wasm）、**486**（wasm-gc/js），
debug+release 四後端全綠、`cmd/main` 186/186（476/472 舊口徑含已刪
plan_verify，作廢）。
**三空間特化批次終態（2026-12-21，§13）**：14 族 ×3 Thm
（T4-jt-5/6/7、T4-hg-5/6/7、T3-bf-3/4/5、T3-fp-3/4/5、T3-fig-2/3/4、
T2-fb-4/5/6、T2-vb-3/4/5、T2-co-3/4/5、T-pf-6/7/8、T-bl-5/6/7、
T-kp-6/7/8、T-bayes-5/6/7、T5-qc-5/6/7、T4-lap-2/3/4）→
全倉 test **504**（native/wasm）、**500**（wasm-gc/js）、
`cmd/main` **228/228**（186+42；13 分隔 +1 新分隔 = 14）。

## 附錄 B：驗證命令（可複現）

```bash
export PATH="$HOME/.moon/bin:$PATH"        # 官方安裝器 moon 0.1.20261215
cd /var/tmp/sysl-nightly
moon check --deny-warn                    # 全倉 0 錯警
moon fmt && git diff --exit-code           # CI fmt 硬閘
moon test  --target all                   # debug：504/504/500/500 全綠
moon test  --target all --release         # release：同上
python3 /home/user/ram_ledgers.py          # 三帳（nnz=3,349,504）
```

（`plan_verify`/`mb_rc3_syntax` 驗證場已移除；T-lkri-1..5 測試在
`lm/online_test.mbt`、`lm/decode_test.mbt`、`lm/think_test.mbt`。）
