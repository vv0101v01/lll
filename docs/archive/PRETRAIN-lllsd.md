# PRETRAIN-lllsd — 預訓練計劃（重訂版 · 2026-12-21）

> **本文件落實三項指示**：① 語料更新 → **lllsd Pool A**（7 套加總 101 檔）；
> ② **刪除 40M 呈現口徑**與**語料分2池**（en_k8＋supp_pd_science 舊入口）；
> ③ 重新規劃並制定預訓練、補齊所需事項（§7 清單）。
> 上位文件：[`PLAN-語言知識推理解耦型一體.md`](PLAN-語言知識推理解耦型一體.md)（已同步刪除上述口徑）。
> 來源倉庫：`https://github.com/vv0101v01/lllsd` @ `2dfbca8`（2026-12-21）。

---

## §1 變更指示落實表

| 指示 | 落實 | 狀態 |
|------|------|------|
| 語料更新 | clone `lllsd` → 核實 7 主題恰 **101 檔**、**6,324,275 詞**、**36,495,192 bytes**（實測＝README）→ 接入 `lm/data/pool_a/`（101 txt＋`MANIFEST.json`＋`LICENSE_NOTICE.md`＋README） | ✅ 完成 |
| 40M 口徑刪除 | PLAN §5/§7 與本文件：呈現量改**導出式 T×E**；絕對配比 A24+B12+C4=40M、比值 8.5/11.9、r≈0.639（分母 40M）全數作廢 | ✅ 完成 |
| 分2池刪除 | 語料「en_k8＋supp_pd_science 兩檔分池」廢除 → **單一 pool_a 目錄**（7 主題即天然分層，非分池）；`lm/train/main.mbt:60-63` 硬編碼入口列入待改（§7-B） | ✅ 規劃完成，代碼 P2 改 |
| 重新規劃預訓練 | 本文件 §2–§6：語料規格、新口徑、分詞、切分、探針、管線入口 | ✅ |
| 補齊所需事項 | §7 五大類 checklist（已完成項打勾，未完成項綁 P1/P2/P3 出口門） | ✅ |

---

## §2 語料規格（lllsd Pool A，實測核對）

### 2.1 七套主題（互不重疊、每篇恰一次——`glob('0*/*.txt')` 即全量零重複）

| 主題 | 檔數 | 詞數 | bytes |
|---|---:|---:|---:|
| `01_graded_readers_and_stories` 分級讀本與故事 | 13 | 564,992 | 3,101,280 |
| `02_nature_study_and_botany` 自然觀察與植物學 | 13 | 1,050,268 | 5,849,586 |
| `03_qa_and_howto_handbooks` 問答與 How-To 手冊 | 5 | 600,481 | 3,410,107 |
| `04_grammar_rhetoric_and_writing` 文法修辭與寫作 | 25 | 2,373,364 | 13,819,196 |
| `05_math_algebra_and_calculus` 數學代數微積分 | 12 | 403,332 | 2,397,227 |
| `06_chemistry_physics_and_atomic_science` 化學物理原子 | 16 | 1,297,066 | 7,715,324 |
| `07_cc_by_modern_writing` CC BY 現代寫作 | 17 | 34,772 | 202,472 |
| **合計** | **101** | **6,324,275** | **36,495,192** |

### 2.2 授權（零 NC/SA/ND，可入庫）

- **Public Domain 84 篇**（6,289,503 詞）：Gutenberg，逐本核實 `Public domain in the USA.`
- **CC BY 3.0 13 篇**（26,387 詞）：Open High School of Utah（同站 CC BY-NC-SA 課程全排除）
- **CC BY 4.0 4 篇**（8,385 詞）：Lumen Learning 寫作課（55 頁逐頁核實，僅取 15 頁純 by/4.0 中之 4 篇來源）
- 署名鏈：`lm/data/pool_a/LICENSE_NOTICE.md`＋`MANIFEST.json`（含 source_url）；訓練報告/模型卡須引用。
- **對比舊語料**：en_k8 內含 CKLA（CC BY-NC-SA，不可 commit）——隨分2池刪除，授權風險清零。

### 2.3 反重複鐵律（來源倉 README 明載）

- `themes/` 七套**互斥**，合計恰 101 檔零重複 → **唯一取法：glob themes（本倉 `0*/*.txt`）**；
- **禁止**再與 `sets/` 全量包／學段包疊加（同一批文章的不同包裝）；
- 訓練前以檔名+sha256 去重斷言（101 個唯一 sha256）。

---

## §3 新口徑（導出式，不設絕對數）

```
T = normalize(pool_a) → preTokenize → bpe_encode(16,384 詞表) 之實測詞元總數
E ∈ [2, 4]  epochs 鐵律（由 held-out NLL 平台期決定，預設起跑 E=2）
呈現量 P = T × E                    ← 唯一總量口徑（舊 40M 已刪）
側流上限：生成題 B ≤ 0.5×P；協議軌跡 C ≤ 0.15×P   ← 比例制（舊絕對量已刪）
```

**T 估算（P1 實測鎖定，僅供排程）**：

| 方法 | 舊語料基準 | 推得新 T |
|------|-----------|----------|
| chars/token | 15.83M chars → 6,390,762 tokens（2.477） | 36.50M ÷ 2.477 ≈ **14.7M** |
| tok/word | 2.69M 詞 → 6.39M tokens（2.372） | 6.324M × 2.372 ≈ **15.0M** |

→ **T ≈ 15M（±5%）**；P(E=2) ≈ 30M、P(E=4) ≈ 60M 上限。

**T 實測（2026-12-21，`moon run lm/audit --release --target native`，pool_a 101 檔全量）**：

| 詞表 | merges | **T（tokens）** | token_ratio | single_token% | unk/lossy | train_ms |
|------|-------:|----------------:|------------:|--------------:|-----------|---------:|
| 16,384（Brain-1） | 16,097 | **15,408,447** | 1.0309 | 95.17 | 0 / 0 | 10,312 |
| 32,768（Brain-2） | 32,481 | **15,135,563** | 1.0126 | 97.92 | 0 / 0 | 10,773 |

- 估算驗證：15.41M 偏 **+2.7%**、15.14M 偏 **+0.9%**，均在 ±5% 內 → **T 鎖定 15,408,447（Brain-1 口徑）**；
- chars/token = 36,280,320（norm）/ 15,408,447 ≈ **2.354**；tok/word = 15,408,447 / 6,942,559 ≈ **2.219**；
- 探針 30/30 全中（`@@probe_summary hit=30 still_missing=0`，含 photosynthesis/hypotenuse/isotope）；
- factor_emb 實測：leaves=287、**36,736 參數 vs dense 2,097,152（×57.09 節省）**——§8-C 接線目標值；
- 四指標缺「每主題 token 佔比」（audit 未做 per-theme 分組）→ ⬜ P1 補。
**E 決策規則**：E=2 起跑；僅當 val NLL 由 E=2→4 仍有 >1% 改善才加 epochs，否則停在 2——
總量永遠是「語料實測 × 規則」，**不再有預設總數**。

**模型口徑（不變，屬模型非語料）**：Brain-1 d=128、H=256、窗 128、vocab 16,384、
非零權重 ≈3.35M（子片嵌入待 factor_embed 接入後實測 ≤40k 級）。

---

## §4 分詞與詞表（必須重訓）

| 項 | 決定 | 依據 |
|----|------|------|
| 詞表 | **16,384 = 256 byte + 16,097 merges + 31 special**（unk 不計入） | `norm_test` 既有斷言 |
| 訓練 | **`bpe_big` 於 pool_a 全量重訓**（增量最大堆、平手字典序、確定性） | 舊 merges 在 en_k8 上訓，語料更新即作廢 |
| 驗收 | round-trip 100%、unk=0、`merges_for_vocab(16384)+256+31=16384` | 既有 T-lm-bpe 系 |
| 特殊 token | 31 個不變（`<\|cite\|>` 等），`preTokenize` 最長優先 | `special_tokens()` |
| 大小寫 | 保留（不摺疊） | 舊審查結論 |
| 文法 | ZDD 家族 11／組合 13；**decode 硬遮罩接線為 P2 門** | `lm/grammar.mbt`（decode 尚未引用） |
| 指標輸出 | T、chars/token、tok/word、每主題 token 佔比 | P1 實測報告 |

---

## §5 切分與防泄漏（文件級、確定性）

- **單位＝檔案**（101 篇），絕不句級切分（同篇句子跨界＝泄漏）。
- **規則**：每主題內按 `sha256(filename)` 穩定排序，取前 `max(1, ⌈n×0.05⌉)` 檔入 val：
  01:1、02:1、03:1、04:2、05:1、06:1、07:1 → **val = 8 檔、train = 93 檔**（約 5–8% 詞量）。
- **產出**：`lm/data/pool_a_split.json`（檔名＋sha256＋詞數＋train/val 標籤）——快照即鎖定，
  訓練與評估只讀 manifest，重跑逐位一致。
- **val 用途**：held-out NLL 三口徑（unigram/count/projection）＋ E 決策；**不進任何更新**。
- 主題 07（CC BY 現代寫作）僅 34,772 詞：入 val 1 檔後 train 餘量小，配比時作現代英語風格外掛，不作主力。

---

## §6 探針與評估（舊審查缺口已補齊）

### 6.1 學術詞探針（全 7 套實測，2026-12-21；舊審查缺 derivative/electron/polynomial/isotope → **全部補齊**）

| 探針 | 實測次數 | README 期望 | 舊狀態 | 主要來源主題 |
|---|---:|---:|---|---|
| polynomial(s) | **184** | 184 ✓ | ❌ 缺 | 05 數學 |
| derivative(s) | **466** | 467（±1 計數法差） | ❌ 缺 | 04 文法(派生詞義)＋05 微積分 |
| electron(s) | **851** | 851 ✓ | ❌ 缺 | 06 物理 |
| isotope(s) | **138** | 138 ✓ | ❌ 缺 | 06 化學 |
| atom(s) | **1,821** | 1,821 ✓ | 極低→足 | 06 |
| equation(s) | **2,605** | 2,605 ✓ | 極低→足 | 05 |
| molecule(s) | **1,026** | 1,026 ✓ | 極低→足 | 06 |

- 探針斷言進測試：按主題 grep 計數與上表比對（derivative 允 ±1）；
- 評測時 05/06 主題可作**數理化英語子測集**（舊計劃「須以 CC/OER 另行補足」→ 已由 lllsd 解決）；
- 誠實註記：`derivative` 在 04 主題為文法「派生詞」義（175 次），數學義探針須連 `differential`（05 主題 337 次）一併看——來源倉 README 已註明，沿用。

### 6.2 評估面板（P3 出數）

| 指標 | 集 | 門 |
|------|-----|-----|
| NLL unigram/count/projection 三口徑 | val 8 檔 | 計數 < unigram 為基本健全；記錄絕對值供 E 決策 |
| 探針詞頻 assert | 全語料 | §6.1 表 |
| ZDD 遮罩通過率 | 解碼冒烟 | P2 接線後 ≥ 基線 |
| 吞吐 tokens/s ＋ 狀態記憶體 | 1M 試跑 | 出 T×E 日程表；不合格縮窗縮模組唔縮認證 |
| 每主題 token 佔比 | 全語料 | 與詞數佔比偏差 < 15%（分詞均勻性） |

---

## §7 訓練管線入口改造（要改的代碼）

**現狀**：`lm/train/main.mbt:60-63` 硬編碼
`load_gzip_text("lm/data/en_k8.txt.gz") + load_gzip_text("lm/data/supp_pd_science.txt.gz")`（分2池，本輪刪除對象）；
`lm/corpus/corpus.mbt` 只有 gzip 讀法；`lm/pause.mbt` 預訓練暫停開關（P3 才翻 false）。

**改造**（全 MoonBit、確定性）：

```moonbit
// lm/corpus/corpus.mbt 新增（示意）
pub async fn load_text_dir(path : String) -> Array[(String, String)]  // [(檔名, 正文)]，檔名排序確定性
pub async fn load_theme(pool_root : String, theme : String) -> String // 單主題拼接

// lm/train/main.mbt 改
// 刪：load_gzip_text(en_k8) + load_gzip_text(supp_pd)   ← 分2池入口
// 改：let docs = @corpus.load_text_dir("lm/data/pool_a")  ← 單一 pool_a（manifest 切分）
//     只拼 train=93 檔；val 8 檔另走評估入口
```

- 訓練主迴圈①②③、checkpoint（五範疇全狀態＋游標＋分詞器版本）、held-out 回滾**全部沿用**；
- 語料 I/O 走既有 async fs（`supported_targets` wasm+native 不變；pool_a 為純 .txt，**不再需要 gzip 路徑**）；
- 全庫殘留引用清查：`grep -rn "en_k8\|supp_pd" --include="*.mbt"` → `corpus.mbt` 檔頭註解、`train/main.mbt`、
  `lm/README`/`THEORY` 歷史段——**代碼入口全改、文件標「歷史」**（不刪歷史記錄，見 AGENTS 慣例）。

---

## §8 所事項清單（補齊；✅已完成 · ⬜待辦綁里程碑）

### A. 語料（本輪）
- ✅ clone `lllsd` @`2dfbca8`，核實 7 套 101 檔＝6,324,275 詞＝36,495,192 bytes（與 README 一致）
- ✅ 接入 `lm/data/pool_a/`（101 txt＋MANIFEST＋LICENSE_NOTICE＋README）
- ✅ 探針詞頻實測 7/7（舊缺口 polynomial/derivative/electron/isotope 全補）
- ✅ **入庫決定（P0 批覆 2026-12-21）**：**commit 一次到位**（101 txt＋MANIFEST＋LICENSE_NOTICE＋
  README＋`pool_a_manifest.txt`＋`pool_a_split.txt`；`.gitignore` 舊 en_k8 條目保留不衝突）
- ⬜ 訓練報告/模型卡署名段模板（引用 OHSU CC BY 3.0、Lumen CC BY 4.0，源 `LICENSE_NOTICE.md`）

### B. 入口與分詞（P2 出口門）——2026-12-21 大部分完成
- ✅ `corpus.mbt` 加純 .txt I/O：`load_text`、`read_list`（清單）、`filter_split`（train/val 篩選，
  純函數）、`load_texts`（檔序=manifest 序串接，確定性）——即原規劃 `load_text_dir` 之等價實現
- ✅ `lm/train/main.mbt` 刪分2池硬編碼 → manifest→`filter_split("train")`→`load_texts`（93 檔）；
  `lm/audit/main.mbt` 同步改指 pool_a 101 檔全量
- ✅ `bpe_big` 於 pool_a **重訓驗證**：16,384→16,097 merges、32,768→32,481；round-trip
  `lossy_pieces=0`、`unk_hits=0`（merge 即時訓練，不落盤——P3 訓練時自訓）
- ✅ **T 實測 3/4**：T=15,408,447（16k）／15,135,563（32k）、chars/token=2.354、tok/word=2.219
  （§3 表）；⬜ 每主題 token 佔比 → P1 補
- ✅ 切分快照鎖定：`lm/data/pool_a_split.txt`（train 93／val 8；逐 theme `sha256(rel)` 排序取前
  `⌈n×0.05⌉`；val 2,734,223 B、train 33,760,969 B）＋ `pool_a_manifest.txt`（101 路徑檔名序）
  ——格式用 .txt 與 `read_list` 一致（原規劃 .json，改口徑）
- ✅ 全庫 `en_k8`/`supp_pd` 殘留清查：源碼 4 處全清（train/audit 入口、corpus 檔頭註解、
  corpus_test 死測試改指 in-repo `supp_pd_science.txt.gz` 復活）；README/AGENTS 同步；
  僅存歷史文檔之「已被取代」記錄
- ✅ 舊 en_k8 merges/統計不載入（全庫已無 en_k8 讀取路徑；en_k8 檔本身不在庫內）

### C. 模型接線（P2 出口門，承接 PLAN §0 #5/#6）
- ⬜ `factor_embed` 接入 `lm/pretrain.mbt`（替 `embed_new` 稠密表，57× 參數差 → 實測 ≤40k 級）
- ⬜ `lm/grammar.mbt` ZDD → `decode.mbt` **硬遮罩接線**（採樣前出局）

### D. 評估與排程（P1–P3）
- ⬜ 探針 assert 測試（§6.1 表入測試套件）
- ⬜ val 8 檔 NLL 三口徑基線
- ⬜ 吞吐試跑 1M token → **T×E 日程表**（替代舊 40M 日程）
- ⬜ 側流比例批覆：B ≤ 0.5×P、C ≤ 0.15×P（初值，P1 後定案）

### E. 規劃檔（本輪）
- ✅ PLAN 刪 40M／分2池／r≈0.639／8.5／11.9 口徑（審計行保留歷史說明）
- ✅ 本預訓練計劃制定
- ✅ P0 批覆三問（2026-12-21 用戶逐問批覆）：①三平面鐵律理解正確——**過**；
  ②3.35M 模型口徑＋T×E 導出式呈現量——**過**；③pool_a 主題配比（7 主題分層）／
  93-8 切分／36MB 入庫——**過（入庫=commit）**

---

## §9 里程碑對接（摘自 PLAN §7，語料項已具體化）

| 階段 | 預訓練相關交付 | 出口門 |
|------|----------------|--------|
| **P1** | 吞吐試跑 1M（池 B 生成器即場造題或 pool_a 抽樣） | tokens/s 出數 → T×E 日程表；記憶體合格 |
| **P2** | §8-B 全部＋§8-C 雙閘 | T 實測、manifest 鎖定、round-trip 100%、探針 assert 過、factor_embed/ZDD 接線 |
| **P3** | `pause.mbt` 翻 false → 訓練主迴圈開跑（E=2 起） | val NLL 三口徑達標、E 決策記錄、五範疇＋三平面消融（T-lkri-6 初版） |
| **P4** | 協議流/自訓流按比例 ≤0.15P／過關軌跡入版 | 每輪 held-out 無退化 |

---

## §10 風險與誠實註記

1. ~~T 為估算（±5%）~~ **已實測（2026-12-21）**：15.41M（+2.7%）落在 ±5% 內，T 鎖定（§3 表）；
2. **吞吐未驗證**：1M 試跑前不鎖日程（沿舊閘：不合格縮窗縮模組，唔縮認證）；
3. **側流比例未批覆**：0.5/0.15 為舊配比之比例化移植，P1 後依 val 曲線定案；
4. **主題 07 極小**（34,772 詞）：只作現代英語風格外掛，防其在 shuffle 中被過度代表／欠代表——按詞數佔比配比即可；
5. **derivative 語義雙義**（文法派生 vs 微積分）：數學探針連 `differential` 併看（來源倉已註明）；
6. **舊語料不刪檔**：`supp_pd_science.txt.gz`（公版）留倉無害，僅入口不再引用；en_k8 本就不在庫內（gitignore）。

---

**一句話**：語料換成 101 檔零重複、授權乾淨、探針齊備的 lllsd Pool A；
40M 與分2池兩條舊口徑作廢，總量改為「實測 T × epochs(2–4)」導出；
分詞重訓、切分鎖定、雙閘（factor_embed／ZDD）與吞吐試跑補齊全部所需事項後，P3 即可開跑。
