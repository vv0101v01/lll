# Pool A G01–G12 英文語料庫 & 多風格即用套裝（`lllsd`）

> **一套乾淨、核實過授權、保留大小寫、其他專案下載後幾行 code 就能直接用的英文預訓練／語言建模語料庫。**
> Pool A 核心只包含 **Public Domain、CC BY 3.0、CC BY 4.0** —— **零 NonCommercial（NC）、零 ShareAlike（SA）、零 NoDerivatives（ND）、零 All Rights Reserved**。

![Pool A words](https://img.shields.io/badge/Pool%20A%20words-6%2C324%2C275-blue) ![licenses](https://img.shields.io/badge/Pool%20A%20licenses-PD%20%7C%20CC%20BY%203.0%20%7C%20CC%20BY%204.0-brightgreen)

---

## 🚀 30 秒直接拿走（最常用三種方式）

### 方式 A：不想 `git clone`，只要**一個 `.txt` 檔**（最適合 nanoGPT、`input.txt` 流派）
全量 G01–G12 已依序合併成**單一個乾淨檔案** `pool_a_g01_g12.txt`（6,324,275 詞，36.5 MB，UTF-8 保留大小寫）：

```bash
curl -L -o pool_a_g01_g12.txt https://raw.githubusercontent.com/vv0101v01/lllsd/main/sets/full_single_file/pool_a_g01_g12.txt
```

```python
text = open("pool_a_g01_g12.txt", encoding="utf-8").read()
print(len(text))   # 純乾淨英文散文與教學正文，大小寫原樣保留
```
> 小提示：GitHub 網頁版的檔案預覽畫面對超大 `.txt` 可能顯示「無法預覽過大檔案」，這很正常；用上面的 `curl` / raw 連結或 `git clone` 下載即可完整拿到檔案。

### 方式 B：用 Python `glob` 一次讀取任一套（所有語料包目錄裡的 `*.txt` **只有正文**，說明檔全部是 `.md`／`.json`！）

```python
import glob

# 例如：只用小學到國中的語料（各檔互不相同的年級組合）：
files = sorted(glob.glob("sets/primary_g01_g06/*.txt") + glob.glob("sets/junior_secondary_g07_g09/*.txt"))
docs = [open(f, encoding="utf-8").read() for f in files]
```

也可以用本倉庫附贈、**不需要安裝任何套件**的 `loader.py`：
```python
from loader import read_text_pack, iter_jsonl_text, list_packs

print(list_packs())
s = read_text_pack("public_domain_only")          # 6,289,503 詞，100% 純公版
texts = list(iter_jsonl_text("full_jsonl_chunks")) # 20,045 筆約 2,000 字元的段落塊
```

### 方式 C：Hugging Face `datasets` 標準接法
```python
from datasets import load_dataset

# 1) 純 .txt（每檔一個 sample，或用 text 欄位自行 concat 切塊）：
ds_txt = load_dataset("text", data_files={"train": "sets/full_graded/*.txt"})

# 2) 附帶年級、license、來源 URL 的 JSONL（自帶 'text' 欄位，直接可用 map(tokenizer)）：
ds_json = load_dataset("json", data_files={"train": "sets/full_jsonl_chunks/*.jsonl"})
```

---

## 📦 我們做了哪些套？怎麼挑？

核心 Pool A 共有 **101 個獨特來源檔、6,324,275 個英文字母詞元（`[A-Za-z]+`）、36,495,192 bytes（原始來源總和；拼接後因去掉文件交界多餘換行差幾十個 byte）**。這 101 篇來源的構成是：
- **Public Domain**：`84` 篇（`6,289,503` 詞）— Project Gutenberg 公版書，每本 bibrec 頁都核實過 `Public domain in the USA.` 且語言為 English。
- **CC BY 3.0**：`13` 篇（`26,387` 詞，內含 94 個核實授權的 Moodle 課程頁）— Open High School of Utah。
- **CC BY 4.0**：`4` 篇（`8,385` 詞，內含 15 篇逐頁核實純 `by/4.0` 的寫作課章節）— Lumen Learning（經 QuillBot 課程頁託管）。

為了讓「其他專案」不用自己寫清洗腳本就能挑到最合身的料，我們把**同一批 Pool A** 做成了 **16 種現成包裝**（9 套在 `sets/`、7 套主題在 `themes/`），另外提供 2 個**刻意隔離、不屬於 Pool A** 的壓縮檔在 `extras_not_in_pool_a/`。

> ⚠️ **一個非常重要的使用原則（防止重複訓練）**
> `sets/` 的各包與 `themes/` 的各包**都是同一批 101 篇 Pool A 文章的不同包裝或子集**，不是 16 份互不相干的全新文本！
> - 想要全量一次：任選 `sets/full_graded/`、`sets/full_single_file/`、`sets/full_documents/`、`sets/full_jsonl_chunks/` **其中一種**，或直接 `glob('themes/*/*.txt')`（這個**恰好每篇一次、零重複**）。
> - 想要自訂比例：**自由混搭 `themes/` 底下的主題**（這 7 個主題之間互不重疊！），但不要再跟 `sets/` 的全量／學段／PD 包疊加。

### 一、16 套 Pool A 系語料快速對照表

| 資料夾（裡面直接就是 `*.txt` 或 `*.jsonl`） | 這套是什麼 | 檔案數 | 乾淨詞數 | 授權成分 | 最適合誰 |
|---|---|---:|---:|---|---|
| `sets/full_graded/` | **全套 G01–G12 分年級**（`G01.txt`…`G12.txt`） | 12 `.txt` | **6,324,275** | PD＋CC BY 3.0＋CC BY 4.0 | 想整套用又想按年級配權重的專案 |
| `sets/full_single_file/` | **全套 G01–G12 單一合併檔** | 1 `.txt` | **6,324,275** | 同上 | 只要單檔 `input.txt` 的專案（支援 `curl` 直下） |
| `sets/full_documents/` | **全套 G01–G12 原始單篇平放** | 101 `.txt` | **6,324,275** | 同上 | 喜歡 1 篇 1 檔、做文件級 shuffle／切 train/val 的專案（sha256 與 Pool A 原檔 1:1） |
| `sets/full_jsonl_chunks/` | **全套 G01–G12 JSONL 串流版** | 11 `.jsonl`（20,045 筆） | **6,324,275** | 同上 | HF `datasets`／要記錄級 `license` 與 `source_url` 的專案 |
| `sets/primary_g01_g06/` | **小學段（G01–G06）** | 6 `.txt` | **1,572,205** | PD（讀本、故事、自然） | 兒童／初階英文語感訓練 |
| `sets/junior_secondary_g07_g09/` | **國中段（G07–G09）** | 3 `.txt` | **991,520** | PD＋少量 CC BY 3.0 | 入門代數、文法作文＋OHSU 現代英語課文 |
| `sets/senior_secondary_g10_g12/` | **高中段（G10–G12）** | 3 `.txt` | **3,760,550** | PD＋CC BY 3.0＋CC BY 4.0 | 高中英文寫作、數理化學術詞彙主力來源 |
| `sets/public_domain_only/` | **純 Public Domain 公版專用包** | 12 `.txt` | **6,289,503** | **100% Public Domain（84 本書）** | 商業／研究專案想要「連 CC BY 署名都不用煩惱」的語料 |
| `sets/cc_by_modern_english/` | **純 CC BY 現代英文寫作包** | 17 `.txt` | **34,772** | CC BY 3.0（13）＋CC BY 4.0（4） | 不要古公版書的 19 世紀腔，只要現代英文寫作教學文 |
| `themes/` 下 7 個主題資料夾 | **互不重疊的主題切片**（見下表） | 合計 101 `.txt` | 合計 **6,324,275** | 全部只含 PD／CC BY 3.0／CC BY 4.0 | 想自己調主題配方、又希望組起來不重複的專案 |

*各學段包（小學＋國中＋高中）詞數相加 = `1,572,205 + 991,520 + 3,760,550 = 6,324,275`；純 PD 包＋純 CC BY 包詞數相加 = `6,289,503 + 34,772 = 6,324,275`。*

### 二、`themes/` 7 個互不重叠的主題包（自調配方的秘密武器）

設計巧思：**每一篇 Pool A 來源檔剛好歸屬於以下 7 個資料夾的其中一個**。所以不論你是挑 2 個、3 個主題混合，還是 7 個全混在一起，都不會重複吃到同一本書！

| 路徑（直接 glob `*.txt`） | 主題 | 檔數 | 詞數 | `polynomial(s)` | `derivative(s)` | `electron(s)` | `isotope(s)` | `atom(s)` | `equation(s)` | `molecule(s)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `themes/01_graded_readers_and_stories/` | 分級讀本與短篇故事 | 13 | 564,992 | 0 | 2 | 0 | 0 | 2 | 0 | 0 |
| `themes/02_nature_study_and_botany/` | 自然觀察、動植物與兒童自然科學 | 13 | 1,050,268 | 0 | 0 | 0 | 0 | 9 | 1 | 0 |
| `themes/03_qa_and_howto_handbooks/` | 日常問答與 How-To 實作手冊 | 5 | 600,481 | 0 | 7 | 1 | 0 | 54 | 0 | 4 |
| `themes/04_grammar_rhetoric_and_writing/` | 英文文法、修辭與寫作手冊 | 25 | 2,373,364 | 0 | 175 | 0 | 0 | 8 | 17 | 8 |
| `themes/05_math_algebra_and_calculus/` | 數學：代數、方程式與微積分 | 12 | 403,332 | 184 | 231 | 0 | 0 | 2 | 2002 | 4 |
| `themes/06_chemistry_physics_and_atomic_science/` | 化學、物理、原子與同位素 | 16 | 1,297,066 | 0 | 52 | 850 | 138 | 1746 | 585 | 1010 |
| `themes/07_cc_by_modern_writing/` | CC BY 現代英文寫作教材 | 17 | 34,772 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| **`glob('themes/*/*.txt')`** | **7 套加總（恰好一次）** | **101** | **6,324,275** | **184** | **467** | **851** | **138** | **1,821** | **2,605** | **1,026** |

**實戰例子**：
- **只想補多項式與方程式英文敘述**：拿 `themes/05_math_algebra_and_calculus/`（403,332 詞；集中了 Pool A 全部 **184** 次 `polynomial(s)` 與 **2,002** 次 `equation(s)`）。
- **只想補電子、原子、同位素與分子英文**：拿 `themes/06_chemistry_physics_and_atomic_science/`（1,297,066 詞；有 **850** 次 `electron(s)`、**138** 次 `isotope(s)`、**1,746** 次 `atom(s)`、**1,010** 次 `molecule(s)`）。
- **想要「對話／問答＋步驟指令」的 how-to 手冊語氣**：拿 `themes/03_qa_and_howto_handbooks/`（600,481 詞；含 Boy Scouts Handbook、Enquire Within upon Everything、Inventing for Boys、Catechism 問答書等）。
- **誠實小提醒**：英文單字 `derivative` 在語言學文法書裡也有「派生詞（由其他詞變化而來的詞）」的意思，所以文法主題那 175 次 `derivative(s)` 是文法上的派生詞用法而非微積分；而早期微積分書（如 Thompson《Calculus Made Easy》）常用古典術語 **`differential coefficient`** 稱導數（`differential` 一詞在數學主題包就有 **337** 次）。做數學探針評測時建議同時看 `differential`。

---

## 🛡️ 授權核實與「我們刻意不放進來的東西」

很多公開語料包最大的坑是「以為掛 OER 就能拿來訓練」。這個倉庫的 Pool A 過濾極嚴：

1. **Public Domain（PG 84 本）**：每本都實際下載並保存過 `https://www.gutenberg.org/ebooks/<id>` 的 bibliographic record（bibrec）頁，核實明印 `Public domain in the USA.` 且語言為 `English`。
2. **CC BY 3.0（OHSU）**：只取自 `courses.oermn.org` 課程 `93`（English 10B）、`94`（English 9B）、`95`（English 9A），課程頁明載 Open High School of Utah 與 `http://creativecommons.org/licenses/by/3.0/`。同網站頁尾標 CC BY-NC-SA 3.0 的其他課程一律排除。出處標註 **Open High School of Utah**，每個合輯檔的 `ATTRIBUTIONS.md` 都逐一列出全部 `mod/page` 教學頁 URL。
3. **CC BY 4.0（Lumen／QuillBot）**：我們實際把該作文課程 **55 個章節頁**全部抓下來逐頁檢查授權連結，結果是 **26 頁純 `by/4.0`、12 頁 `by-nc-sa/4.0`、10 頁 `by-nc-nd/4.0`、5 頁 `by-sa/4.0`、2 頁未標授權**！也就是說**同一個課程頁面群裡超過一半其實有 NC／SA／ND 條款**！本語料只挑其中乾淨的 **15 篇純 `by/4.0`** 教學章節，其餘全部拒絕。

### 🚫 本倉庫完全沒有上傳、也不該拿去訓練的素材（只列在這裡當反面教材提醒）

- **CKLA 50 本 Readers**：經我們用 Poppler 逐本查 PDF 版權頁，真實授權是 **32 本 CC BY-NC-SA 3.0 ＋ 12 本 CC BY-NC-SA 4.0 ＋ 6 本 All Rights Reserved（完全不掛 CC！）**，而且只涵蓋 G1–G8，沒有 CKLA G9–G12。因為帶 NonCommercial，甚至那 6 本是版權所有（不可再散布），所以**絕對不放進本倉庫、也不放進 Pool A**。
- **CKLA 34 本 G1–G3 Anthologies**：全部 **CC BY-NC-SA 3.0**（NC＋SA），排除。
- **13 本 Utah OER Science**：PDF 版權頁實測為 **CC BY-NC 3.0**（有 NonCommercial 非商業條款，不是 NC-SA 但仍不能商業／隨意訓練散布），排除。
- **`en_k8`**：裡面混了未過濾的 CKLA BY-NC-SA 等第三方教材，不可公開 commit／再分發，排除。
- **OpenStax**：CC BY-NC-SA 4.0，且版權頁**明文禁止用於訓練 AI／大型語言模型**，連下載都沒有，完全排除。

---

## 📎 `extras_not_in_pool_a/` 裡的 2 個獨立壓縮檔（不在 Pool A 裡！）

這個資料夾**故意不放散開的 `.txt`**，只放兩個 `.zip`，避免有人跑 `glob('**/*.txt')` 誤把它們掃進 Pool A：

1. **`baseline_pd_reference_NOT_IN_POOL_A.zip`**（Public Domain，`pool_a_eligible: false`）
   - 內容：Darwin《On the Origin of Species》（PG #1228）＋ Huygens《Treatise on Light》（PG #14725）的清洗純文字，共 **187,644** 個乾淨詞，兩本都是核實過的 PD。
   - 為什麼單獨放？因為在原始專案裡這兩本是拿來量測 Pool A 改善幅度的**純公版對照基準（`supp_pd_science`）**，刻意不進 Pool A 以免污染基準。
   - 給誰用：如果你的專案手上**沒有**這兩本經典（一本演化生物學經典、一本 17 世紀光學專書），你可以獨立拿來當 PD 閱讀語料；如果你的專案已經有 `supp_pd_science`，就不要重複加。

2. **`by_sa_optional_CC_BY-SA_4.0_pool_a_eligible_FALSE.zip`**（**CC BY-SA 4.0**，`pool_a_eligible: false`）
   - 內容：**Simple English Wikipedia 69 篇（86,255 詞）＋ English Wikibooks 88 篇（113,427 詞）＝ 157 篇、199,682 詞**。
   - 壓縮檔內附：`manifest.json`（**每一篇都有 `pageid`、精確 `revid`、`permalink` 永久版本網址含 `oldid=<revid>`、出處網址與 attribution，且頂層與每個子項目都標明 `pool_a_eligible: false`**）、`ATTRIBUTIONS.md`、`CC_BY_SA_4.0_LICENSE_NOTICE.md`。
   - **什麼是 ShareAlike（SA）義務？** CC BY-SA 4.0 允許分享與改編，但如果你公開散布由它改編的材料（Adapted Material），必須以 **CC BY-SA 4.0** 釋出，且須署名（含修訂永久連結）與標明修改（原始清理已移除模板、wiki 標記與短段落）。
   - **只有你的專案願意遵守 CC BY-SA 4.0 時，才解壓使用！嚴禁把這個 zip 混進標榜無 SA 的 Pool A。**

---

## 📚 完整出處、哈希與重現方式

- **`MANIFEST.json`**（根目錄）：所有 16 套 Pool A 包的機器可讀索引＋2 個隔離 zip 的 sha256。
- **每個語料包資料夾內**：
  - `manifest.json`：該包每個 `.txt` 或 `.jsonl` 的檔名、`bytes`、`words`、`sha256`，以及來源文件數與授權統計、詞根覆蓋次數。
  - `ATTRIBUTIONS.md`：逐本書名、作者／來源機構、原始 URL、bibrec 授權頁 URL（或 CC BY 3.0／4.0 授權 URL）、OHSU 全部子頁 `page_urls`、以及 CC BY 要求的「已修改標示」聲明。
- **`loader.py`**：零依賴的 Python 讀取小工具。
- **`tools/build_packs.py`**：產生本倉庫所有套裝的打包腳本。語料的下載與清洗本身是由 **MoonBit 原生管線**完成並通過 sha256 稽核；本打包腳本在執行時會再次驗證來源 `.txt` 的 sha256 與 `manifest.json` 完全一致才開始組裝，確保分發過程一字未改。
- 由於 `.gitattributes` 指定 `*.txt` 使用 LF，clone 到 Windows／Mac／Linux 後檔案 `sha256` 都能與 `manifest.json` 對上。

---

## English Quickstart (For International Projects)

**What this is:** Ready-to-use plain-English corpus packs built from **Pool A**, containing **ONLY Public Domain (84 Gutenberg books verified `Public domain in the USA.` on bibrec), CC BY 3.0 (Open High School of Utah, 13 lesson bundles = 94 lessons), and CC BY 4.0 (15 pure `by/4.0` Lumen composition chapters out of 55 audited QuillBot pages)**. Cleaned to plain English prose with **original casing preserved** and **zero `<unk>` tokens**.

**Why it is different:**
- **6,324,275 clean alphabetic words (`[A-Za-z]+`), 36.5 MB** in full Pool A, spanning G01–G12 (grades mapped to elementary G1–6, junior secondary G7–9, senior secondary G10–12).
- Rich in academic STEM words missing from a pure 19th-century PD baseline (Darwin #1228 + Huygens #14725): `polynomial(s)` **184** (baseline 0), `derivative(s)` **467** (baseline 0; plus **364** `differential` from classic `differential coefficient` terminology), `electron(s)` **851** (0), `isotope(s)` **138** (0), `atom(s)` **1,821** (4), `equation(s)` **2,605** (1), `molecule(s)` **1,026** (0).
- **16 ready-made Pack A bundles** (grade files, single `input.txt`, 101 individual files, sharded JSONL with per-record license/source, school bands, strict Public-Domain-only, CC-BY modern writing, and **7 non-overlapping thematic slices**). Combining all 7 folders in `themes/` via `glob('themes/*/*.txt')` yields full Pool A **exactly once**.

**Copy-paste usage:**
```bash
# Grab just the single-file G01–G12 corpus (36.5 MB, UTF-8):
curl -L -o pool_a_g01_g12.txt https://raw.githubusercontent.com/vv0101v01/lllsd/main/sets/full_single_file/pool_a_g01_g12.txt
```
```python
from datasets import load_dataset
ds = load_dataset("json", data_files="sets/full_jsonl_chunks/*.jsonl")  # fields: text, grade, license, license_url, source_url
```

**Licensing & attribution compliance:**
- Every pack folder's `*.txt` files contain **only corpus text**; `ATTRIBUTIONS.md`, `README.md`, and `manifest.json` use `.md`/`.json` extensions so `*.txt` globs never pick up license boilerplate. `ATTRIBUTIONS.md` lists full titles, authors/Open High School of Utah/Lumen Learning attributions, URLs, license URLs (`https://creativecommons.org/licenses/by/3.0/`, `https://creativecommons.org/licenses/by/4.0/`, or bibrec PD links), and modification notices (cleaning, removal of Gutenberg headers/footers, markup, and concatenation).
- **Zero NC, SA, ND, or All Rights Reserved material in `sets/` or `themes/`.** CKLA (32 BY-NC-SA 3.0, 12 BY-NC-SA 4.0, 6 **All Rights Reserved**), CKLA Anthologies (BY-NC-SA 3.0), Utah OER Science (BY-NC 3.0), `en_k8`, and OpenStax (BY-NC-SA + explicit no-LLM-training clause) are **NOT included anywhere in this repository**.
- **Two quarantined ZIP archives in `extras_not_in_pool_a/`** are clearly marked `pool_a_eligible: false` and are **NOT part of Pool A**: (1) the PD baseline reference books (Darwin #1228 + Huygens #14725, excluded from Pool A by design), and (2) an optional **CC BY-SA 4.0** corpus (69 Simple Wikipedia + 88 Wikibooks items = 199,682 words) that carries **ShareAlike** obligations — use it **only** if your project accepts CC BY-SA 4.0, and never mix it into Pool A. Both zips include per-item attributions (and full `revid`/`oldid` permalinks for the BY-SA items).

**Honest limitations:**
- Historical public-domain books (mostly 19th/early 20th century) use period spelling, moralizing tone, and terminology (`differential coefficient` for derivatives); grade labels reflect reading/subject depth, not modern Common Core alignment. Pool A is a clean **supplemental** natural-English and academic-vocabulary corpus (~6.32M words), not a multi-billion-token pretraining corpus by itself.
- Texts are **not pre-tokenized** into `.bin` files on purpose: you can train or apply your own tokenizer (byte-level BPE, SentencePiece, tiktoken, etc.) without vocabulary mismatch.

---

## 免責聲明與小工具授權

`loader.py` 與 `tools/build_packs.py` 以 **MIT License** 釋出。語料正文依上表各自的原授權（Public Domain / CC BY 3.0 / CC BY 4.0；隔離壓縮包內 BY-SA 文本則為 CC BY-SA 4.0）授權使用。使用語料即表示您理解並遵守對應的授權條款（特別是 CC BY 的署名／連結／修改標示義務）。
