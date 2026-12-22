# AGENTS.md — 開發與文檔守則

本文件給**在本倉庫工作的代理／貢獻者**（人與 AI 皆然）作為行動守則。
目標是長期可維護性優先於短期修補：不靠猜測修復問題；每項改動都應對齊已記錄的
設計意圖，不留下隱蔽回退、虛構驗證或無記錄的行為。

## 基本方向

- 每一輪工作都要先建立**可觀察事實**：現行建置／測試／驗證命令的輸出、
  由程式碼與套件介面導出的相依關係、明確指出未知項；**證據優於推測**。
- **可觀測性先於功能**：先能看見失效方式，才能證明修復有效。
  「程式碼合理」不等於「修復已驗證」。
- 以小步驟修改：分離重構與行為變更；改動後立即重新驗證。
- 守護**專案意圖**而非表面文字：過時的 README、斷言或名稱不能凌駕於實際架構；
  意圖不清時先核對設計筆記與套件 API，再動手。
- **明確分離「事實／推測」與「已完成／未完成」**：
  - 事實＝已執行命令的輸出、程式碼中可展示的機制；
  - 推測＝基於模式匹配或歷史脈絡的判斷，未經驗證。
- **假設必須標記**：如對斷言來源、舊實作語意、授權範圍或 API 行為不確定，
  要在結論或回報中標為待核實，不可寫成已確認事實。
- **不虛構驗證**：不可聲稱已跑測試、審閱或稽核，除非輸出可見或已記錄；
  記錄命令、目標與結果。
- **每項修復都要先建立回歸基礎**：改動前先寫能暴露該問題的測試或可觀察檢查，
  修復後再確認它由紅轉綠。
- **不得放寬既有斷言**：不可靜默擴大 eps、跳過條件、替換為空殼，或僅為使測試通過
  而改動測試；若原假設錯誤，應保留證據並明確記錄設計變更。
- **修復時不得移除未經證偽的既有能力或測試**。
- 若發現既有缺陷，先回報證據；只有在確認安全後才可修復或隔離。
- **禁止「恆真永綠」**：測試與斷言必須能證偽。
- 重構後須執行**死碼掃描**：檢查已移除公開符號的殘留引用（文件、測試、其他模組），
  並在回報中列出掃描範圍與結果。
- **不臆造外部事實**：未搜尋就不可斷言外部事件、授權條款、API 版本或研究結果；
  需要外部資料時先檢索來源並記錄出處。
- 任何非使用者提供的 token／密碼／私鑰都必須由工具以固定檔名（如 `/tmp/.ghtok`）
  交付，並在使用後立即刪除——**不得寫入工作區任何文件**。

## 倉庫方向

- 專案語言：**MoonBit**，套件命名空間以 `@markov` 為根，**根套件名 `markov`**。
- 五範疇：1 馬可夫範疇（根套件）、2 作用範疇（`optics/`）、3 自由能（`fep/`）、
  4 層論（`sheaf/`）、5 操作元（`ops/`）。
- 模組地圖：見 [docs/catalog.md](docs/catalog.md) §2「檔案地圖」——
  **以該處為準**（本文不重抄）。
- eDSL 語法目錄（103 種）：見 [docs/catalog.md](docs/catalog.md) §1。
- 理論正文：見 [docs/theory.md](docs/theory.md)（含驗證策略，優先於任何摘要）。
- 主驗證入口：`cmd/main` 定理報告、`moon test`、wasm 執行、探針與可觀測性。

## 文檔架構守則

### 文檔地圖（活文件 vs 歸檔）

| 文件 | 性質 | 更新時機 |
|---|---|---|
| `README.md` | **活**入口 | 使用者可見變更：現況計數、快速開始、架構圖損壞、導覽表 |
| `CHANGELOG.md` | **活**版本記錄 | 每一使用者可見變更（定理/測試/eDSL/API/文檔架構）累積到 `[Unreleased]` |
| `AGENTS.md` | **活**守則 | 守則或架構政策變更（含本節） |
| `docs/notation.md` | **活**約定 | 新記號、新容差級別、新命名規則 |
| `docs/catalog.md` | **活**查表 | eDSL 增減、檔案異動、定理/測試計數變動 |
| `docs/theory.md` | **活**理論 | 數學內容或驗證策略變更 |
| `docs/archive/*` | **死**歷史 | **只勘誤（錯字、斷鏈），絕不更新內容或計數** |
| `lm/README.md` | 套件內筆記 | 該套件設計變更時 |

### 計數同步矩陣

以下計數在多處出現，**任一變動時須同批同步全部落點**（變更後逐一 grep 複核）：

| 計數 | 落點 |
|---|---|
| 測試數（504 wasm/native、500 wasm-gc/js） | `README.md` 現況、`AGENTS.md` Gates 段、`docs/catalog.md` §4、`lm/README.md` |
| cmd 定理數（228、14 分隔） | `README.md` 現況與定理體系、`AGENTS.md` Gates 段、`docs/catalog.md` §3 |
| eDSL 種數（103） | `README.md` 簡介、`docs/catalog.md` §1 |
| 定理 id／分隔 | `cmd/main` 內容、`docs/catalog.md` §3 |

寫法：計數句統一寫成「A/B」（如 `504/500`＝wasm/wasm-gc 或 native/js，
視語境標明）；不得只更新其中一處。

### 變更分類（對應 CHANGELOG）

| 變更 | 須更新 | CHANGELOG 類別 |
|---|---|---|
| 新定理／新測試 | catalog §3/§4、README 現況、AGENTS Gates | Added |
| eDSL 增減 | catalog §1、README 簡介 | Added/Removed |
| API/行為變更 | theory（如涉數學）、README（如涉使用） | Changed/Fixed |
| 文檔重構（移動/改名） | 本節地圖、所有指向該檔的連結、CHANGELOG | Changed |
| 純錯字／斷鏈 | 該檔本身 | 無需（archive 除外：記於勘誤） |

### 歸檔政策

- 一份文件從「活」降為「死」的條件：其內容已被其他活文件**完整取代**，
  或已屬歷史記錄（輪次敘事、審核報告、提案、消融）。
- 歸檔步驟：① 內容併入對應活文件 → ② `git mv` 至 `docs/archive/` →
  ③ 修正**全倉連結**（含程式碼註解、其他文檔）→ ④ CHANGELOG 記入 →
  ⑤ `grep` 舊路徑確認零殘留。
- 歸檔後的文件**永不**再更新內容（含計數）；發現錯誤只在本檔「勘誤」記錄。

### 連結與格式

- 所有 markdown 連結必須指向**存在的檔案**（新 README、docs/ 內連結尤甚）；
  重構後以 `grep -rn '](舊路徑' --include='*.md'` 複核。
- 引用他檔時用相對路徑（`docs/…`、`../README.md`），不寫絕對路徑。
- 程式碼註解中引用文檔路徑同樣要隨重構更新（`lm/*.mbt`、`optics/*.mbt` 等）。
- 文件內不得出現憑證、token、密碼（含歷史文件；發現即以佔位符替換並記錄）。

## 語言知識推理解耦

- **語言知識層與推理解耦**：不把語言知識寫進推論層。
- 需要多語能力時，走語言模型層（見 `lm/README.md`），不在推論層硬編碼字詞表。
- 需要世界知識時，注入**世界模型／語料**（`world/`、`lm/corpus`），
  不在推理規則裡寫死。
- 機率、幾何、統計等數學核心保留**明確、可驗證、可審計**——不包成黑箱、
  不把推論能力外包給大模型。

## 硬性禁止

- **`lm/pause.mbt` 的 `pretrain_paused` 必須維持 `true`**——
  預訓練暫停閘是硬性政策。
- **不得 import `lm/corpus`**：語料是授權受限的真實文本（PD/CC），
  不得被通用程式碼依賴；只有 `lm/` 內部工具可讀。
- 不得將授權受限語料寫入理論文件或通用套件。

## 警告與檢查即錯誤

- **`moon check` 必須完全乾淨**：新增任何警告等同失敗，需修復或明確隔離。
- 這與 `deny-warn` 不同：不是「把警告升格為錯誤」，而是**警告即錯誤**。
- 範例：`T-bayes-1` 的非窮盡 match（未涵蓋 `Some(true)`）——即使行為正確，
  也要**拆成可窮盡情況**，而不是加 `else` 吞掉。

## 全域斷言與五範疇輔助

- `markov.mbt` 提供全域 `assert_true(cond, msg)`，所有套件共用；
  禁止每個套件各自定義 `assert_true`（測試檔亦同——避免遮蔽）。
- 五範疇測試輔助：1 `check_close`/`check_kernel`、2 `check_close2`/`check_kernel2`
  （另有 `check_close3` 三值不等式 `a≤b≤c`）、3 `close3`/`kernel3`、
  4 `close4`、5 `close5`。
- 對稱單oidal 證據：`tensor_eq`、`tensor_assoc`、`tensor_unit_l`、`tensor_unit_r`、
  `tensor_symm`、`tensor_cong`、`tensor_left_*`/`tensor_right_*`、`id_left`/`id_right`
  ——**一律用記憶體相等**（`equal_int_array`），不用 epsilon。

## CI 與門禁

CI 目前執行（三作業系統、PR 與 push main；見 `.github/workflows/stable_check.yml`）：

1. `moon check --deny-warn`；
2. `moon fmt && git diff --exit-code`；
3. `moon test --target all`（wasm **504**、wasm-gc **500**、js **500**、
   native 504 中 492 passed＋12 unsupported）；
4. `moon check --release` ＋ `moon test --release --target all`。

`cmd/main` 定理報告：`moon run cmd/main` → **228 項**（14 分隔），目標 228/228。

## 慣例與數值律

- 所有數值比較用 `1.0e-12` 容差（分級見 [docs/notation.md](docs/notation.md) §5）。
- 每條定理有**可證偽殘差**（`residual_le`）或明確失敗模式。
- 測試必須是**非空的、非恆真的**（獨立路徑計算、負見證、實測量測）。
- 五範疇各層的 epsilon 在實作內**手動**指定（禁自動化）。
- **禁 `Double ==`**：IEEE 情況（NaN≠NaN）與跨後端行為不可預期。

## 新定理的落地路徑（摘要）

1. 數學定義：`docs/theory.md` §N；
2. 語法入口：`e_<域>_<動作>` 或公開 API，帶 doc 與可觀測性；
3. 基底定理：**先寫可證偽測試（紅）→ 實作（綠）→ 定理報告**；
4. 依賴鏈：定理 → 實現 → 測試 → 文件，每步由上一步驅動；
5. 計數同步＋CHANGELOG 條目（見本檔「文檔架構守則」）。

（詳見 [docs/theory.md](docs/theory.md) §V「新定理與實作的落地路徑」。）

## MoonBit 技術約束（易錯清單）

- 物件＝`Int` 遮罩：子物件以 `1<<i` 表示，空遮罩＝0；張量用主序乘積。
- 型別別名：`type F = Int -> Float`、`type Kernel = Int -> Int -> Float`、
  `type Dist = Kernel`（**無 `.tab` 館方法**）。
- 型別參數只能由函式呼叫推斷；`Array[T]` 需顯式型別或註解。
- `if`/`else if`/`else` 各分支需同型別；數值函式全域唯一名。
- 標籤參數需**完整簽章**（`f(x : Int, ~scale : Float)`）；省略預設值=0.0。
- 高階函式參數必須是 `fn` 型別（如 `g : fn(Int) -> Int`）。
- 結構體欄位存取需 `mut`；整數 shift 右側為 `Int`（`1U << n`）。
- 比較回傳 `Int`（`<0/=0/>0`），不可當 `Bool`；`f(n) + f(m)` 需括號。
- `String::index_of` 回傳 `Int?`，必須 `match`；`to_int()` 不可省。
- **禁 `typealias`、禁 `size()`、禁手動 `Show`**（專案禁則）。
- 字串插值：`\{x}`；**`Int32` 顯式寬度**（v0.10.19 起 `Int→Int32`）。
- 測試檔 import 要**具名**（`import markov.{...}`）；用 `@pkg.symbol` 指名。
- `root` 套件（`markov`）**只 import `core`**，不依賴其他套件。
- `moon fmt` 需保留 `moon.mod.json` 的 `version` 欄位，勿動結構。

## 驗證命令

```bash
export PATH="$HOME/.moon/bin:$PATH"

# 唯一允許執行 moon fmt 的地方：/var/tmp/sysl-nightly 的 linked worktree
# （/home/user/systemlll 凍結 clone 與主 clone 嚴禁 moon info && moon fmt）
cd /var/tmp/sysl-nightly

moon check --deny-warn        # 0 警告
moon test --target all        # 504/504 wasm、500/500 wasm-gc、500/500 js
moon run cmd/main             # 228/228
git diff --exit-code          # fmt 冪等

# 另一端驗證（release）：在 /var/tmp/sysl-nightly 以 linked worktree 驗證
#   moon check --release --deny-warn
#   moon test --release --target all
```

- **主 clone（`/home/user/systemlll`）與凍結 clone 嚴禁 `moon info && moon fmt`**
  （會寫 `moon.mod.json` 與 `.gitignore`）——fmt 僅在 linked worktree 執行。
- **`lm/pause.mbt` 的 `pretrain_paused` 必須維持 `true`**（硬性政策，見上）。

## 提交身份

- 本倉庫要求提交具名。設定：

```bash
git config user.name "plan-revise"
git config user.email "plan@local"
```

- 或**單次**指定：`git -c user.name="plan-revise" -c user.email="plan@local" commit …`
- 不修改其他專案的全域 git 身分。
- 推送以**先 fetch、避免強制推送**為原則；CI 綠後再合併。
