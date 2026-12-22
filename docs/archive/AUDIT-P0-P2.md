# AUDIT-P0-P2 — 語料輪除錯／去重／減債／清死碼審計（2026-12-21）

> 範圍：P0 批覆記錄 → P2 素材管線半程（語料入口、manifest/split、T 實測、死測試復活、
> 殘留清理、計數同步）。方法：全庫掃描（單趟 Counter 計定義×引用、剔註釋、排除 `_build`）
> ＋ grep 殘留 ＋ `moon check --deny-warn` / `moon test` 驗證。
> 基準：`0960ca7`（origin/main，語料輪前）＋本輪改動；交付推送見文末。

## 1. P0 批覆記錄（三問三答，全過）

| 問 | 答 |
|----|----|
| ①三平面鐵律（𝔏/𝔎/𝔎…mask 語言更新、感知黏合照做）理解有冇錯 | **過**——理解正確 |
| ②3.35M 模型口徑＋T×E 導出式呈現量 OK？ | **過** |
| ③pool_a 主題配比（7 主題分層）／93-8 切分／36MB 入庫 OK？ | **過（入庫=commit 一次到位）** |

記錄同步存 `PRETRAIN-lllsd.md` §8-E 與 `PLAN-…md` §7 P0 行。

## 2. 死碼審計：**0**

- 掃描：1,450 個定義（fn/test/let，剔註釋行、排除 `_build` 生成物），逐一查同檔＋跨檔引用
  → **0 個零引用定義**。
- 全庫 `TODO`/`FIXME`/`HACK`/`XXX` 註釋標記：**0**。
- 註：首版 O(n²) 掃描 60s 超時；改單趟 `Counter(findall)` 後 1.1s（方法論記檔，勿回退）。

## 3. 沉餘（重複）審計：真沉餘 **0**

| 對象 | 判定 | 理由 |
|------|------|------|
| `stationary`（coalgebra.mbt:113 vs fep/ness.mbt:62） | **非沉餘，保留** | 前者冪迭代求平穩分佈（markov cat1），後者線性方程組精確解（EPR 定理用）——體不同、語義不同 |
| `stationary_residual`（fep/ness.mbt:133 vs ops/sds.mbt:112） | **非沉餘，保留** | 前者 (pi,p) Kernel 推前檢查，後者 (pi0,p,k) 迭代+步進檢查——簽名/語義不同 |
| 其餘跨檔同名 | 忽略 | 全為 `_build/**/__generated_driver_*` 生成驅動 |

## 4. 舊語料（en_k8 分2池）殘留：4 處 → **全清**

| # | 位置 | 處置 |
|---|------|------|
| 1 | `lm/train/main.mbt:2,60-63`（檔頭＋硬編碼雙 gz 入口） | **改**：manifest→`filter_split("train")`→`load_texts`（93 檔）；檔頭改 pool_a |
| 2 | `lm/audit/main.mbt:2,97-98`（同上） | **改**：pool_a 101 檔全量（audit 即 T 實測入口） |
| 3 | `lm/corpus/corpus.mbt:5-6`（檔頭註解指 en_k8 為現行語料） | **改**：檔頭改為 pool_a 規格，en_k8 標「已不入庫、不再讀取」，supp_pd 標「僅供 gz 測試」 |
| 4 | `lm/corpus/corpus_test.mbt` T-lm-corpus-1（指不存在之 en_k8 → **永遠 skip 的死測試**） | **修**：改指 in-repo `supp_pd_science.txt.gz`，測試復活真執行；另加 T-lm-corpus-3 |

`.gitignore` 僅排 en_k8（保留，防本地檔誤入）；pool_a 不排 → 本輪入庫。
文檔殘留：README/AGENTS 之 en_k8 引述已改寫（授權段、I/O 段、runner 段）；
`docs/theory.md`（原 `THEORY.md`）與 `docs/archive/THEORY-注腳.md` 屬文檔重構後的新路徑（歷史內容未動）。

## 5. 其他除錯／去重

- **audit 重複正規化去重**：舊版對 base/supp 兩池各做一次 `normalizeText`+`preTokenize`（探針用），
  之後再對合併語料做一次——同一工作做兩遍。新版單遍：探針移至主 `norm`/`pieces` 之後。
- **T-lm-corpus-1 死測試復活**（見 §4#4）。
- **README/AGENTS 計數滯後修復**：349→**375** 測試、wasm 347→**372**、
  corpus I/O 描述補新 API、`lm/train` 描述改 pool_a train split、語料授權段改 pool_a 口徑。
  （`moon run cmd/main` 170/170 定理不變——cmd 報告不含 corpus 測試項。）
- **corpus API 型別除錯**：`split` 回傳 `Iter[StringView]`（非 Array）；`starts_with`→`has_prefix`、
  `to_string`→`to_owned`（deny-warn 下 deprecation 即錯誤）——已全修，0 警。

## 6. T 實測（`moon run lm/audit --release --target native`，pool_a 全量）

```
@@load pool_a files=101 chars=36,391,788 ms=351
@@norm chars=36,280,320 dropped=1,393 spaces_collapsed=110,074 mapped_punct=36,508
@@probe_summary total=30 hit=30 still_missing=0        ← 30/30 全中
@@pre pieces=14,946,620 words=6,942,559
@@bpe 16,384: merges=16,097 token_ratio=1.0309 single_token=95.17% unk=0 lossy=0  T=15,408,447
@@bpe 32,768: merges=32,481 token_ratio=1.0126 single_token=97.92% unk=0 lossy=0  T=15,135,563
@@emb  leaves=287 factor_params=36,736 dense=2,097,152 saving=×57.09
```

- **T 鎖定 15,408,447（Brain-1 口徑）**；估算 15M 偏差 +2.7%，±5% 內（PRETRAIN §3 表已填）。
- chars/token=2.354、tok/word=2.219；四指標缺「每主題 token 佔比」→ P1 補。
- 16k 詞表下 12 個 freq≥30 碎片詞（Debierne/glimpse/…）——Brain-1 覆蓋面記錄，非錯誤。

## 7. 切分與入庫（P0 批覆③落實）

- `lm/data/pool_a_manifest.txt`：101 路徑，檔名序（theme 目錄/檔名），確定性。
- `lm/data/pool_a_split.txt`：逐 theme `sha256(rel)` 排序取前 `⌈n×0.05⌉` 入 val →
  **train 93（33,760,969 B）／val 8（2,734,223 B）**；8 val 檔逐一列於 PRETRAIN §8-B。
- 新測試 `T-lm-corpus-3`：101 檔存在性＋size 總和 **== 36,495,192**＋partition 93+8=101＋
  `load_text` 煙霧——防清單漂移。

## 8. 驗證狀態（本輪）

- `moon check --deny-warn`：**0 錯 0 警** ✅
- `moon test --target native`：**375/375 passed**（374+1 新；T-lm-corpus-1 由 skip 轉真跑）✅
- `moon test --target all`／`moon run cmd/main`／`moon fmt`／`moon info`：推送前跑（見下）。
- pool_a 101 檔＋2 清單 commit（36MB，單檔 <100MB 合規）。

## 9. 未做（誠實邊界，綁後續里程碑）

| 項 | 狀態 | 入口 |
|----|------|------|
| P1 `brain/`＋`hctx.mbt`（BrainState/單步 v2/DecSnap/trace、T-hctx-0/5、1M 吞吐試跑） | **未動** | PLAN §2.2 藍圖、§7 P1 行 |
| P2-C `factor_embed` 接入 `lm/pretrain.mbt:228`（替 `embed_new`） | ⬜ | 值已實測 ×57.09（本檔 §6） |
| P2-C ZDD grammar→decode 硬遮罩接線 | ⬜ | `lm/grammar.mbt`（零引用）→`lm/decode.mbt:560` 候選懲罰點 |
| 每主題 token 佔比（T 四指標之第 4） | ⬜ | audit 加 per-theme 分組 |
| val 8 檔 NLL 三口徑、E 決策、吞吐日程 | ⬜ | P1/P3（PRETRAIN §8-D） |

## 10. 交付

- 代碼：`lm/corpus/corpus.mbt`（+4 API）、`corpus_test.mbt`（修 1 加 1）、
  `lm/train/main.mbt`、`lm/audit/main.mbt`。
- 資料：`lm/data/pool_a/`（101 txt）、`pool_a_manifest.txt`、`pool_a_split.txt`。
- 文檔：README.mbt.md、AGENTS.md、PLAN-語言知識推理解耦型一體.md、PRETRAIN-lllsd.md、本檔。
- 推送：`github.com/vv0101v01/systemlll` main（PAT 一次性 URL，不落盤）。
