# CHANGELOG

本檔遵循 [Keep a Changelog](https://keepachangelog.com/zh-Hant/) 格式；
日期為提交日（UTC+8）。分類：`Added`／`Changed`／`Fixed`／`Removed`／`Docs`。
維護規則見 [AGENTS.md](AGENTS.md)「文檔架構守則」：每一**使用者可見**變更
（定理、測試、eDSL、公開 API、文檔架構）皆須在 `Unreleased` 累積條目。

## [Unreleased]

### Changed

- **範疇5 算法內部品質重構**（`ops/`，語意不變、全測試保持綠）：
  - 共用計算原語集中：`mat_mul_flat`（原匿於 traced）、`dist_step/dist_iterate/
    dist_max_diff`（原匿於 sds）移入新檔 `ops/prim.mbt`，供 behavior／dyncat／
    tangent／sds 共用；跨檔隱藏 helper 之結構缺陷修正。
  - `stationary_residual`（sds）改為**委託 `@fep.stationary_residual`**（pushforward
    同式），消除與 `fep/ness` 的跨範疇重複數學。
  - 命名統一：`opsys_*` → `opensys_*`（與 `OpenSys`／`mk_opensys` 一致；
    含 `lm/state.mbt` 調用與 `docs/theory.md` 記述）。
  - 清除範疇5 死碼 27 項（`ops/iface` 零引用封裝 23、`ll_rewrite`、`quad_sin`
    及其唯一下游 `math_sin`），全倉 grep 親驗零引用。

### Added

- **46 層堆疊架構（45→46）**：範疇5 新增承重層 `e_behav 行為複合`
  （對應 behavior_compose／series 複合律能力）——承重 40→41（9+7+8+9+8）、
  加注意力 5（歸屬 cat1×1、cat2×2、cat4×1、cat5×1）＝ **46 層**；
  `pipe/layers.mbt` 與 `layers_test.mbt` 契約同步（layer_count／entries／
  stack／尾層接線），架構說明見 `README.md`「46 層堆疊架構」段。

- **docs/ 文檔架構**：新增 `docs/notation.md`（記號與容差約定）、
  `docs/catalog.md`（eDSL／檔案／定理／測試深度目錄）、`docs/theory.md`
  （理論正文，原 `THEORY.md` 遷入）、`docs/archive/`（歷史文檔歸檔）；
  根目錄新增本檔 `CHANGELOG.md`。

### Changed

- **README 重構為入口文件**：深度目錄（eDSL 對照表、檔案地圖）移入
  `docs/catalog.md`；輪次敘述收斂為「歷程摘要表」＋本檔逐版記錄。
- **歷史文檔歸檔**：`README.mbt.md`（舊版 README）、`PLAN-語言知識推理解耦型一體.md`、
  `THEORY-注腳.md`、`PROPOSAL-上下文機制.md`、`ABLATION-P3.md`、`AUDIT-P0-P2.md`、
  `AUDIT-第七輪.md`、`PRETRAIN-lllsd.md` → `docs/archive/`（只勘誤、不更新）。
- `AGENTS.md` 新增「文檔架構守則」（文檔地圖、同步矩陣、歸檔政策、連結與格式規則）。

## [2026-12-22] — 三空間特化批次 · P0–P4 路線圖 · 應用級升級

### Added

- **三空間特化批次（14 族 ×3，+42 Thm）**：沿 `linalg.mbt` 第一同構定理模板，
  將 14 族定理投映到正交／對偶／商三空間——`T4-jt-5/6/7`、`T4-hg-5/6/7`、
  `T3-bf-3/4/5`、`T3-fp-3/4/5`、`T3-fig-2/3/4`（首進 cmd）、`T2-fb-4/5/6`、
  `T2-vb-3/4/5`、`T2-co-3/4/5`、`T-pf-6/7/8`、`T-bl-5/6/7`、`T-kp-6/7/8`、
  `T-bayes-5/6/7`、`T5-qc-5/6/7`、`T4-lap-2/3/4`；cmd **186→228**、
  14 個合併族測試、測試 **490→504**（`79ba479`）。
- **P1**（`ffb3a1e`）：16 條 Thm 進 cmd（170→186）＋ `T-hctx-1..10`/`T-lkri-6`
  同名 test（+11）；`T-dsl-4` 分斷言修法、`edsl2_export` 補上；decode 疊
  `ModelActionMask`。
- **P2**（`d711e9d`）：`E_cache`＋有序融合 FactorEmb 接可微 CE；§3.2 段落編碼器
  與 `inject_segment`；train-only 16k BPE（merges sha256 MATCH）；val NLL 可複現。
- **P3**（`6994c71`）：解暫停審批門＋E 增次政策（E=2 鎖定）；可微 CE 訓練步
  （逆拓撲反向＋動量 SGD）與同後端逐位 checkpoint；消融量測與 `ABLATION-P3.md`。
- **P4**（`07fe5bd`）：`cell3_window` → O(V log K) min-heap；工具/環境池授權門
  （預設拒）；三平面閉環 e2e（語言段落→知識過濾→推理注入／憑證鏈）。
- **T-lkri-1..5 應用級升級**（`77d7256`，PR #1）：生產接線＋真實套件測試＋死碼移除。

### Changed

- 計數同步：README/AGENTS/lm-README → 測試 490/486、cmd 186；PLAN §11.1/§13；
  THEORY-注腳 33（三空間批次記錄）。
- 除錯去重減債輪（`2f9746c`）：p3/p2 測試清理、`fusion_param_count` 口徑斷言。

### Fixed

- 穩定性修復批次（2026-12-22，`6cae8ef`…`8343153`）：圖重寫跑到不動點、
  `blackwell_le` 超限回 `None`、就地寫入擋危險別名、NaN 傳播全鏈（cmd/world/lm/attn）、
  團樹 RIP 與 α-非循環共形、穩態分佈轉置、對數查表小端誤差、Windows CRLF 清單路徑、
  expm 縮放平方、svd_small Jacobi 尺度不變等 17 項。

## [2026-12-21] — 第六／七輪落地 · 語料入庫

### Added

- **NTF 與第七輪三件**（`af26ecc`）：神經張量融合層（T-ntf-1..10）、
  幾何尾巴守恆（`e_ntf_tail`）、tcore 不物化 FMA（`e_ntf_tcore`）、
  快慢奴役學習（`e_ntf_slave`）——eDSL **100→103**。
- **lm 語料**：byte-level BPE 與 en_k8（`18b407e`）、語料審查與應用級分詞
  （`8d09563`）、`pool_a` 101 檔入庫（PD 84＋CC BY 13＋CC BY-SA 4，無 NC）
  與 train/val split（`9c0c6a8`）。

### Changed

- NTF 由範疇1 搬至範疇2（`optics/`）；`pipe` 40→45 層；`attn` 五格實作
  （`5fa43c0`）。

### Docs

- README 標註語料 CC BY-NC-SA 非商業限制（`0960ca7`，後由 pool_a 取代）。

## [2026-12-16] — 第四／五輪（lm 狀態與 SSM）

### Added

- 第四輪：多詞上下文狀態（leaky×OpenSys 串聯×BSR）、d=128/H=256、
  sheaf 視窗、特殊 token（`2fde006`）。
- 第五輪：驚奇度門控 SSM×槽庫、`<think>` 主動推理閉環、線上自然梯度、
  增量 BPE 8192、大語料預訓練（`2a9c99b`）。

## [2026-12-15] — 第三輪與 lm 起步

### Added

- 第三輪：ZDD、c-component 分解、列生成＋編碼系統重構（廢全域位元遮罩 →
  TwinSeq/Arena/Strided＋編碼標籤）（`4b19615`）。
- `world/` 模型世界×四機制（460 ticks）＋`probe/` 診斷（`d4aa703`）。
- `lm/` 語言模型層六模組（正規化/預分詞/BPE/Arena 嵌入/輸出投影/FEP 解碼）
  （`a777d5c`）。

## [2026-12-13 ~ 12-14] — 範疇5 · 接口與管線 · 圖解

### Added

- 範疇5：操作元與線路圖及動態系統（`9fe418c`）。
- 五範疇接口封裝（握手/黏合/eDSL 高階/產生器/主序乘積）＋ ops 底層五引擎
  ＋ pipe 雙向管線（`1a08e4c`）。
- Mermaid 架構圖解：C4 上下文/容器、ER、DFD、線路圖（`f96fa85`、`1d003fa`、`7cfba2a`）。

### Fixed

- 介面/管線/底層契約測試補齊與三處正確性缺陷（`be09528`）。

## [2026-12-12] — 初版與範疇2/3/4

### Added

- 初版：馬可夫範疇公理基底 · 14 種 eDSL · 可執行定理體系（`b49b82c`）。
- 範疇2：參數化態射、雙向光學與貝氏透鏡引擎（`2617bfe`）。
- 範疇3：自由能原理與主動推論（`0057309`）。
- 範疇4：層論與黏合原理（`0720624`）。

### Changed

- 範疇2/3/4 審查輪：除錯、去重、減債、防隱患（`e28f04a`、`ef7fd07`、`094f710`）。

[Unreleased]: https://github.com/vv0101v01/systemlll/compare/main...HEAD
