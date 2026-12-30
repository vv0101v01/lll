# CHANGELOG

本檔遵循 [Keep a Changelog](https://keepachangelog.com/zh-Hant/) 格式；
日期為提交日（UTC+8）。分類：`Added`／`Changed`／`Fixed`／`Removed`／`Docs`。
維護規則見 [AGENTS.md](AGENTS.md)「文檔架構守則」：每一**使用者可見**變更
（定理、測試、eDSL、公開 API、文檔架構）皆須在 `Unreleased` 累積條目。

## [Unreleased]

### 新增程式碼審查：除錯、去重、減債與圖表同步（2026-12-30）

#### Fixed

- `glue/component.mbt` 範疇4：Envelope 的 `Dense(mask, len)` 遮罩由 `0b0011` 修正為
  `0b1111`（補丁 4 格對應有限點集 0..3）；Voroběv 可黏合性由 `bell_violation` 給出
  精確缺口而非常數 1.0；A 邊緣為零時以 `glue.component.sheaf` 名義拒絕，
  避免 `NaN` 流入 `Stoch`。
- `glue/component.mbt` 範疇3：新增 `VarFree::prior()` 並將私先驗與共同邊界逐格比對，
  原先 `VarFree` 的先驗偏移會悄悄通過 `overlap_residual`；範疇5 以 `k` 自身作第二態射
  避免僅測單位律，並要求方陣維度對齊共同邊界。
- `glue/glue.mbt`：`Glue::project` 的 `Array::foldi` 回呼引數次序與 `all_masks()`
  分組排序修正；`Glue::strict` 以 `max_err` 傳播 NaN，任何 NaN 或超容差殘差皆被拒絕。
- `glue/edsl.mbt`：`glue_of` 補上未知範疇／重複子集／arity 校驗；`combo_cats` 越界位元忽略。
- `cmd/main/main.mbt`：`T-glue-neg` 改用與 `glue_test.mbt` 互異的 FEP 先驗失配負見證，
  定理名稱同步修正；`cmd/main` 四個頂層輔助函式抽出以消除內嵌例外處理重複。

#### Removed / Changed（減債去重）

- `glue/glue.mbt` 移除可重算的冗餘快取欄位（`overlap_gap`、`native_gap`、
  `repro_gap`、`norm_gap`），`judge` 由執行層獨立重算並只核對預計算 `joint`；
  抽出 `fiber_strides`／`marginal_patch` 單一 stride 實作，`Glue` 預存 `strides`。
- 文件與圖表同步：`README.md` C4 容器圖新增 `markov/glue` 邊界與五範疇關係、
  ER 圖新增 `Component`／`Glue` 實體、DFD 新增黏合節點；`docs/edsl.md`、
  `docs/catalog.md` 與 `CHANGELOG.md` 同步修正描述與計數（133／213／493 不變）。

### 五範疇黏合：兩兩／三三／四四／五全 26 組（2026-12-30）

現行計數：測試四後端各 493、cmd 213（15 分區）、eDSL 133（含 26 種黏合）。

#### Added

- 新套件 `glue/`：以馬可夫範疇的共同隨機通道為基底，從五範疇原生物件
  （`Stoch`、`MonoOptic`、`VarFree`、`ZView`/`Gibbs`、`TypedOp`）經中立載荷
  `Envelope` 投影出 `(overlap, fiber)`，對 C(5,2)+C(5,3)+C(5,4)+C(5,5) = 26 個
  範疇子集建構 Čech 相容黏合聯合 `P(a,(b_c)) = μ(a)·∏ f_c(a,b_c)`。
- `glue_1_2`…`glue_1_2_3_4_5` 26 個具名入口、`gallery()`、`Glue::strict`、
  `run`、`patch`、`project`、`coherence_residual` 與 `Notation`／`Syntax`／`extend`；
  主張涵蓋交集一致、各範疇原生不變量、列隨機、逐補丁限制復原、預計算一致性。
- `ops/iface.mbt`：`TypedOp` ↔ `Envelope`（`Dense(inn, out)`）零拷貝往返，
  補齊五範疇的第五個端口 `In(Ops)`；`iface_roundtrip_residual`。
- `cmd/main` 新增 `T-glue-2/3/4/5`、`T-glue-coh`、`T-glue-neg`、`T-glue-env`（7 項）；
  `cmd/catalog` 新增「跨範疇黏合（`glue/`）」26 種語法表；`glue/glue_test.mbt` 6 條測試
  （含逐格獨立乘積公式、全部子覆蓋協調律、先驗／交集不一致負見證）。

#### Changed

- 2026-12-30 由官方 `latest` 重新下載工具鏈：`moon 0.1.20261218`、
  `moonc v1.0.0-rc3+59b6157b9`（與 2026-12 基線一致）；黏合層採用 MoonBit 1.0
  顯式 `pub impl`／`pub extend`、`#derive`、`guard ... else`、列表推導與標籤參數。
- 文件計數同步：`README.md`、`AGENTS.md`、`docs/edsl.md`（§3 新增跨範疇黏合決策表）、
  `docs/catalog.md`、`CHANGELOG.md`。


### 零成本分期：描述值建構時預計算（2026-12-24）

#### Changed

- **設計規則改寫**：`docs/edsl.md` §1 由「動態運算只能在執行期」改為三層分期——
  編譯時（`const`／字面表；以 `moonc` v1.0.0-rc3 實測，常數函式呼叫仍觸 E4142，
  無 comptime）、建構時（檢查、快照、一切可由建構參數導出的預計算，存入描述值）、
  執行時（查表與只依賴 `run` 參數的動態運算）；§2.2、§2.4、§3、§5 與
  `docs/notation.md`、`README.md` 同步。
- **全部 eDSL 建構時預計算**：107 種中 92 種建構時全預計算（`run` 只查表；含
  `BlockSparse` 的 BSR 轉換與 `Fuse` 的融和閉包）、2 種小規模建構時預計算
  （`cfactor`、`coglue`）；其餘例外（`run` 參數依賴 9 種、`blex`／`fb` 的 NaN
  可建構性、`db` 的動態緩衝、`logtab` 原已符合）見 `docs/edsl.md` §2.2。
  快照測試改以獨立重算比對預計算結果。計數不變：測試四後端各 487、cmd 206、
  eDSL 107。

### 因子化推論、NTF 數學修正、資料夾重整（2026-12-24）

現行計數：測試四後端各 487、cmd 206（14 分區）、eDSL 107。

#### Added

- `markov/potential.mbt`：`Potential`、`Interval`、`sum_product`（變數消去；超過寬度時回傳夾住
  真值的上下界）、連結樹與團覆蓋（T-ve-1..4）。
- `markov/farkas.mbt`：`farkas` 回傳可行解或無解憑證、`conflict_core` 最小衝突核（T-fk-1、2）。
- **最省修復**：`cheapest_repair` 求撤回代價最小、其餘即相容的集合，不枚舉衝突核（T-fk-3）；
  落點為 `rule_repair`（T-lg-4）、`repair_contexts`、`GraphSheaf::repair`。每一輪由碰集對偶
  `zdd_blocker` 與 `zdd_cheapest` 求解（T-zdd-10）。`Rules` 拒絕矛盾規則時同時列出最省修復。
- `cf_query`：觀測、介入、反事實共用一個函式，可加命題規則（T-cf-4..6）；`c_factor`（T-cc-8）；
  `blackwell` 完整判定與決策問題憑證（T-bl-5）。
- `markov/logic.mbt`：`Clause`、`compile`、`rule_conflict`、`wmc_posterior`（T-lg-1..3、T-zdd-5）；
  `zdd_marginals` 一次掃描得全部邊際（T-zdd-9）；`zdd_cube`。
- `sheaf/diffusion.mbt`：任意圖上的精度加權層擴散，含障礙憑證與最小衝突核（T4-dif-1..5）。
- `sheaf/vorobev.mbt`：`glue_marginals`、`bell_violation`、`conflict_contexts`（T4-vorobev-2..4）。
- `edsl_low/ldl.mbt`：稀疏 LDLᵀ 直接解（T-low-ldl-1、2）；`tcore_residual`（T-ntf-tcore-6）。
- eDSL：`Counter`、`Rules`、`Contexts`、`Diffuse`（103 → 107）。
- `SlaveSys` 的儲存先驗彈性 `prior`（γ ≥ 0）；T-ntf-tail-5。

#### Changed（不相容）

- **資料夾**：範疇1 移入 `markov/`，零拷貝、編碼、快取、稀疏、V128、tcore 等底層移入 `edsl_low/`；
  根目錄不再放程式碼。原 `@markov.ZView`、`Envelope`、`rewrite` 等改由 `@edsl_low` 提供。
- **快學慢存方向反轉**：f 直接追資料 a，s 只從 f 吸收（原為 s 追 a、f 追 s）。改用精確流，
  Lyapunov 界對任意步長成立。T-ntf-2ts、T-hctx-4 與 `Slave` 的測試隨定理改寫。
- **T-ntf-1**：對數懲罰的寬度改為 max(ε, √(2λ))，泛函強凸、解連續；湮滅門檻改為 a ≤ λ/w。
- **T-ntf-2、尾巴、截面黏合**：不再為零模態或尾巴指派方向，能量改記為各向同性變異數預算
  `NtfLayer::slack`。`svd_small` 只回傳非零模態的方向。T-ntf-sec-3、T-ntf-tail-3/4 的測試隨之重寫。
- 因果、c-factor、IPFP、超圖黏合、沃羅比約夫判定都改以因子表示：`ipfp`／`hypergraph_glue` 回傳
  `Gibbs`；`cf_query`／`backdoor_adjust` 收編號陣列並回傳 `Interval`；`ccomponent_masks`、
  `cc_factor_at` 改為 `ccomponent_sets`、`c_factor`；`partition_elimination` 不再收消去序。
- `blackwell` 不再有「超過窮舉上限而未定」；`certify_no_garbling` 改回傳憑證。
- ZDD：變數上限 16 → 4096；`zdd_count` 改為 `Int64`。
- `sum_product` 的 `width` 限 1..28，聯合範圍再大即中止（原本會耗盡記憶體）；`Potential::fix`
  只收 0／1；`c_factor_chain_residual` 遇到潛在節點即中止（該式只對全觀測模型有意義）。
- `GraphSheaf::conflict` 不再收絕對門檻 `tol`。
- 以遮罩回傳節點集的函式（`blanket`、`descendants`、`ancestors`、`junction_tree`、`max_cliques`）
  遇到編號 > 30 即中止；`Hypergraph` 限 31 個頂點；`bn_joint` 限 28 個節點。新增 `mask_of`。
- `random_kernel` 改用 SplitMix64，同一種子的數值全部改變（見 Fixed）。

#### Fixed

- NTF 的融合結果依賴座標系：同一張量換一組正交座標，結果可相差 16（測試實例）。
- 自由能譜在 λ_c = (a+ε)²/4 跳變，跳變前的駐點已不是全域極小。
- `Zdd` 補集在 n = 16 即中止；查表為線性搜尋。
- `random_kernel` 的列彼此線性相依，隨機測試實際上只測到低秩矩陣。
- T-zdd-5 名稱稱「加權計數 = 1」，測試卻只驗全 1 權重得 8；改以參數原子陳述並證明，
  與展開聯合、變數消去三方核對。
- T-ntf-8、T-ntf-lens-2 有恆真斷言，改為數值門檻。
- `backdoor_adjust`：某層從未出現 X = x 時原本略過該層，得到偏低的點值；現在回傳夾住真值的區間。
- c-component：潛在節點之間有邊時（u → w → A、u → B），原本漏掉混淆而錯分兩塊，分解式不成立。
- 節點編號 ≥ 32 時 `1 << v` 無聲繞回：40 個節點的圖上 `d_separate` 把相依判為分離、`blanket` 指向
  別的節點，33 個節點的 `bn_joint` 只得 2 格。`d_separate` 改以布林陣列計算，不限圖的大小。
- `max_sum` 逐張合併到 2²⁸ 格才檢查上限，JS 後端先耗盡記憶體，而拒絕測試只看是否中止，照樣通過；
  改為配置前檢查。其餘拒絕測試已逐條核對，都由預期的守衛中止。
- 31 個孤立頂點的 `partition_elimination` 溢位成負數。
- `farkas` 的判定隨資料單位改變（小尺度的不可行系統被判可行）；求解前先平衡尺度。
- `Potential::posterior` 在界只差捨入量級時可能得到 lo > hi 而中止。
- `GraphSheaf::conflict` 以絕對門檻判定：精度 1e-16 倍時漏報，大尺度的相容資料誤報。改以 Γ = 1
  的無量綱比例判定（T4-dif-5）；極限的步長同樣不再受精度的整體倍數影響。
- NTF：零矩陣的占位方向 e₁ 被當成已觀測，補全因此依賴座標，單列矩陣更會中止。σ = 0 的模態
  改為不佔補空間。
- 反事實查詢原本上限 6 個節點，其餘因果與黏合推論都要配置 2ⁿ 的聯合表；現在只受圖的寬度限制。

#### Removed

- 重複：`keep_marg`、`quot_compress`、`dense_matvec`、`matmul_naive`、第二份 `ZView`、
  層擴散與 eDSL 各自的 `gap`。
- 恆真或空殼：`zview_readslice_residual`、`naive_moves`、`linear_jacobi`。
- 被完整判定取代：`certify_inconsistent`（T-pf-5 併入 T4-vorobev-4）、布萊克威爾的窮舉搜尋與
  兩條充分條件證書。
- 重複實作：`blanket_wo`（與 `blanket` 相同）；弦圖兩份取袋迴圈；各處「編號 → 遮罩」併為
  `mask_of`；四份圖可達性迴圈併為 `reach`；CPD 列號、餘層與沃羅比約夫各自的索引函式併為
  `cell_of`；`Dag` 的無環檢查與 `topo_order`；NTF 三處投影式與最優步長。
- 補方向相關：`geo_trunc_bound`、`geo_orthogonality_residual`、`ntf_fuse_geo` 等。

#### Docs

- `docs/theory.md` **章節重編**為 §0–§47 順排，子項用英文字母：§30b → §31–§36，§30c → §37–§40
  （編碼併入 §46、範疇5 橋接併入 §30m），§30e → §41，§30f → §42–§44，§31 → §45。
  各輪的審核紀事移出正文（見本檔與 `docs/archive/`）。
- `docs/theory.md` §4、§8、§29、§32、§33、§37–§39、§41–§44 隨定理改寫。更正：馬可夫毯漏列子節點、
  T-ntf-6 的等號條件、二分法的誤差界。
- CI：push 到 `plan*` 分支也會觸發。
- `docs/catalog.md` 檔案地圖依資料夾重排；`docs/edsl.md` 決策表依新套件分組。

### 收斂為五範疇核心（2026-12-23）

當時計數：測試四後端各 400、cmd 191（14 分區）、eDSL 103（不變）。

#### Removed

- 套件 `lm/`、`world/`、`probe/`、`attn/`、`pipe/`，以及只服務 `lm/` 的 `ram_ledgers.py`；
  `cmd/main` 隨之移除 `T-layer-1`、`T-att-1`。
- **三空間特化 14 族 ×3，共 42 條**，連同各自的輔助函式、測試與定理報告條目：
  `T-bayes-5/6/7`、`T-bl-5/6/7`、`T-kp-6/7/8`、`T-pf-6/7/8`、`T2-co-3/4/5`、`T2-vb-3/4/5`、
  `T2-fb-4/5/6`、`T3-bf-3/4/5`、`T3-fp-3/4/5`、`T3-fig-2/3/4`、`T4-jt-5/6/7`、`T4-hg-5/6/7`、
  `T4-lap-2/3/4`、`T5-qc-5/6/7`。
- 因此不再有人使用的 `@markov.marg_project`、`@ops.partition_proj`、`partition_lift`、`partition_projector`。

#### Changed

- CI 矩陣以 Linux arm64（`ubuntu-24.04-arm`）取代 `macos-latest`：後者長時間排不到執行機。
  現為 Linux x64、Linux arm64、Windows。

### 殘差與報告可信度、去重（2026-12-23）

#### Added

- `@markov.max_err`：取兩個殘差的較大者，任一為 NaN 就回傳 NaN。
- 測試：線路改寫規則逐條、低秩壓縮遞迴、`select_g`／`select_value` 非首位最優與平手、
  無狀態與零觀測開放系統、零秩分解、殘差的 NaN 傳播。這些分支原本沒有測試走到。
- CI 與 `pre-commit`：CI 加跑 `moon run cmd/main` 與語法目錄比對；`pre-commit` 改用 `--deny-warn`。

#### Changed

- `cmd/main`、`cmd/catalog`：有任何定理或主張不成立時以非零狀態結束（原本只印 ✗ 仍回傳 0）。
- T-hctx-8 的檢查函式改由 `@fep` 提供。

#### Fixed

- **NaN 被當成通過**：多處殘差以 `if e > d { d = e }` 取大，NaN 會被略過
  （如 `dual_chain_residual` 對含 NaN 的核回報 0）；`誤差 > eps` 的判定對 NaN 為假，同樣放行。
  取大一律改用 `max_err`，判定一律改成 `!(誤差 <= eps)`。
- `fiber_class` 等列比對：含 NaN 的列不再與任何列視為同一纖維。
- 測試不再以 `Double ==` 比較計算結果（只有「下溢須沖成恰為 0」的兩處檢查保留）。

#### Removed

- 無人使用：`@ops.class_mass`、`@optics.repar_popt`。
- 重複實作：`@ops.cmap_max_diff`（改用 `stream_max_diff`）；`matmul` 改為委派 `compose`；
  `blackwell.mbt` 五處列比對合併為一個函式；`first_iso_residual` 的零秩特例（與一般式相同）。

#### Docs

- 活文件移除上述套件的說明、指令、計數與守則；`docs/theory.md` 刪去 §30d、§30e.8；
  根目錄的上下文機制提案改為不依賴這些套件的寫法。`docs/archive/` 與已發布版本段屬歷史，不改。
- 計數只留在 `README.md`「現況」與 `docs/catalog.md`；其他地方改為連結。
- 更正：定理報告與測試的 id 並非一一對應；容差是分級制而非單一 eps；
  `G(a)` 不含偏好，`select_g` 因此不看偏好（`docs/theory.md` §28）。

### eDSL v2（2026-12-23）

103 種語法全部改寫：每種語法是不可變的描述值，建構時驗證不變量，`run` 才計算。
設計規格見 `docs/edsl.md`。

#### Added

- 底座：`Notation`、`Syntax`（`sign`／`judge`）、`Verdict`、`Sheet` 模板、`audit`；
  精化型別 `Stoch`、`Law`、`Vars`、`FreeEnergy`；各範疇 `gallery()`。
- `cmd/catalog`：走訪五個 `gallery()`，逐一裁決並印成 `docs/catalog.md` §1。
- `Circuit` 運算子 `*`（合成）與 `&`（張量）；`circuit_infer`；
  `Partition::of_labels`；`equiv_classes`、`class_count`；`cg_certificate_gap`。

#### Changed（不相容）

- 根套件的 `dagger(f, mu)` 等函式與其餘範疇的 `e_*` 函式改為描述值型別，
  例：`dagger(f, mu)` → `Dagger(Stoch(f), prior=Law(mu)).run()`。
- `mk_*` 建構函式改為同名建構子，例：`mk_flat` → `Kernel::flat`、`mk_op` → `TypedOp(...)`。
- 多數 `pub(all) struct` 收成 `pub struct`：套件外可讀、不可偽造。
- 接口：`Envelope` 的 `tag`／`marks` 改為 `Port`／`Layout`。
- `infer`／`shape` 拒絕 n < 1；`PCParams` 檢查變異數；`SlaveSys` 要求 fast ≥ slow ≥ 0、dt > 0；
  `Partition` 的類數由資料推得。

#### Fixed

- **`cech_delta0`／`cech_delta1`**：交集含兩點以上時，舊版把多個點加總成同一行，H⁰、H¹ 皆算錯；
  現在每個交點各立一行。後果：函式層的 H¹ 恆為 0，不能當衝突證書（兩份 Proposal 已加勘誤）。

#### Removed

- `edsl*_export`、`eng_*`、`ll_*`、`dsl_*`／`core_*` 轉發、`ops/lowlevel.mbt`、根 `iface.mbt`。
- 純轉發：`dist_max_diff`、`kernel_max_diff`、`sds_exact_stationary`、`ntf_sched_block`、
  `ntf_free_optimal_eta`、`ntf_lens_put_free`、`op_adjoint`
  （改用 `TypedOp::adjoint`）、`TypedOp::compose`／`tensor`（改用 `op_compose`／`op_tensor`）、
  `@optics.n_classes`（改用 `@markov.class_count`）。
- 無人使用：`recall`。
- 重複實作：union-find、邊緣投影、類別計數各留一份。

#### Docs

- `moon.mod` 的 `readme` 改指現存的 `README.md`（原指向不存在的檔案）。
- 新增 `docs/edsl.md`；重寫 `docs/notation.md`（舊版多處記載不存在的函式，合成的引數順序也寫反）；
  `AGENTS.md` 的技術約束與測試輔助改為與現況一致；README 架構圖更新。

### Added

- **範疇5 結構重構、深層審計除錯、衍生演算法與跨範疇橋接**（`ops/` + `cmd/main`；cmd **228→242**、測試 **504/500→522/518**）：
  - **現代 MoonBit `v1.0.0-rc3` 語法開發**：工具鏈升級至 `moon 0.1.20261218` / `moonc v1.0.0-rc3+59b6157b9`，
    於 `ops/` 全面採用 `pub(open) trait OperadMorphism` ＋ 泛型 `operad_shape[M : OperadMorphism]` / `impl ... with fn`、`#derive(Eq, Debug)`、
    `guard ... else`、列表推導 `[for ... => ...]` 與結構點方法語法。
  - **新實作數學結構與衍生演算法**：
    - `Circuit` 有跡操作元 AST（`CWire`/`CBox`/`CSeq`/`CPar`/`CSwap`/`CTrace`）、不動點代數優化器
      `circuit_optimize`、第一同構低秩瓶頸壓縮 `circuit_compress_rank` 與 `@markov.Expr` 編譯器 `circuit_from_markov_expr`；
    - Elgot/Conway 線性矩陣回饋跡 `feedback_trace` / `feedback_iter` 與一般線性反自然性 `trace_dinaturality_op`；
    - `Poly` Dirichlet 張量 `poly_tensor`、真正依賴透鏡態射 `PolyLens`（Yoneda `poly_lens_apply`）與 `@optics.DynLens` 編譯；
    - `OpenSys` 並聯 `opensys_parallel`、閉迴路 `opensys_feedback`、Kalman 對偶 `opensys_dual`、一般可逆共軛 `opensys_conjugate`、
      以及基於 `@markov.orth_factor(O)` 與 Kalman 對偶雙趟正交投影的**完整 Kalman 極小實現 `opensys_minimize`**（同時消除不可觀測與不可控狀態、零行為損失降維）；
    - 一般光滑切叢 `TangentMap`（含自適應早停 `expm`）與連續時間馬可夫生成元流 `markov_generator_flow`；
    - `Partition` 算子代數（`partition_proj`/`partition_lift`/`partition_projector`）與嚴格保證 `coarsening_residual ≤ tol` 的隨機馬可夫鏈分割細化演算法 `lumpability_refine`；
    - `DynOrg` 等距嵌入算子 `org_embedding_op` 與 `Perf5` 分塊算子複合 `op_compose_tiled`。
  - **三空間特化、Cat 1–4 ↔ Cat 5 橋接定理（+14 條）與永久回歸套件（`REG-1`..`REG-9`）**：
    `T5-typed-4a/4b/4c`、`T5-trace-5a/5b/5c`、`T5-odsys-4a/4b/4c`、`T5-circuit-34`、`T5-br-1/2/3/4`
    （新增 `ops/regression_test.mbt` 與 `ops/bridge_and_algo_test.mbt`）。

### Fixed

- **`coarsen.mbt::coarsening_residual` 數學缺陷修正（`REG-1`）**：由錯誤的 L∞ 元素最大差改為緊確列 L¹ 算子缺陷
  `r₁(K, π) = max_x Σ_{c'} |m(x, c') − Ḡ(π(x), c')|`，使 T5-qc-2 對任意 Dirac 分佈 `δ_x` 嚴格且緊確成立，
  並使 T5-qc-4 次加性對任意核對無例外成立。
- **`coarsen.mbt::lumpability_refine` `tol > 0` 後置條件違規修正（`REG-6`）**：修正舊貪婪代表元半徑 `tol` 導致類直徑可達 `2·tol` 並提前退出之缺陷，
  改採半徑 `tol / 2` 分群加上最大偏離狀態剝離後備，嚴格保證收斂後 `coarsening_residual(k, out) ≤ tol + 1e-12`。
- **`odsys.mbt::opensys_minimize` 升級為完整 Kalman 極小實現（`REG-7`）**：消除單次可觀測投影漏留不可控狀態與冗餘 `rank_k` 重複分解問題，
  透過單趟 `opensys_reduce_observable` ＋ Kalman 對偶第二趟同時消除不可觀測與不可控狀態。
- **`circuit.mbt::circuit_optimize` / `circuit_compress_rank` 型別安全與 `circuit_flops` 修正（`REG-8` / `REG-9`）**：
  入口強制執行 `circuit_shape` 校驗以拒絕形狀不合之 `Circuit`，並將 `CPar` 估算修正為最優 Kronecker 分階收縮 `min(fi·fg + go·ff, gi·ff + fo·fg)`（移除死運算項）。
- **`behavior.mbt::behavior_sheaf_glue_residual` 多通道修正**：由僅檢查通道 `0` 升級為對全部輸出通道 `0..<s.no` 驗證時間區間層相容與唯一黏合。
- **`colgen.mbt::cg_orth_price_residual` 恆真缺陷修正（`REG-5`）**：廢除對單位矩陣 `I_m` 做 Gram–Schmidt 之恆真邏輯，
  改以範疇1 `@markov.orth_factor(A_Bᵀ)` 對 LP 真實最優基底矩陣 `A_B` 建立正交規範標架並驗證正交性與定價等值，
  同時拒絕秩虧退化 LP；補強 `cg_structure_witness` 對偶可行與強對偶檢查、`cg_primal_residual` 嚴格 NaN 傳播及 `cg_solve` Bland 抗循環規則。
- **`traced.mbt::trace_vanishing_residual` 假複合修正（`REG-4`）**：移除清零 `r % x != c % x` 之捷徑，改為兩次真正 `partial_trace` 複合。
- **`dyncat.mbt::intertwiner_*_residual` 改為連續定量矩陣範數殘差（`REG-2`）** `‖S·A − B·S‖`（修正舊版 0/1 離散跳變）。
- **`perf5.mbt::matmul_tiled` 尾塊修正（`REG-3`）**：支援任意 `bs ≥ 1`（含 `n % bs != 0`）；`pim_partial_sums` 優化為 O(n) 單趟。
- **`behavior.mbt` / `iface.mbt` / `bisim.mbt` / `dynorg.mbt`**：顯式非奇異與邊界／單射守衛，消除浮點 `== 0.0` 與 `1/0 = Inf` 隱患；
  修正 `edsl5.mbt` 與 `perf5_test.mbt` 過期「18 種」敘述並補驗 `e_ntf_sched`。

### Changed

- **範疇5 全面去重、技術債清償並銜接範疇1–4**：
  - `prim.mbt` 集中 NaN 傳播極大原語 `max_err` 消除 12 處重複條件式；
  - `iface.mbt::gen_conjugacy_equivariant` 改為 `O(n²)` 直接對角相似變換（免除假 `OpenSys` ＋ `O(n³)` 矩陣求逆）；
  - `tangent.mbt::expm` 增設 NaN 安全自適應 Taylor 早停；`bisim.mbt::bisim_lumpability_bridge_residual` 預建 `O(n)` 代表元索引消除 `O(k²·n)` 掃描；
  - `coarsen.mbt::homomorphism_residual` 抽取內部 `coarsening_residual_with` 避免重複算兩次 `coarsen_kernel`；
  - `dyncat.mbt::intertwiner_sync_bridge_residual` 重用 `org_embedding_op(h, n).adjoint()`；`dyncat.mbt::interchange_law_residual` 委派 `typed.interchange_residual`；
  - `typed.mbt`（`id`/`compose`/`tensor`/`swap`/`adjoint`/`max_diff`）、`opalg.mbt`（`is_markov_op`）、
    `sds.mbt`（`kernel_mul`、`kernel_pow` O(log k) 快速冪）、`prim.mbt`（`dist_step`）、`colgen.mbt`（`cg_enum` 秩檢查）
    全面委派 `@markov`；`perf5.mbt::matmul_naive` 委派 `prim.mat_mul_flat`。
  - `.github/workflows/stable_check.yml` 納入 `plan2` 分支推送觸發三平台 CI。
- **範疇5 算法內部品質重構**（`ops/`，語意不變、全測試保持綠）：
  - 共用計算原語集中：`mat_mul_flat`（原匿於 traced）、`dist_step/dist_iterate/
    dist_max_diff`（原匿於 sds）移入新檔 `ops/prim.mbt`，供 behavior／dyncat／
    tangent／sds 共用；跨檔隱藏 helper 之結構缺陷修正。
  - `stationary_residual`（sds）改為**委託 `@fep.stationary_residual`**（pushforward
    同式），消除與 `fep/ness` 的跨範疇重複數學。
  - 命名統一：`opsys_*` → `opensys_*`（與 `OpenSys`／`mk_opensys` 一致）。
  - 清除範疇5 死碼 27 項（`ops/iface` 零引用封裝 23、`ll_rewrite`、`quad_sin`
    及其唯一下游 `math_sin`），全倉 grep 親驗零引用。

### Added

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
