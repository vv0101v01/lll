# 目錄（catalog）— eDSL · 檔案 · 定理 · 測試

> 本檔是**深度目錄**：給需要查表的讀者。入門從 [README.md](../README.md) 開始；
> 數學正文見 [theory.md](theory.md)；記號約定見 [notation.md](notation.md)。
> 計數基準（2026-12-23）：eDSL **103** 種、cmd 定理 **242** 項、測試 **522** 條
> （wasm/native；wasm-gc/js 518）。

## 一、eDSL 語法目錄（103 種）

## 24 種 eDSL 語法（`edsl.mbt`，檔頭有語法→模組→定理對照表）

| # | 語法 | 模組 | 定理 |
|---|------|------|------|
| 1 | `dagger` 貝氏反演 | bayes | T-bayes-1..4 |
| 2 | `dis` 條件化/解體 | conditional | T-dis-1..3 |
| 3 | `ae` 幾乎處等 | ae | T-ae-1..3 |
| 4 | `glue` CI 點黏合 | presheaf | T-pf-3 |
| 5 | `query` d-分離查詢 | blanket | T-ca-1..3 |
| 6 | `order` 布萊克威爾序 | blackwell | T-bl-1..4 |
| 7 | `indep` 柯爾莫哥洛夫乘積 | kproduct | T-kp-1..5 |
| 8 | `lift` 參數提升（強制子） | param | T-par-1..4 |
| 9 | `fiberwise` 狀態索引纖維合成 | indexed | T-idx-1 |
| 10 | `lens` 貝氏透鏡 | indexed | T-lens-1..3 |
| 11 | `evolve` 行為函式（餘代數） | coalgebra | T-co-1..3 |
| 12 | `det` 確定性核 | det | T-det-1..3 |
| 13 | `rewrite` **圖重寫**（底層） | rewrite | T-rw-1/2/4 |
| 14 | `view` **zero-copy 視圖**（底層） | zerocopy | T-zc-1..3 |
| 15 | `reblanket` 馬可夫毯動態重劃分 | blanket | T-ca-4..6 |
| 16 | `migrate` 零成本結構遷移態射 | zerocopy | T-zc-4 |
| 17 | `twin` 干預截斷×反事實孿生圖 | causal | T-cf-1..4 |
| 18 | `reinterpret` **zero-copy 視圖重讀**（底層） | zerocopy | T-zc-4 |
| 19 | `zshare` **zero-copy 共享捆綁見證**（底層） | iface | T-zc-5 |
| 20 | `zdd` 零抑制二元決策圖（ZDD） | zdd | T-zdd-1..8 |
| 21 | `cfactor` c-component 分解 | ccfactor | T-cc-1..7 |
| 22 | `e_ntf_fill` 自由能奇異值補全＋融合 | ntf | T-ntf-1..5 |
| 23 | `e_ntf_project` 正交投影儲存（自由能→神經張量） | ntf | T-ntf-3..4 |
| 24 | `e_ntf_pack` **Tile 分塊＋V128 打包**（底層） | ntf | T-ntf-9 |
| 25 | `e_ntf_tail` 幾何尾巴 σ̂=cσ_rρ^j＋ρ 二分守恆＋下溢截斷 | ntf_tail | T-ntf-tail-1..4 |
| 26 | `e_ntf_tcore` **雙緩衝不物化 V128 FMA**（底層） | ntf_tcore | T-ntf-tcore-1..4 |

## 範疇2 · 18 種 eDSL 語法（`optics/edsl2.mbt`，檔頭有對照表）

| # | 語法 | 模組 | 定理 | | # | 語法 | 模組 | 定理 |
|---|------|------|------|-|---|------|------|------|
| 1 | `e_action` 等變檢驗 | action | T2-ac-1..2 | | 10 | `e_blex` 精確貝氏透鏡 | blex | T2-ex-1..2 |
| 2 | `e_pdouble` 重參數化封閉 | pdouble | T2-pd-1..3 | | 11 | `e_bvar` ELBO 恆等式 | bvar | T2-vb-1..2 |
| 3 | `e_repar2` 重參數化 2-態射 | pdouble | T2-pd-2 | | 12 | `e_popt` 參數化光學三律 | popt | T2-po-1..2 |
| 4 | `e_optic` 光學合成封閉 | optic | T2-op-1..3 | | 13 | `e_fb` 散度反饋橋恆等式 | fb | T2-fb-1..3 |
| 5 | `e_coend` 餘端 π₀ | coend | T2-co-1..2 | | 14 | `e_dyn` 動態軌跡不變量 | dynamic | T2-dy-1..4 |
| 6 | `e_residual` 上下文記憶 | residual | T2-rs-1..2 | | 15 | `e_cl` Cache Line 命中率（底層） | perf | T2-pf-1 |
| 7 | `e_tambara` 坦巴拉自然性 | tambara | T2-tm-1..2 | | 16 | `e_dma` DMA 分段預取（底層） | perf | T2-pf-2 |
| 8 | `e_six` 纖維族律 | six | T2-sx-1..2 | | 17 | `e_db` 雙緩衝 zero-copy（底層） | perf | T2-pf-3 |
| 9 | `e_groth` 格羅滕迪克總空間 | groth | T2-gr-1..3 | | 18 | `e_ntf_lens` 融合層透鏡（put∘get 律） | ntf_lens | T-ntf-lens-1..2 |

## 範疇3 · 17 種 eDSL 語法（`fep/edsl3.mbt`，檔頭有對照表）

馬可夫範疇公理基底同範疇1/2（局部可執行公理套件，不公設 copy 自然性）。

| # | 語法 | 模組 | 定理 |
|---|------|------|------|
| 1 | `e_vfe` 變分自由能（下界） | vfe | T3-vfe-1..2 |
| 2 | `e_surprise` 驚奇度／自資訊 | surprise | T3-sur-1 |
| 3 | `e_complex` 複雜度 KL(q‖μ) | vfe | T3-vfe-2 |
| 4 | `e_gfe` 預期自由能 G(a) | policy | T3-ef-1 |
| 5 | `e_value` 認知價值（資訊增益） | policy | T3-val-1 |
| 6 | `e_precision` 精度加權誤差 eᵀΓe | precision | T3-prec-1..2 |
| 7 | `e_fisher` 自然梯度 F⁻¹g | fisher | T3-fig-1 |
| 8 | `e_ness` 熵產生率 EPR | ness | T3-ness-1 |
| 9 | `e_fp` Fokker–Planck 平穩殘差 | fp | T3-fp-1..2 |
| 10 | `e_gencoord` 廣義運動座標重構 | motion | T3-gm-1 |
| 11 | `e_sync` 同步映射（置換共軛） | sync | T3-sync-1 |
| 12 | `e_pc` 預測編碼收斂 | pc | T3-pc-1 |
| 13 | `e_bethe` 貝特/菊池自由能 | bethe | T3-bf-1..2 |
| 14 | `e_scratch` 就地預分配循環（底層） | perf | T3-pf-1 |
| 15 | `e_logtab` 對數查表（底層） | perf | T3-pf-2 |
| 16 | `e_sypack` 對稱半存儲 matvec（底層） | perf | T3-pf-3 |
| 17 | `e_ntf_free` 融合層對偶空間自由能步 | ntf_free | T-ntf-free-1..3 |
| 18 | `e_ntf_slave` 快慢奴役兩時間尺度學習 | ntf_slave | T-ntf-2ts-1..5 |

## 範疇4 · 22 種 eDSL 語法（`sheaf/edsl4.mbt`，檔頭有對照表）

馬可夫範疇公理基底同範疇1–3（局部可執行公理套件，不公設 copy 自然性）。

| # | 語法 | 模組 | 定理 |
|---|------|------|------|
| 1 | `e_restrict` 預層限制 | site | T4-res-1 |
| 2 | `e_site` 景 J 公理（J1∧J2∧J3） | site | T4-site-1 |
| 3 | `e_descent` 層條件/下降黏合 | descent | T4-descent-1a/1b |
| 4 | `e_germ` 截面莖與芽 | stalk | T4-germ-1a/1b |
| 5 | `e_sheafify` 層化函子 F⁺ | sheafify | T4-sheaf-1a/1b |
| 6 | `e_pullback` 拉回自然性 | geom | T4-geo-pull-1 |
| 7 | `e_pushforward` 前推餘單位 | geom | T4-geo-push-1 |
| 8 | `e_cellular` 胞腔層 δ¹δ⁰=0 | cellular | T4-cell-1 |
| 9 | `e_laplacian` 層拉普拉斯 PSD | laplacian | T4-lap-1 |
| 10 | `e_cech` 切赫上同調 H⁰/H¹ | cech | T4-cech-1/2 |
| 11 | `e_vorobev` 沃羅比約夫語境性 | vorobev | T4-vorobev-1a/1b |
| 12 | `e_ci` 條件獨立黏合（IPFP） | ci | T4-ci-1 |
| 13 | `e_maxent` 最大熵提升 | ci | T4-maxent-1 |
| 14 | `e_behaviour` 時間區間行為層 | behaviour | T4-behav-1 |
| 15 | `e_bsr` BSR 分塊壓縮（底層） | perf4 | T4-pf-1 |
| 16 | `e_dirty` 髒標記影響域擴散（底層） | perf4 | T4-pf-2 |
| 17 | `e_zview` zero-copy 視圖（底層） | perf4 | T4-pf-3 |
| 18 | `e_chord` 弦圖轉化（MCS 三角化） | chordal | T4-ch-1..2 |
| 19 | `e_jtree` 樹分解／團樹 | junction | T4-jt-1..4 |
| 20 | `e_hyper` 超圖轉化（α-非循環） | hypergraph | T4-hg-1..4 |
| 21 | `e_coglue` 超圖餘層黏合 | cosheaf | T4-coh-1..3 |
| 22 | `e_ntf_section` 部分張量截面黏合（限制—黏合律） | ntf_section | T-ntf-sec-1..3 |

## 範疇5 · 19 種 eDSL 語法（`ops/edsl5.mbt`，檔頭有對照表）

14 種高階（11 類結構 eDSL + `e_poly` 多項式函子 + `e_coarsen` 有界損失商圖壓縮
+ `e_colgen` 列生成）+ 5 種底層優化語法（新增 `e_ntf_sched`：融合投影之 Tile 分塊
＋V128 f64x2 FMA 硬體加速，T-ntf-sch-1..3）：

| 底層 | 語意 | 殘差定理 |
|------|------|----------|
| `e_sram` | 熱點 SRAM 暫存器駐留 | 存取省 `>0`、方案不劣於朴素、全駐留零 DRAM |
| `e_fuse` | 相鄰算子融合（少一輪中間寫） | 融合前後語意相等、寫流量省 n |
| `e_tile` | 分塊矩陣乘（快取局部性） | 分塊 = 朴素乘、搬運 O(n³/√c) |
| `e_pim` | 存算一體部分和 | PIM 部分和 = 全和、搬運 k < n |
| `e_ntf_sched` | 融合投影排程（Tile + V128 FMA） | 分塊＋V128 = naive、lane 覆蓋 ≤ 1、工作集 = min(bs, rows) |

12 種高階對應 11 個數學結構域：有型操作元（`e_typed`）、線路圖（`e_circuit`）、
操作元代數（`e_opalg`）、跡么半範疇（`e_trace`）、多項式函子（`e_poly`）、
動態組織（`e_dynorg`）、開放動力系統（`e_odsys`）、切叢流（`e_flow`）、
動力系統雙範疇（`e_dyncat`）、互模擬（`e_bisim`）、隨機動力系統（`e_sds`）、
行為函子（`e_behav`）、有界損失商圖壓縮（`e_coarsen`）、列生成（`e_colgen`）；
`edsl5_export() == 19` 為總數見證。


## 二、檔案地圖

## 檔案地圖

| 檔案 | 內容 |
|------|------|
| `markov.mbt` | 公理層：Kernel/Dist、張量/交換/重括號、copy/discard、全套 `law_*`、`preserves_copy` |
| `det.mbt` | 確定性態射：封閉性、特徵定理（保 copy ⟺ 確定） |
| `conditional.mbt` / `bayes.mbt` / `ae.mbt` | 解體重建與後驗、貝氏恆等式與匕首、a.e. 相等 |
| `kproduct.mbt` | 乘積/邊緣/KL/互信息/條件互信息（緊密 rank 打包）＋三空間特化 |
| `encoding.mbt` | 編碼系統：編碼標籤、多維步長 Strided、CSR 競技場 Arena、雙生序列節點序 TwinSeq、零拷貝編碼重讀 |
| `zdd.mbt` | 零抑制二元決策圖：正準形式、計數/加權計數、union/inter/diff、正交/對偶/商三空間特化 |
| `ccfactor.mbt` | c-component 分解：Tian–Pearl c-factorization、分量分割、三空間特化 |
| `ops/colgen.mbt` | 列生成：revised simplex + 定價 + 對偶憑證 + 正交/對偶/商特化 + 機率極射線 |
| `blackwell.mbt` | 布萊克威爾序：garbling 搜尋（push/const/det）+ 證偽證書（R-pin/R-rows）＋三空間特化 |
| `param.mbt` | 參數族 Family、Kleisli 單位律、強制子、共享參數定理 |
| `indexed.mbt` | 狀態索引範疇（FiberMap 函子性）與貝氏透鏡三律 |
| `coalgebra.mbt` | 隨機餘代數：行為=路徑和、冪迭代平穩、多項式動力系統與熵率 |
| `presheaf.mbt` | 邊緣預層：限制、CI 點黏合、不相容證書＋三空間特化 |
| `blanket.mbt` | 因果馬可夫毯、d-分離（Bayes-ball）、BN 聯合 |
| `standard.mbt` | FinStoch 公理總檢、線路圖求值（確定封閉） |
| `rewrite.mbt` / `zerocopy.mbt` / `edsl.mbt` | 圖重寫優化、zero-copy 緩衝與結構遷移（zcast/zslide/zwire）、26 語法薄包裝 |
| `linalg.mbt` | 第一同構定理（RREF 分解）與三特化：正交（Gram–Schmidt）、對偶（伴隨）、商（quot_compress） |
| `optics/ntf.mbt` | **神經張量融合層**（修訂二版由範疇1 搬至範疇2）：自由能譜駐點／奇異值自動補全／正交投影儲存／容量、TT bond 選擇、三演算法（A1 正交、A2 對偶、A3 商）、V128 f64x2 FMA 底層（T-ntf-1..10） |
| `optics/ntf_lens.mbt` | 融合層之雙向光學：get（讀出座標）／put（自由能收縮寫回）＋ put-get 律（T-ntf-lens-1..2） |
| `fep/ntf_free.mbt` | 融合層對偶空間自由能步：E = K−T、PE = P·E、最優步長（T-ntf-free-1..3，委派範疇2 `optics`） |
| `sheaf/ntf_section.mbt` | 部分張量截面黏合：遮罩截面、層座標限制、容量單調（T-ntf-sec-1..3） |
| `ops/ntf_sched.mbt` | 融合投影排程與硬體加速：Tile 分塊 + V128 FMA、lane 覆蓋、工作集（T-ntf-sch-1..3） |
| `ntf_tail.mbt` | **幾何尾巴**：`GeoTail`、`geo_energy`/`geo_rho_closed`/`geo_rho_bisect`（守恆二分）、下溢截斷 `geo_tail_len`/`geo_tail_values`、幾何餘項界 `geo_trunc_bound`、`ntf_fuse_geo`、`geo_orthogonality_residual`（T-ntf-tail-1..4） |
| `ntf_tcore.mbt` | **tcore 打包·雙緩衝·不物化**：`TCore` 佈局 `[σ][u][q]`、`tcore_pack`/`tcore_active`/`tcore_swap`/`tcore_stage_sigma`、`dot_range_v128`（FMA 單一真實來源）、`tcore_quad`/`tcore_energy`、搬運流量比、`tcore_flush_underflow`（T-ntf-tcore-1..4） |
| `ntf_slave.mbt` | **快慢奴役**：`SlaveSys`、`slave_step`/`slave_run`（快 f 追 s、慢 s 追 a、序參數 i<r）、Lyapunov 違反量、絕熱界、吸引流形殘差、`slave_from_layer`（T-ntf-2ts-1..5） |
| `lm/pause.mbt` | 預訓練暫停閘（單一開關）：`pretrain_paused`／理由／替代入口（T-lm-pause-1..2） |
| `causal.mbt` | 干預截斷（圖手術/CPD 衰減）與反事實孿生圖（共享外生逆 CDF、do 查詢） |
| `optics/action.mbt` / `pdouble.mbt` / `optic.mbt` | 範疇2：作用範疇、參數化雙範疇、雙向光學合成 |
| `optics/coend.mbt` / `residual.mbt` / `tambara.mbt` / `six.mbt` | 餘端與雙自然性、上下文記憶、坦巴拉模組、纖維光學族 |
| `optics/groth.mbt` / `blex.mbt` / `bvar.mbt` / `popt.mbt` | 格羅滕迪克構造、精確/變分貝氏透鏡、參數化光學 |
| `optics/fb.mbt` / `dynamic.mbt` / `perf.mbt` | 散度反饋、動態透鏡、Cache/DMA/雙緩衝三件套 |
| `optics/edsl2.mbt` / `ntf_lens.mbt` | 範疇2 eDSL 18 語法薄包裝（檔頭對照表） |
| `fep/vfe.mbt` / `surprise.mbt` / `precision.mbt` | 自由能下界、驚奇度、精度加權誤差 |
| `fep/policy.mbt` / `fisher.mbt` | 預期自由能與價值、費雪自然梯度 |
| `fep/ness.mbt` / `fp.mbt` / `motion.mbt` | 非平衡穩態、Fokker–Planck/亥姆霍茲、廣義運動座標 |
| `fep/sync.mbt` / `pc.mbt` / `bethe.mbt` | 同步映射、預測編碼、貝特/菊池自由能 |
| `fep/perf.mbt` / `edsl3.mbt` / `ntf_free.mbt` / `ntf_slave.mbt` | scratch/查表/半存儲三底層 + 18 語法薄包裝 |
| `sheaf/order.mbt` / `section.mbt` / `site.mbt` | 偏序態射、函式層截面、景（J1/J2/J3 公理） |
| `sheaf/descent.mbt` / `stalk.mbt` / `sheafify.mbt` | 下降黏合、莖與芽、層化函子 |
| `sheaf/geom.mbt` / `cellular.mbt` / `laplacian.mbt` | 拉回/前推、胞腔層與上邊界、層拉普拉斯 |
| `sheaf/cech.mbt` / `vorobev.mbt` / `ci.mbt` / `behaviour.mbt` | 切赫上同調、沃羅比約夫、IPFP/最大熵、行為層 |
| `sheaf/chordal.mbt` / `junction.mbt` / `hypergraph.mbt` / `cosheaf.mbt` | 弦圖（MCS/PEO/三角化/極大團）、團樹與變數消去、超圖（primal/對偶/α-非循環）、超圖餘層黏合 |
| `sheaf/perf4.mbt` / `edsl4.mbt` / `ntf_section.mbt` | BSR/髒擴散/視圖三底層 + 22 語法薄包裝 |
| `ops/typed.mbt` / `circuit.mbt` / `opalg.mbt` / `traced.mbt` | 有型操作元與對稱、線路圖、操作元代數、跡么半範疇 |
| `ops/poly.mbt` / `dynorg.mbt` / `odsys.mbt` | 多項式函子、動態組織、開放動力系統（介面餘代數） |
| `ops/tangent.mbt` / `dyncat.mbt` / `bisim.mbt` | 切叢與廣義座標流、動力系統雙範疇、互模擬與半共軛 |
| `ops/sds.mbt` / `behavior.mbt` | 隨機動力系統（CK/遍歷）、行為函子 |
| `ops/coarsen.mbt` | 有界損失商圖壓縮（粗粒化缺陷、同態精確、函子性界）＋三空間特化 |
| `ops/perf5.mbt` / `edsl5.mbt` / `ntf_sched.mbt` | SRAM/融合/Tile/PIM/V128 排程五底層 + 19 語法薄包裝 |
| `cmd/main/main.mbt` | **定理報告**（242 項，與測試 ID 一一對應） |
| `iface.mbt` + `optics|fep|sheaf|ops/…/iface.mbt` | 五範疇接口：握手/黏合（`iface_glue`↔`iface_release`）+ eDSL 高階轉發 + 產生器 + 主序乘積編碼 |
| `ops/lowlevel.mbt` | 底層五引擎整合（重寫/零拷貝/稀疏增量/數值加速/快取PIM/V128）+ `ll_*`×18 歸一 |
| `pipe/pipeline.mbt` | 雙向管線：push/pull/circulate/roundtrip、external_in/out、mesh_handshake |
| `lm/norm.mbt` | ①文字正規化器＋②預分詞（詞/標點/空白三類 piece） |
| `lm/bpe.mbt` | ③BPE＋字元：詞表、合併規則/分數表、分詞器 |
| `lm/embed.mbt` | ④詞嵌入：Arena 上的 V×d 視圖（Kernel 1×d / ZView） |
| `lm/head.mbt` | ⑤輸出投影：計數似然＋嶺迴歸投影＋`e_logtab` 對數機率 |
| `lm/head2.mbt` | ⑤′投影頭（第四輪）：截斷嶺迴歸＋自然梯度校準（sypack×CG） |
| `lm/state.mbt` | ⑦多詞上下文狀態：leaky 雙層×OpenSys 串聯×BSR 稀疏（StateDyn） |
| `lm/decode.mbt` | ⑥解碼器：`e_gfe` 動作選擇＋Kernel 採樣＋一致性自檢 |
| `lm/pretrain.mbt` | 預訓練管線：PPMI 嵌入→k-means 狀態→gate→head→NLL 評估 |
| `lm/sample_text.mbt` | 測試用確定性文字生成器（30 句） |
| `lm/demo/main.mbt` | LM 示範程式（`@@HEADER/@@PRETRAIN/@@VAL/@@SAMPLE/@@GEN`） |
| `lm/README.md` | LM 層設計文件（六模組、自檢不變量、失敗與權衡） |
| `world/` | 模型世界×四機制（第二輪任務）：`world.mbt` 生成環境、`model.mbt` θ/毯/反事實、`efe.mbt` EFE/列生成、`audit.mbt` 審計、`main.mbt` 460-tick 主迴圈 |
| `probe/` | 診斷工具：重現 world RNG 流各階段統計量 |
| `docs/theory.md` | 數學結構、定理清單與編碼約定 |


## 三、定理目錄（`cmd/main` 242 項）

定理報告以 `moon run cmd/main` 執行，逐條輸出 PASS/FAIL，末行
`合計：242 項定理，通過 242，失敗 0`。結構＝**15 個分隔節**（`id: "——"`）
＋242 個非分隔唯 id；test 與 Thm 同 id 對應（同一定理、獨立實例）。

### 3.1 分區與 id 域

| 分區 | id 域 | 主題 |
|---|---|---|
| 公理層 | A1–A5 | 範疇公理局部可執行套件 |
| 範疇1 | T-det、T-cond、T-bayes、T-ae、T-kp、T-bl、T-param、T-idx、T-coalg、T-pf、T-blanket、T-std、T-rw、T-zc、T-dsl、T-lin、T-zdd、T-cf、T-cg、T-lm-*、T-hctx-*、T-lkri-* | 公理基底、資訊論、預層、編碼、ZDD/列生成、lm |
| 範疇2 | T2-*（action/optic/coend/residual/tambara/six/groth/blex/bvar/popt/fb/dynamic/perf、ntf） | 光學與貝氏透鏡 |
| 範疇3 | T3-*（fp、bf、fisher=fig、sync、ness…） | 自由能原理與主動推論 |
| 範疇4 | T4-*（cell、jt、hg、lap、chord…） | 層論與黏合原理 |
| 範疇5 | T5-*（qc、sds、pipe、colgen…） | 操作元與線路圖 |
| 三空間特化 | 各族接續編號（見 3.2） | 正交／對偶／商 |

### 3.2 三空間特化批次（+42，2026-12-22）

每族三條：`[正交]` 投影/極小、`[對偶]` 配對/反序、`[商]` 商映射/纖維；
實作為模組內 `pub fn *_orth/dual/quot_check`，族測試命名
`T-x-y/z/w 三空間特化：…`。

| 族 | 模組 | 新 id | 族測試落點 |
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

### 3.3 範疇5 結構重構：三空間、衍生演算法與跨範疇橋接（+14，2026-12-23）

| 族／橋接 | 模組 | 新 id | 測試落點 |
|---|---|---|---|
| T5-typed 三空間 | `ops/typed.mbt` | `T5-typed-4a/4b/4c` | `ops/bridge_and_algo_test.mbt` |
| T5-trace 三空間 | `ops/traced.mbt` | `T5-trace-5a/5b/5c` | `ops/bridge_and_algo_test.mbt` |
| T5-odsys 三空間 | `ops/odsys.mbt` | `T5-odsys-4a/4b/4c` | `ops/bridge_and_algo_test.mbt` |
| T5-circuit 演算法 | `ops/circuit.mbt` | `T5-circuit-34` | `ops/bridge_and_algo_test.mbt` |
| Cat 1–4 ↔ Cat 5 橋接 | `ops/{typed,circuit,poly,dyncat,bisim,tangent,sds,behavior}.mbt` | `T5-br-1/2/3/4` | `ops/bridge_and_algo_test.mbt` |
| 範疇5 永久回歸測試 | `ops/{coarsen,dyncat,perf5,traced,colgen,odsys,circuit}.mbt` | `REG-1`..`REG-9` | `ops/regression_test.mbt` |

## 四、測試目錄（522 條）

| 後端 | 數量 | 備註 |
|---|---|---|
| wasm / native | 522 / 522 | `moonc v1.0.0-rc3` 下四目標 debug + release 均全數通過（含 native `panic` 測試） |
| wasm-gc / js | 518 / 518 | 少 4：3 條 corpus async-IO ＋ 1 條 corpus whitebox 為 wasm+native only |

- 命名：**test id = 定理 id**（`T-lm-norm-1`、`T-kp-6`…）；新增測試沿用。
- 分層：黑盒 `*_test.mbt`（走公開 API、共享 `close*` 輔助）、白盒 `*_wbtest.mbt`
  （內部不變量）、定理報告 `cmd/main`（同 id 獨立實例）。
- 五範疇共享輔助：`check_close`/`check_kernel`（1）、`check_close2`/`check_kernel2`（2）、
  `close3`/`kernel3`（3）、`close4`（4）、`close5`（5）；全域 `assert_true(cond, msg=…)`。
- 恆真永綠審查：斷言須可證偽（獨立路徑計算、負見證、實測量測），見 README「測試與驗證策略」。
