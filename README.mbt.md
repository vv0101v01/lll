# markov — 馬可夫範疇 · 21+17+16+21+18 種 eDSL 語法 · MoonBit

以專業、簡潔的 MoonBit 實作馬可夫範疇（Markov category）公理基底（範疇1）、
參數化態射、雙向光學、貝氏透鏡引擎（範疇2）、自由能原理／主動推論（範疇3）
與層論黏合原理（範疇4），以及操作元與線路圖及動力系統（範疇5），
共 **93 種 eDSL 語法**（範疇1：17 高階 + 4 底層；範疇2：14 高階 + 3 底層——Cache Line、
DMA、雙緩衝；範疇3：13 高階 + 3 底層——scratch、查表、半存儲；
範疇4：18 高階 + 3 底層——BSR、髒標記局部影響域擴散、zero-copy 視圖；
範疇5：14 高階 + 4 底層——SRAM 暫存器駐留、算子融合、Tile、PIM），
並從可執行計算中推論出定理與算法——所有定理皆有測試與定理報告支撐
（`moon check --deny-warn` 0 警告、`moon test --target all` 310/310（debug+release；wasm-gc/js 308）、
`moon run cmd/main` 139/139 全綠）。

第二輪擴充（eDSL +8 高階 + 2 底層，分配至既有範疇、不另開範疇）：
- 高階 8：`reblanket`（馬可夫毯動態重劃分）、`migrate`（零成本結構遷移態射）、
  `twin`（干預截斷與反事實孿生圖）、`e_chord`（弦圖）、`e_jtree`（樹分解/團樹）、
  `e_hyper`（超圖）、`e_coglue`（超圖餘層黏合）、`e_coarsen`（有界損失商圖壓縮）；
- 底層 2：`reinterpret`（zero-copy 視圖重讀）、`zshare`（zero-copy 共享捆綁見證）；
- 數學結構：第一同構定理（`linalg.mbt`）之正交／對偶／商三種空間特化算法；
- 全線 zero-copy：Kernel 支援 (off, rs, cs) 視圖，五範疇 `iface_release`↔`iface_glue`
  與五接口管線全程共享同一緩衝（physical_equal 可執行見證）。

第三輪擴充（+2 高階語法 → 93，分配至既有範疇、不另開範疇）＋ 編碼系統重構：
- 新數學結構：**零抑制二元決策圖（ZDD）**（`zdd.mbt`：正準形式、計數、加權計數、
  布林代數 + 正交／對偶／商三空間特化）、**c-component 分解**（`ccfactor.mbt`：
  Tian–Pearl c-factorization + union-find 分量分割 + 三空間特化）、
  **列生成**（`ops/colgen.mbt`：revised simplex + 定價 + 對偶憑證 + 三空間特化 +
  機率極射線分解）；
- 編碼系統（`encoding.mbt`）：**廢除全域位元遮罩**，保留主序乘積／緊密 rank 打包／
  函式層點世界，新增**雙生序列節點序**（TwinSeq）、**CSR 競技場**（Arena）、
  **通用多維步長**（Strided N-D）與**編碼標籤**（Kernel.tag + recode_zero_copy）；
- zero-copy 運算：`zc_sum`/`zc_max_abs`/`zc_pack_into`/`zc_matmul_into`/
  `zc_linc_into`/`zc_max_diff_into` 全在呼叫端共享視圖上原地完成（零配置）；
- eDSL：cat1 19→21（`zdd`、`cfactor`）、cat5 17→18（`e_colgen`）→ 總計
  21+17+16+21+18 = 93；`edsl_export()=21`、`edsl5_export()=18`。

第四輪擴充（**語言模型層 `lm/`：文字前端＋ LM 六模組**，不改動範疇 eDSL，對話模板暫不建）：
- ① `normalizeText`：輕量文字正規化（智慧引號／破折號／省略號／全形標點→ASCII、全形轉半形、
  控制字元與 C1/私用區/零寬/BOM/FFFD 丟棄、空白統一與摺疊、ASCII 小寫），附統計 `NormStats`；
- ② `preTokenize`：按空白與標點切開（詞／標點／空白三類 piece 不混類，子詞合併不跨邊界）；
- ③ BPE 2048＋字元：`bpe_train`（頻次合併、平手字典序、確定性）、`bpe_tokenize`（最小 rank 貪心）、
  `bpe_token_string` 展開、`bpe_score_table` 分數表——詞表 45 字元＋2048 merges＋unk＝2094；
- ④ 詞嵌入：`embed_new/row/zview`——整個 V×d 表以 `arena_alloc` 配在 Arena 池上，
  單 token 為 1×d `subkernel` 與 `ZView`（`physical_equal` 別名見證）；
- ⑤ 輸出投影：`head_new`——計數似然＋軟門控、殘差加權嶺迴歸（`solve_linear`）＋
  `zc_matmul_into` 算 `E·Wᵀ`、`@fep.e_logtab` 查表對數機率與 `@fep.e_surprise` 驚奇度；
- ⑥ 解碼器：`decoder_new/generate`——`@fep.e_gfe`／`select_g` 選溫度動作、`predict_out` 取 Q 核、
  LCG 逆 CDF 採樣、`gate(token)` 回饋；自帶一致性檢查（c1 隨機、c2/c3 塌縮/分解殘差、
  c4 Monte Carlo z-score）——生成全程塌縮殘差 4.4e-16；
- 預訓練管線 `lm_pretrain`：語料→正規化→預分詞→BPE→PPMI（C=64）→LCG 隨機投影 d=16→
  k-means H=16→軟門控 gate→計數→投影頭→驗證 NLL（unigram 4.112／計數 3.929／投影 3.965）；
- 內嵌語料 `corpus_data.mbt`：Alice in Wonderland（Gutenberg #11 公版）144602 chars；
  執行 `moon run lm/demo --release` 全程 2.8s（wasm）；26 項測試（T-lm-norm/bpe/emb/head/dec/pre）。

第四輪升級（`lm/` 多詞上下文狀態＋容量 d=128/H=256＋sheaf 視窗＋特殊 token）：
- **特殊 token**（`norm.mbt`/`bpe.mbt`）：`<think>` `</think>` `<answer>` `</answer>` `<eos>` 註冊為
  不可切分 Token（`special_tokens()`、`is_special_piece`、`bpe_special_id`）；`preTokenize` 最長優先
  整體成 piece（`pieceClass`=3）；`bpe_train` 排除特殊、`bpe_encode_piece` 單一 id；
  詞表＝字元＋2048 merges＋5 特殊＋`<unk>`＝**2099**；
- **多詞上下文狀態**（`state.mbt`）：`StateDyn`＝雙時間尺度 leaky（快 ρ=0.1、慢 ρ₂=0.02、mix=0.1）
  × `@ops.opsys_series` 串聯（s₁:u→y₁、s₂:y₁→y₂；2H=512 狀態）× `@sheaf.bsr_from_dense` 稀疏
  （bs=8、198 塊、`t_saves=true`）；過渡核 T（訓練段 leaky 支撐累積、列歸一＋閾值 0.15、γ=0.1 回饋）；
  每步一次 `@sheaf.bsr_matvec`；串聯殘差 1.3e-15、`e_bsr` 殘差 8.9e-16；
- **容量**：d=128、H=256；k-means 修零列 bug＋確定性 jitter 平手破除（空叢集 0）；
- **投影頭**（`head2.mbt`）：截斷嶺迴歸（top-256 token 加權 Gram＋相對嶺 λ=0.03）＋
  自然梯度校準（32 狀態×3 輪；截斷費雪 Kf=128；`@fep.sypack_pack` 上三角＋`@fep.e_sypack`
  packed matvec＋CG 解 FΔ=g；阻尼 0.05）；`head_new2`/`head2_cg_solve`；
- **解碼器 v3**（`decode.mbt`）：`mu = state_step(dyn, gate(o))`（帶遺忘因子連續狀態遞推，
  取代 `mu := gate(token)`）；sheaf 滑動視窗檢查（8 token 函式層截面：`@sheaf.fn_restrict`/`fn_eq`，
  週期 1→1.0/週期 2→0.5）＋候選懲罰（重複 ×0.25/三連 ×0.1、bigram ×0.5、trigram ×0.25；
  `penalties`/`floods` 計數）；active-set 切片 Fep（μ 的 top-16 狀態×混合 top-256 token；
  全量 `e_gfe` 125ms/步 → 切片 6ms/步）；`decoder_slice_mass` 捕獲質量審計（0.6747/0.8445@mu0）；
- **預訓練管線**（`pretrain.mbt`）：PPMI 右向（C=128）→LCG 投影 d=128→k-means H=256→gate τ=0.08
  →T 過渡核→StateDyn→計數似然→`head_new2`；驗證 NLL 以 leaky 狀態 μ 評估（`lm_val_states`）；
- **第四輪實測**（`moon run lm/demo --release`，wasm，`results/lm_demo_v4.log` 29.6s）：
  vocab=2099、tokens=64708、train_n=51766、d=128、hsz=256、t_blocks=198；
  驗證 NLL **unigram 4.112／計數 3.4753／投影 3.6041**（v1：4.1119／3.9292／3.9646）；
  投影忠實度 4.84e-4；解碼 c1=true c2=8.9e-16 c3=2.2e-15 c4=1.91；
  生成 120 token：g_mean=2.679、surp_mean=3.055、penalties=2、floods=0；
  lm 測試 26→**39 條**（＋norm-6、bpe-6、state-1..4、head2-1..3、dec-6..7、pre-6..7）→ 全套件 288。

第五輪擴充（`lm/` 驚奇度門控 SSM×槽庫、<think> 閉環、線上 NG、8192 BPE、大語料）：
- **驚奇度門控 SSM**（`lm/ssm.mbt`）：`Ssm5`：動態遺忘 `ρ_t = ρ_min + (ρ_max−ρ_min)(1−σ((s̄_t−s0)/τ_s))`
  （`s̄` 驚奇度 EMA；`surp = −ln Σ μ·likes`＝`@fep.e_surprise`）＋ L 層 BSR 殘差堆疊（ResNet 式，
  `@fep.e_scratch` 就地累加）＋慢層粗粒化槽庫（`@ops.coarsen_kernel`/`@ops.e_coarsen`，`@markov.pushforward`）；
- **`<think>` 主動推理閉環**（`lm/think.mbt`）：多步規劃（切片 e_gfe×溫度動作＋`@ops.cg_solve` LP＋
  `@ops.e_colgen` 定價憑證）＋矛盾偵測（sheaf 滑窗 ∨ 層塌縮殘差）＋回溯（accept/abstain，反事實餘量）；
- **推理期線上自然梯度**（`lm/online.mbt`）：快權重 ΔW；`@fep.sypack_pack`＋`@fep.e_sypack`＋CG
  （`g=Eᵀ(p̄−t̄)`、`F=Eᵀ diag(p̄|topKf) E − mmᵀ + damp·I`）；
- **增量 BPE 8192**（`lm/bpe_big.mbt`）：`bpe_word_freq`（串流計頻）＋`bpe_train_freq`（最大堆增量）＋
  `bpe_encode_prefix`（串流截斷）；與 v4 `bpe_train` 等價（T-lm-bpebig-1）；
- **語料 I/O**（`lm/corpus/`）：`load_gzip_text`（async fs＋gzip＋utf8）；`lm/data/corpus.gz`
  （80 本 Gutenberg、77.1MB 解壓、gzip 28.5MB）；`lm/train` executable runner；
- **第五輪實測**：Alice（demo5）：v4 逐位退化等價 3.475348065039075（L=1/K=0/ρ 固定）；
  L=2、K=16、w_slot=0.05 → 計數 NLL 3.4939、投影 3.6079、mean_rho=0.1275、ssm_res_mean=0.0309；
  `<think>` accept=2 backtracks=2 lp_gap=0；線上 NG 3 步 Δ=0.2853（cg_resid 1.9e-11）；
  eDSL 見證 sypack=0、bsr=2.2e-16、odsys=1.4e-17、zview=0、colgen_gap=0。
  大語料（lm/train，native release）：75.8M chars → BPE 8192 → 2M tokens → 計數 NLL **3.8782**
  （stride 16）、投影 4.2540、unigram 4.7232；L=2/K=16、234 塊（t_saves=true）、mean_rho=0.0864；
  線上 NG 4.1724→3.5004（Δ=0.6719）；預訓練 382s。
  lm 測試 39→**59 條**＋`lm/corpus` 2 條＝61；全套件 **310**（wasm/native；wasm-gc/js 308）。

## 快速開始

```bash
moon check --deny-warn   # 靜態檢查（0 errors / 0 warnings）
moon test --target all   # 310 項測試（黑盒 + 白盒 × 4 目標，debug + release；wasm-gc/js 308）
moon run cmd/main   # 定理報告：139 項可執行定理逐條 PASS/FAIL
moon fmt      # 格式化（統一 moonfmt 排版）
```

## 公理宣告（謹慎且正確）

馬可夫範疇作為**局部可執行公理套件**宣告（非假設為全域）：

- (A1) 對稱單oidal：單位與結合、交換、重括號、張量函子性與單位；
- (A2) 每物件交換餘單oid：Δ 結合/餘交換/餘單位；
- (A3) ⊗ 相容（自然性）；
- (A4) 單位為終對象：X→1 態射唯一（皆 = `!`）；
- (A5) **不公設 copy 自然性**：FinStoch 中 f 保持 Δ ⇔ f 確定；
      隨機核（如 coin）為反例——殘差 > 0 是可計算證據。

公理總檢：`axiom_report()` 逐條 PASS（13 條），見 `standard.mbt` 與定理報告 A1–A5。

## 21 種 eDSL 語法（`edsl.mbt`，檔頭有語法→模組→定理對照表）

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
| 11 | `evolve` 行為函式（煤炭數） | coalgebra | T-co-1..3 |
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

## 範疇2 · 17 種 eDSL 語法（`optics/edsl2.mbt`，檔頭有對照表）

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
| 9 | `e_groth` 格羅滕迪克總空間 | groth | T2-gr-1..3 | | | | | |

## 範疇3 · 16 種 eDSL 語法（`fep/edsl3.mbt`，檔頭有對照表）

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

## 範疇4 · 21 種 eDSL 語法（`sheaf/edsl4.mbt`，檔頭有對照表）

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

## 範疇5 · 18 種 eDSL 語法（`ops/edsl5.mbt`，檔頭有對照表）

14 種高階（11 類結構 eDSL + `e_poly` 多項式函子 + `e_coarsen` 有界損失商圖壓縮
+ `e_colgen` 列生成）+ 4 種底層優化語法：

| 底層 | 語意 | 殘差定理 |
|------|------|----------|
| `e_sram` | 熱點 SRAM 暫存器駐留 | 存取省 `>0`、方案不劣於朴素、全駐留零 DRAM |
| `e_fuse` | 相鄰算子融合（少一輪中間寫） | 融合前後語意相等、寫流量省 n |
| `e_tile` | 分塊矩陣乘（快取局部性） | 分塊 = 朴素乘、搬運 O(n³/√c) |
| `e_pim` | 存算一體部分和 | PIM 部分和 = 全和、搬運 k < n |

12 種高階對應 11 個數學結構域：有型操作元（`e_typed`）、線路圖（`e_circuit`）、
操作元代數（`e_opalg`）、跡么半範疇（`e_trace`）、多項式函子（`e_poly`）、
動態組織（`e_dynorg`）、開放動力系統（`e_odsys`）、切叢流（`e_flow`）、
動力系統雙範疇（`e_dyncat`）、互模擬（`e_bisim`）、隨機動力系統（`e_sds`）、
行為函子（`e_behav`）、有界損失商圖壓縮（`e_coarsen`）、列生成（`e_colgen`）；
`edsl5_export() == 18` 為總數見證。

## 檔案地圖

| 檔案 | 內容 |
|------|------|
| `markov.mbt` | 公理層：Kernel/Dist、張量/交換/重括號、copy/discard、全套 `law_*`、`preserves_copy` |
| `det.mbt` | 確定性態射：封閉性、特徵定理（保 copy ⟺ 確定） |
| `conditional.mbt` / `bayes.mbt` / `ae.mbt` | 解體重建與後驗、貝氏恆等式與匕首、a.e. 相等 |
| `kproduct.mbt` | 乘積/邊緣/KL/互信息/條件互信息（緊密 rank 打包） |
| `encoding.mbt` | 編碼系統：編碼標籤、多維步長 Strided、CSR 競技場 Arena、雙生序列節點序 TwinSeq、零拷貝編碼重讀 |
| `zdd.mbt` | 零抑制二元決策圖：正準形式、計數/加權計數、union/inter/diff、正交/對偶/商三空間特化 |
| `ccfactor.mbt` | c-component 分解：Tian–Pearl c-factorization、分量分割、三空間特化 |
| `ops/colgen.mbt` | 列生成：revised simplex + 定價 + 對偶憑證 + 正交/對偶/商特化 + 機率極射線 |
| `blackwell.mbt` | 布萊克威爾序：garbling 搜尋（push/const/det）+ 證偽證書（R-pin/R-rows） |
| `param.mbt` | 參數族 Family、Kleisli 單位律、強制子、共享參數定理 |
| `indexed.mbt` | 狀態索引範疇（FiberMap 函子性）與貝氏透鏡三律 |
| `coalgebra.mbt` | 隨機煤炭數：行為=路徑和、冪迭代平穩、多項式動力系統與熵率 |
| `presheaf.mbt` | 邊緣預層：限制、CI 黏合、不相容證書 |
| `blanket.mbt` | 因果馬可夫毯、d-分離（Bayes-ball）、BN 聯合 |
| `standard.mbt` | FinStoch 公理總檢、線路圖求值（確定封閉） |
| `rewrite.mbt` / `zerocopy.mbt` / `edsl.mbt` | 圖重寫優化、zero-copy 緩衝與結構遷移（zcast/zslide/zwire）、19 語法薄包裝 |
| `linalg.mbt` | 第一同構定理（RREF 分解）與三特化：正交（Gram–Schmidt）、對偶（伴隨）、商（quot_compress） |
| `causal.mbt` | 干預截斷（圖手術/CPD 衰減）與反事實孿生圖（共享外生逆 CDF、do 查詢） |
| `optics/action.mbt` / `pdouble.mbt` / `optic.mbt` | 範疇2：作用範疇、參數化雙範疇、雙向光學合成 |
| `optics/coend.mbt` / `residual.mbt` / `tambara.mbt` / `six.mbt` | 餘端與雙自然性、上下文記憶、坦巴拉模組、纖維光學族 |
| `optics/groth.mbt` / `blex.mbt` / `bvar.mbt` / `popt.mbt` | 格羅滕迪克構造、精確/變分貝氏透鏡、參數化光學 |
| `optics/fb.mbt` / `dynamic.mbt` / `perf.mbt` | 散度反饋、動態透鏡、Cache/DMA/雙緩衝三件套 |
| `optics/edsl2.mbt` | 範疇2 eDSL 17 語法薄包裝（檔頭對照表） |
| `fep/vfe.mbt` / `surprise.mbt` / `precision.mbt` | 自由能下界、驚奇度、精度加權誤差 |
| `fep/policy.mbt` / `fisher.mbt` | 預期自由能與價值、費雪自然梯度 |
| `fep/ness.mbt` / `fp.mbt` / `motion.mbt` | 非平衡穩態、Fokker–Planck/亥姆霍茲、廣義運動座標 |
| `fep/sync.mbt` / `pc.mbt` / `bethe.mbt` | 同步映射、預測編碼、貝特/菊池自由能 |
| `fep/perf.mbt` / `edsl3.mbt` | scratch/查表/半存儲三底層 + 16 語法薄包裝 |
| `sheaf/order.mbt` / `section.mbt` / `site.mbt` | 偏序態射、函式層截面、景（J1/J2/J3 公理） |
| `sheaf/descent.mbt` / `stalk.mbt` / `sheafify.mbt` | 下降黏合、莖與芽、層化函子 |
| `sheaf/geom.mbt` / `cellular.mbt` / `laplacian.mbt` | 拉回/前推、胞腔層與上邊界、層拉普拉斯 |
| `sheaf/cech.mbt` / `vorobev.mbt` / `ci.mbt` / `behaviour.mbt` | 切赫上同調、沃羅比約夫、IPFP/最大熵、行為層 |
| `sheaf/chordal.mbt` / `junction.mbt` / `hypergraph.mbt` / `cosheaf.mbt` | 弦圖（MCS/PEO/三角化/極大團）、團樹與變數消去、超圖（primal/對偶/α-非循環）、超圖餘層黏合 |
| `sheaf/perf4.mbt` / `edsl4.mbt` | BSR/髒擴散/視圖三底層 + 21 語法薄包裝 |
| `ops/typed.mbt` / `circuit.mbt` / `opalg.mbt` / `traced.mbt` | 有型操作元與對稱、線路圖、操作元代數、跡么半範疇 |
| `ops/poly.mbt` / `dynorg.mbt` / `odsys.mbt` | 多項式函子、動態組織、開放動力系統（介面煤炭數） |
| `ops/tangent.mbt` / `dyncat.mbt` / `bisim.mbt` | 切叢與廣義座標流、動力系統雙範疇、互模擬與半共軛 |
| `ops/sds.mbt` / `behavior.mbt` | 隨機動力系統（CK/遍歷）、行為函子 |
| `ops/coarsen.mbt` | 有界損失商圖壓縮（粗粒化缺陷、同態精確、函子性界） |
| `ops/perf5.mbt` / `edsl5.mbt` | SRAM/融合/Tile/PIM 四底層 + 17 語法薄包裝 |
| `cmd/main/main.mbt` | **定理報告**（139 項，與測試 ID 一一對應） |
| `iface.mbt` + `optics|fep|sheaf|ops/…/iface.mbt` | 五範疇接口：握手/黏合（`iface_glue`↔`iface_release`）+ eDSL 高階轉發 + 產生器 + 主序乘積編碼 |
| `ops/lowlevel.mbt` | 底層五引擎整合（重寫/零拷貝/稀疏增量/數值加速/快取PIM）+ `ll_*`×15 歸一 |
| `pipe/pipeline.mbt` | 雙向管線：push/pull/circulate/roundtrip、external_in/out、mesh_handshake |
| `lm/norm.mbt` | ①文字正規化器＋②預分詞（詞/標點/空白三類 piece） |
| `lm/bpe.mbt` | ③BPE 2048＋字元：詞表、合併規則/分數表、分詞器 |
| `lm/embed.mbt` | ④詞嵌入：Arena 上的 V×d 視圖（Kernel 1×d / ZView） |
| `lm/head.mbt` | ⑤輸出投影：計數似然＋嶺迴歸投影＋`e_logtab` 對數機率 |
| `lm/head2.mbt` | ⑤′投影頭（第四輪）：截斷嶺迴歸＋自然梯度校準（sypack×CG） |
| `lm/state.mbt` | ⑦多詞上下文狀態：leaky 雙層×OpenSys 串聯×BSR 稀疏（StateDyn） |
| `lm/decode.mbt` | ⑥解碼器：`e_gfe` 動作選擇＋Kernel 採樣＋一致性自檢 |
| `lm/pretrain.mbt` | 預訓練管線：PPMI 嵌入→k-means 狀態→gate→head→NLL 評估 |
| `lm/corpus_data.mbt` | 內嵌語料（Alice in Wonderland，144602 chars） |
| `lm/demo/main.mbt` | LM 示範程式（`@@HEADER/@@PRETRAIN/@@VAL/@@SAMPLE/@@GEN`） |
| `lm/README.md` | LM 層設計文件（六模組、自檢不變量、失敗與權衡） |
| `world/` | 模型世界×四機制（第二輪任務）：`world.mbt` 生成環境、`model.mbt` θ/毯/反事實、`efe.mbt` EFE/列生成、`audit.mbt` 審計、`main.mbt` 460-tick 主迴圈 |
| `probe/` | 診斷工具：重現 world RNG 流各階段統計量 |
| `THEORY.md` | 數學結構、定理清單與編碼約定 |

## 架構圖（Mermaid）

> 以下圖以 Mermaid 語法繪製（流程圖/ER 由 GitHub 原生渲染；C4 若渲染器未內建外掛，
> 可整段貼入 mermaid.live 或 VS Code Mermaid 外掛查看）。
> **本體邊界**：架構圖只畫系統本體（公理、五範疇結構、eDSL、接口、底層引擎、雙向管線）；
> 測試庫、定理報告、文書、CI 是驗證佐證——備妥即可，位於本體之外，不入架構圖。

### C4 上下文圖（Level 1）

```mermaid
C4Context
    title 馬可夫範疇專案 — 系統上下文
    Person(dev, "開發者", "以 MoonBit 撰寫 eDSL、結構與定理")
    Person(math, "使用者", "呼叫結構 API、經 pipe 雙向管線收發 Envelope")
    System(markov, "markov 專案", "公理基底 + 五範疇結構 + 93 eDSL + 接口 / 底層引擎 / 雙向管線（系統本體）")
    System_Ext(gh, "GitHub Actions", "stable_check.yml：deny-warn / fmt / 4 target × debug+release")
    System_Ext(mbt, "MoonBit 工具鏈", "moon check / test / fmt / run")
    Rel(dev, markov, "開發與審查")
    Rel(math, markov, "使用 eDSL 與接口")
    Rel(markov, gh, "git push 觸發 CI")
    Rel(markov, mbt, "本地構建與驗證")
```

### C4 容器圖（Level 2）

```mermaid
C4Container
    title 容器圖 — 套件層（系統本體）
    Container_Boundary(c1, "markov（cat1 · 公理層）") {
        Container(core1, "公理與核心", "markov / kproduct / rewrite / zerocopy", "Kernel、張量、law_*、主序乘積編碼")
        Container(iface1, "接口 iface.mbt", "握手 / 黏合", "Envelope、dsl_*×12、core_*×12")
        Container(edsl1, "eDSL edsl.mbt", "21 種語法", "17 高階 + 4 底層")
    }
    Container_Boundary(c2, "markov/optics（cat2 · 光學）") {
        Container(opt, "光學結構", "action / coend / tambara / dyn", "MonoOptic、DynLens、FiberLens")
        Container(iface2, "接口 iface.mbt", "握手 / 黏合", "dsl_*×14、core_*×7")
    }
    Container_Boundary(c3, "markov/fep（cat3 · 自由能）") {
        Container(fepc, "自由能結構", "vfe / ness / fp / bethe", "VarFree、Fep、LogTab")
        Container(iface3, "接口 iface.mbt", "握手 / 黏合 + 對數網格查表產生器", "dsl_*×13、gen_log_grid_lut")
    }
    Container_Boundary(c4, "markov/sheaf（cat4 · 層論）") {
        Container(shc, "層論結構", "descent / stalk / cech / laplacian", "Site、CellSheaf、Bsr")
        Container(iface4, "接口 iface.mbt", "握手 / 黏合 + 層化·最大熵黏合·上邊界核空間產生器", "dsl_*×14、gen_*×3")
    }
    Container_Boundary(c5, "markov/ops（cat5 · 操作元與動力系統）") {
        Container(opc, "操作元與動力系統", "typed / circuit / trace / bisim / sds", "TypedOp、OpenSys、Poly")
        Container(low, "底層整合 lowlevel.mbt", "五引擎 + ll_*×15", "重寫 / 零拷貝 / 稀疏增量 / 數值加速 / 快取PIM")
        Container(iface5, "接口 iface.mbt", "握手 / 黏合 + 互模擬類·共軛等變產生器", "dsl_*×12、gen_*×2")
    }
    Container(pipe, "markov/pipe", "雙向管線 pipeline.mbt", "push / pull / circulate / roundtrip / external_in·out")
    Rel(pipe, iface1, "Envelope", "push / pull")
    Rel(pipe, iface2, "Envelope", "push / pull")
    Rel(pipe, iface3, "Envelope", "push / pull")
    Rel(pipe, iface4, "Envelope", "push / pull")
    Rel(pipe, iface5, "Envelope", "push / pull")
    Rel(iface5, low, "整合底層")
```

### 實體關聯圖（ER）

```mermaid
erDiagram
    Kernel {
        Int32 rows
        Int32 cols
        Array buf "行主序 rows×cols"
    }
    Lens {
        Int32 s
        Int32 a
        Kernel get "S→A"
        Kernel put "S×A→S"
    }
    TypedOp {
        Int32 inn
        Int32 out
        Array m "out×inn 行主序"
    }
    OpenSys {
        Int32 ns
        Int32 ni
        Int32 no
        Array a "ns×ns"
        Array b "ns×ni"
        Array c "no×ns"
        Array d "no×ni"
    }
    Poly {
        Array arity "B(e)≥0"
    }
    Envelope {
        String tag "持有接口"
        Array values "主序載荷"
        Array marks "元資料"
    }
    MonoOptic {
        Int32 s
        Int32 a
        Kernel get
    }
    VarFree {
        Int32 x
        Int32 y
        Kernel mu "1×X 先驗"
        Kernel o "X→Y 似然"
    }
    Fep {
        Int32 s
        Int32 o
        Int32 na
        Kernel mu
        Array likes "likes[a]:S→O"
        Kernel pref "1×O"
    }
    Poset {
        Int32 n
        Array le "i≤j"
    }
    Site {
        Poset poset
        Array covers "覆蓋族"
    }
    RestrictionSystem {
        Poset poset
        Int32 m "纖維維度"
        Array res "n×n 槽"
    }
    CellSheaf {
        Array alpha "α_e"
        Array beta "β_e"
        Array gamma "γ_e"
    }
    Section {
        Array vals "截面值"
        Int32 mask "開集遮罩"
    }
    ZView {
        Array buf "共享底層"
        Int32 off
        Int32 len
        Int32 stride
    }
    Bsr {
        Int32 n
        Int32 bs
        Array row_ptr
        Array col_idx
        Array vals
    }
    LogTab {
        Double lo
        Double h
        Array tab "ln 網格表"
    }
    CobKernel {
        Array cob "δ⁰ 上邊界列"
        Array ker "L¹ 核空間基底"
    }
    ConjEquiv {
        Array conj "A′=SAS⁻¹"
        Array scale "對角 s_i"
    }
    Kernel ||--o{ Lens : "get / put"
    Kernel ||--o{ VarFree : "mu / o"
    Kernel ||--o{ MonoOptic : "get"
    Kernel ||--o{ Fep : "mu / likes / pref"
    Kernel ||--o{ ZView : "零拷貝共享 buf"
    Poset ||--|| Site : "poset"
    Poset ||--|| RestrictionSystem : "poset"
    Envelope ||--|| Kernel : "iface glue↔release（markov@cat1）"
    Envelope ||--|| MonoOptic : "（optics@cat2）"
    Envelope ||--|| VarFree : "（fep@cat3）"
    Envelope ||--|| Section : "（sheaf@cat4）vals+mask"
    Envelope ||--|| TypedOp : "（ops@cat5）"
    CellSheaf ||--|| CobKernel : "gen_coboundary_kernel"
```

### 資料流圖（DFD）

```mermaid
flowchart TB
    U["外部使用者 / 外部數據"] -->|"eDSL 呼叫 · Envelope(values, marks)"| P(("pipe 雙向管線<br/>push · pull · circulate"))
    P <-->|"glue ↔ release"| I1["markov 接口<br/>markov@cat1"]
    P <-->|"glue ↔ release"| I2["optics 接口<br/>optics@cat2"]
    P <-->|"glue ↔ release"| I3["fep 接口<br/>fep@cat3"]
    P <-->|"glue ↔ release"| I4["sheaf 接口<br/>sheaf@cat4"]
    P <-->|"glue ↔ release"| I5["ops 接口<br/>ops@cat5"]
    ED[("eDSL 語法定義<br/>edsl · edsl2–5（93 種）")]
    ED -->|"語法 → 語意"| I1
    ED -->|"語法 → 語意"| I2
    ED -->|"語法 → 語意"| I3
    ED -->|"語法 → 語意"| I4
    ED -->|"語法 → 語意"| I5
    I1 --> C1(("cat1 計算<br/>張量·解體·貝氏"))
    I2 --> C2(("cat2 計算<br/>光學·雙自然性"))
    I3 --> C3(("cat3 計算<br/>自由能·遍歷"))
    I4 --> C4(("cat4 計算<br/>下降·切赫·層化"))
    I5 --> C5(("cat5 計算<br/>跡·互模擬·動力"))
    LOW[("底層引擎 ll_*×15<br/>重寫/零拷貝/稀疏增量/數值/快取PIM")]
    LOW -->|"加速路徑"| C1
    LOW -->|"加速路徑"| C5
    C1 --> R["殘差求值 *_residual"]
    C2 --> R
    C3 --> R
    C4 --> R
    C5 --> R
    R --> OUT["輸出：殘差值與判定<br/>≈0 成立 · >0 反例"]
    OUT -->|"結果回傳"| U
```

## 測試與驗證策略

- **黑盒** `*_test.mbt`：只走公開 API，共享 `check_close`/`check_kernel`（範疇1）、
  `check_close2`/`check_kernel2`（範疇2）、`close3`/`kernel3`（範疇3）
  與 `close4`（範疇4）、`close5`（範疇5）輔助；
- **白盒** `markov_wbtest.mbt`：內部不變量（緊密 rank 打包工具、normalize、重寫輔助）；
- **定理報告** `cmd/main`：同一定理的獨立實例，逐條可執行 Bool；
- **恆真永綠審查**：斷言須由獨立路徑計算且可證偽（實測量測如
  `fuse_write_traffic`、負見證如非單射/破壞邊證偽），禁止恆等函式
  與由構造永真的比較式；
- 數值律一律手動 eps 比較（避免 `Double ==` 的 IEEE 語義，NaN ≠ NaN）。
