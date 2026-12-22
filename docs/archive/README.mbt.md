# markov — 馬可夫範疇 · 21+5+18+18+22+19 種 eDSL 語法（共 103）· MoonBit

> **修訂二版（現況）**：神經張量融合層（NTF）由範疇1 搬至範疇2（`optics/`，eDSL 5 種）；
> `pipe/layers.mbt` 堆疊為 40 承重層＋5 注意力層＝45 層，次序 3＞1＞2＞4＞5、逐層雙向接線；
> 注意力五格實作於 `attn/`（格1 QKV、格2 權重、格3 列生成窗口、格4 段落級、格5 反向寫入）。
> 下文各節中「範疇1 NTF」之舊敘述為歷史記錄，以本段為準。

以專業、簡潔的 MoonBit 實作馬可夫範疇（Markov category）公理基底（範疇1）、
參數化態射、雙向光學、貝氏透鏡引擎（範疇2）、自由能原理／主動推論（範疇3）
與層論黏合原理（範疇4），以及操作元與線路圖及動力系統（範疇5），
共 **103 種 eDSL 語法**（範疇1：20 高階 + 6 底層；範疇2：15 高階 + 3 底層——Cache Line、
DMA、雙緩衝；範疇3：15 高階 + 3 底層——scratch、查表、半存儲；
範疇4：19 高階 + 3 底層——BSR、髒標記局部影響域擴散、zero-copy 視圖；
範疇5：14 高階 + 5 底層——SRAM 暫存器駐留、算子融合、Tile、PIM、V128 排程），
並從可執行計算中推論出定理與算法——所有定理皆有測試與定理報告支撐
（`moon check --deny-warn` 0 警告、`moon test --target all` wasm/native 504、wasm-gc/js 500 全過
（debug+release；native 之 12 個 panic 測試回報 unsupported）、`moon run cmd/main` 228/228 全綠）。

第二輪擴充（eDSL +8 高階 + 2 底層，分配至既有範疇、不另開範疇）：
- 高階 8：`reblanket`（馬可夫毯動態重劃分）、`migrate`（零成本結構遷移態射）、
  `twin`（干預截斷與反事實孿生圖）、`e_chord`（弦圖）、`e_jtree`（樹分解/團樹）、
  `e_hyper`（超圖）、`e_coglue`（超圖餘層黏合）、`e_coarsen`（有界損失商圖壓縮）；
- 底層 2：`reinterpret`（zero-copy 視圖重讀）、`zshare`（zero-copy 共享捆綁見證）；
- 數學結構：第一同構定理（`linalg.mbt`）之正交／對偶／商三種空間特化算法；
- 全線 zero-copy：Kernel 支援 (off, rs, cs) 視圖，五範疇 `iface_release`↔`iface_glue`
  與五接口管線全程共享同一緩衝（physical_equal 可執行見證）；切片／轉置等步長視圖
  跨範疇時會複製壓緊（`envelope_compact`）。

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
  控制字元與 C1/私用區/零寬/BOM/FFFD 丟棄、空白統一與摺疊），附統計 `NormStats`（修訂三版：保留大小寫）；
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
- 語料授權（第六輪 2026-12-21 起）：`lm/data/pool_a/` **101 檔入庫**（全 ASCII；**PD 84 ＋ CC BY 13 ＋ CC BY-SA 4，無 NC、免費可商用**），目錄僅收語言檔，`MANIFEST.md`／`README.md` 元數據不入訓練；逐檔授權核實法見 lllsd `README.md`「授權與引用」。舊 `en_k8.txt.gz`（CKLA 第三方讀本 CC BY-NC-SA 非商業）已不入庫、不再讀取；`supp_pd_science.txt.gz`（Gutenberg 公版）保留僅供 gz I/O 測試。
- 測試用文字 `sample_text.mbt`：30 句確定性生成器（僅測試／demo；修訂三版取代 12000 字元 fixture）；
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
- **語料 I/O**（`lm/corpus/`）：`load_gzip_text`（async fs＋gzip＋utf8）、`load_text`（純文字）、
  `read_list`（manifest/split 清單）、`filter_split`（train/val 篩選，純函數）、`load_texts`
  （檔序=manifest 序串接，確定性）；`lm/data/pool_a/`（101 檔 36,495,192 B）＋
  `pool_a_manifest.txt`（101 路徑，檔名序）＋ `pool_a_split.txt`（train 93／33.76MB，val 8／2.73MB，
  逐 theme `sha256(rel)` 排序取前 `⌈n×0.05⌉` 入 val，2026-12-21 定案）；`lm/train` executable runner；
- **第五輪實測**：Alice（demo5）：v4 逐位退化等價 3.475348065039075（L=1/K=0/ρ 固定）；
  L=2、K=16、w_slot=0.05 → 計數 NLL 3.4939、投影 3.6079、mean_rho=0.1275、ssm_res_mean=0.0309；
  `<think>` accept=2 backtracks=2 lp_gap=0；線上 NG 3 步 Δ=0.2853（cg_resid 1.9e-11）；
  eDSL 見證 sypack=0、bsr=2.2e-16、odsys=1.4e-17、zview=0、colgen_gap=0。
  大語料（lm/train，native release）：75.8M chars → BPE 8192 → 2M tokens → 計數 NLL **3.8782**
  （stride 16）、投影 4.2540、unigram 4.7232；L=2/K=16、234 塊（t_saves=true）、mean_rho=0.0864；
  線上 NG 4.1724→3.5004（Δ=0.6719）；預訓練 382s。
  lm 測試 39→**59 條**＋`lm/corpus` 2 條＝61；全套件 **310**（wasm/native；wasm-gc/js 308）。

第六輪擴充（**神經張量融合層 NTF · 內部整頓 · 預訓練暫停**；不另開範疇，全部併入既有五範疇）：

- **動機**：自由能最小化學得快但容量不足（譜收縮，Σσ* ≤ Σa）；張量儲存容量大但學習慢。
  NTF 把兩者接起來——**自由能在低維譜上快速學習 → 奇異值自動補全 → 正交投影落到
  bond 受限神經張量作為儲存**，以譜維度（r）而非語料長度決定學習成本。
- **數學核心**（`ntf.mbt`，計算機抽象導出 10 條定理）：
  - T-ntf-1 自由能譜駐點閉式解 σ* = ½[(a−ε)+√((a+ε)²−4λ)]（λ→0 還原、嚴格單調、湮滅分支）；
  - T-ntf-2 奇異值自動補全：未觀測模態以容量先驗 σ̄ 補上（落於 K 之正交補空間，
    故不擾動已觀測分量而只增容量）；
  - T-ntf-3 正交投影儲存 P = QᵀQ：P² = P、Pᵀ = P、⟨K−PK, PK⟩ = 0、rank ≤ r 時無損；
  - T-ntf-4 容量恢復：自由能階段缺口 > 0、投影儲存後缺口歸零；
  - T-ntf-5 張量網絡維度：展開秩下界 + δ-截斷（尾譜能量 ≤ δ·總能量）+ 參數嚴格節省；
  - T-ntf-6／7／8 三空間演算法（見下）；T-ntf-9 底層 V128 等值；T-ntf-10 端到端界控。
- **定理 → 三空間 → 三演算法**（沿用 `linalg.mbt` 第一同構定理之三特化，
  實作皆在 `ntf.mbt`）：
  - **正交空間 → A1** `ntf_orth_store`：修正 Gram–Schmidt 建 Q、投影 P = QᵀQ 儲存
    （極小範數；P²=P、Pᵀ=P、殘差正交）——T-ntf-3；
  - **對偶空間 → A2** `ntf_dual_step`：誤差 E = K−T 在伴隨空間回投 PE = P·E，
    最優步長 η* = ⟨PE,E⟩/‖PE‖²（單調下降；E ∈ range(P) 一步歸零）——T-ntf-6；
  - **商空間 → A3** `ntf_quot_compress`：rank-r 譜截斷 = 商映射 K ↠ K_r，
    丟棄能量 ‖K−K_r‖² = Σ_{i>r}σ_i²（Eckart–Young 精確式）——T-ntf-7；
  - 三者對同一 rank-r 目標重建一致（T-ntf-8）。
- **14 族三空間特化批次（cmd 186 → 228，+42 條 Thm；沿 `linalg.mbt` 模板推廣）**：
  每族＝模組內 3 個 `pub fn` 殘差（Double≈0／Bool）＋族測試 1 個合併測試＋cmd 3 條：
  - `sheaf/junction.mbt` **T4-jt-5/6/7**（Π_B 冪等固定點／邊緣雙徑反序配對／團樹重建商）；
  - `sheaf/hypergraph.mbt` **T4-hg-5/6/7**（IPFP 共同不動點＋變分正交／關聯配對對合／
    GYO 空化 ⇔ `is_acyclic` 商判，n=3 全 128 族掃描）；
  - `fep/bethe.mbt` **T3-bf-3/4/5**（一致流形上 F 二階抬升、FD<1e-6＋掃描間隙／
    Fenchel 強 0 弱 ≥−1e-9／相容纖維分離 1e-12 vs 1e-6；原消息擾動設計作廢）；
  - `fep/fp.mbt` **T3-fp-3/4/5**（Galerkin 極小＋平移抬升／伴隨配對零外散度／v+Gψ 同補）；
  - `fep/fisher.mbt` **T3-fig-2/3/4**（F_φ=J⁻ᵀF_θJ⁻¹ 對稱正定＋自然步不變／
    餘變-向量雙路徑同值＋普通梯度失配見證／L̂=L∘h⁻¹ 規範商不變）；
  - `optics/fb.mbt` **T2-fb-4/5/6**、`optics/bvar.mbt` **T2-vb-3/4/5**、
    `optics/coend.mbt` **T2-co-3/4/5**（邊緣投影／Fenchel-ELBO 配對／support 與類商）；
  - `presheaf.mbt` **T-pf-6/7/8**（邊緣仿射投影冪等可行＋纖維差正交／限制-擴張配對鏈／
    黏合良定於邊緣商＋奇偶非單點纖維）；
  - `blackwell.mbt` **T-bl-5/6/7**（拉回投影序嵌入／決策價值配對＋g-中介同值／
    纖維商第一同構交換方形）；
  - `kproduct.mbt` **T-kp-6/7/8**（I-投影分解 KL=I+KL_X+KL_Y／雙鏈望遠鏡＋
    I(B;C|A)=E_A KL 配對／邊緣化 DPI）；
  - `bayes.mbt` **T-bayes-5/6/7**（置換 ⟺ FᵀF=I／核配對＋轉置合成反序／
    退化商 FᵀF 正規化冪等＋MAP 觀測等價）；
  - `ops/coarsen.mbt` **T5-qc-5/6/7**（類均勻抬升正交投影／交換圖配對＋嚴格見證／
    商同態分割尊重條件）；
  - `sheaf/laplacian.mbt` **T4-lap-2/3/4**（im⊥ker＋rank-nullity 於非平凡核夾具／
    δ⁰/L⁰/L¹ 三配對恆等／ker 零集一致＋商良定）。
- **eDSL +7（總 93 → 100，五範疇配額 24+18+17+22+19）**：
  - NTF 專屬（範疇1 核心張量）：`e_ntf_fill`（高階：自由能奇異值補全＋融合）、
    `e_ntf_project`（高階：正交投影儲存）、`e_ntf_pack`（底層：Tile 分塊＋V128 打包）；
  - 定理導出（分配到既有範疇）：`e_ntf_lens`（範疇2：融合層 = 貝氏透鏡，put∘get 律）、
    `e_ntf_free`（範疇3：對偶空間自由能步）、`e_ntf_section`（範疇4：部分張量截面黏合）、
    `e_ntf_sched`（範疇5：**硬體加速** Tile + V128 f64x2 FMA（relaxed_madd）排程）。
- **硬體加速**：`@simd` 之 `f64x2` 融合乘加（V128）用於融合投影內積，
  四後端（wasm / wasm-gc / js / native）等值殘差 < 1e-12；
  `moon.pkg` 以 `options("allow-experimental-packages": ["moonbitlang/core/simd"])` 明示相依。
- **預訓練暫停**（`lm/pause.mbt`）：`moon run lm/train` 立即 @@PAUSED 退出；
  既有預訓練函式與已訓練狀態凍結保留（行為不變、測試照跑），解碼／示範不受影響；
  重啟只需把 `pretrain_paused()` 改回 `false`。
- **內部整頓**：去重（範疇3/2 之對偶步、自由能收縮、投影打包全部委派範疇1
  單一真實來源）、清死碼（v4 遺留 `lm_online_context_adapt`/`online_new_for_model`、
  `lm5_audit`/`lm5_to_v4_config`、`head2_cfg_default`/`head2_seq_nll` 共 6 個孤兒函式）、
  術語除錯（coalgebra 誤譯「煤炭數」→「餘代數」、Colesky–Jordan → Gauss–Jordan、
  「駻留／學取」→「駐留／存取」）。

第七輪擴充（eDSL +3：2 高階 + 1 底層，併入既有範疇、仍不另開範疇）：
- **幾何尾巴**（`ntf_tail.mbt`，範疇1 高階 #25 `e_ntf_tail`）：把 δ-截斷切掉的尾譜
  以 `σ̂_{r+j} = c·σ_r·ρ^j` 具體化，**固定 c、對 ρ 二分**使尾巴能量守恆
  `E(ρ) = (cσ_r)²ρ²/(1−ρ²) = Σ_{i≥r}σ_i²`，並以閉式證書 `ρ* = √(E_tail/(E_tail+a²))`
  交叉核對；再加**數值下溢截斷**（`σ̂ < uf` 一律沖零、長度 `J = ⌊ln(uf/(cσ_r))/ln ρ⌋`）。
  守恆 ↔ 二分 ↔ 下溢三者以 `geo_conservation_residual`、`geo_trunc_bound`（幾何餘項界）
  與 `geo_orthogonality_residual`（核心⟂尾巴、能量可加）逐項量測（T-ntf-tail-1..4）。
- **tcore 打包 · 雙緩衝 · 不物化**（`ntf_tcore.mbt`，範疇1 底層 #26 `e_ntf_tcore`）：
  TT 佈局 `[σ:n][u:n×rows][q:n×cols]` 打包成單一緩衝，二次型／Frobenius 能量全程
  **只讀因式緩衝**（`K̂` 從未物化），運算落在 **V128 `f64x2.relaxed_madd` FMA**；
  `tcore_stage_sigma` 只寫非作用中緩衝（多次寫入累積）、`tcore_swap` 一次發布且為對合（雙緩衝），
  搬運流量 `n(1+rows+cols)` 對比稠密 `rows·cols`（T-ntf-tcore-1..4）。
- **快慢奴役學習**（`ntf_slave.mbt`，範疇3 高階 #18 `e_ntf_slave`）：模態分解後
  「自由能最小化」為快變量 `f`（速率 α_f）、「張量網絡儲存」為慢變量 `s`（速率 α_s，僅序參數），
  補齊數學：快變量指數收斂、**絕熱消去誤差 `≤ (α_s/α_f)‖s−a‖_∞`**、
  兩時間尺度 Lyapunov 函數 `F = ½Σ_{i<r}(f_i−s_i)² + ½Σ_{i<r}(s_i−a_i)² + ½Σ_{i≥r}f_i²`
  單調不增、被役使能量佔比 `≤ δ` 決定序參數個數（`r = bond`）、吸引流形偏離 `O(dt)`
  （T-ntf-2ts-1..5）。
- **審核與減債**：見 [`AUDIT-第七輪.md`](AUDIT-第七輪.md)——本輪與過往程式碼之
  錯漏、沉餘、死碼、隱含技術債逐項列出與修復（含 5 項實質修正：
  截斷界語意、SVD 補全不變量、自由能夾邊殘差誠實化、FMA 內積單一真實來源、
  奴役啟動的序參數參數化）。

## 快速開始

```bash
moon check --deny-warn   # 靜態檢查（0 errors / 0 warnings）
moon test --target all   # 504 項測試（黑盒 + 白盒 × 4 目標，debug + release；wasm-gc/js 500）
moon run cmd/main   # 定理報告：228 項可執行定理逐條 PASS/FAIL
moon run lm/audit --release --target native -- bpe16k   # P2：train-only 16k BPE 決定性重訓＋merges sha256 核對
moon run lm/audit --release --target native -- ablation  # P3：去 w_loss / 去 ZDD / 去白名單 三開關消融量測
moon run lm/train   # 預訓練已暫停 → 印出 @@PAUSED 與替代入口後退出
moon fmt      # 格式化（統一 moonfmt 排版）
```

## 工具鏈與語法基線（2026-12 核查）

本輪重新下載工具鏈並核查官方最新語法，記錄「採用／暫不採用」以免無謂改動：

- **工具鏈**：`moon 0.1.20261207`（`curl -fsSL https://cli.moonbitlang.com/install/unix.sh | bash`，
  安裝於 `~/.moon`）；官方 1.0 目標 2027-02-18，核心庫已穩定（`async`、`archive` 除外）。
- **本庫採用**：`Int32` 顯式整數寬度（v0.10.19 起 `Int → Int32`，本庫早已全用 `Int32`）、
  `///|` block 風格與 `moon fmt`、`moon check` 自動產生 `.mbti`、平行測試執行、
  `#warnings("-alert_experimental")` 局部抑制實驗性告警、
  `options("allow-experimental-packages": [...])` 明示實驗性相依、
  **`@simd` 之 `f64x2` 內建（V128、`f64x2_relaxed_madd` 融合乘加）**——即 `e_ntf_pack`／
  `e_ntf_sched` 的硬體加速基礎（wasm / wasm-gc / js / native 四後端等值驗證通過）。
- **已核查、暫不採用**（避免為改而改；皆為可選語法糖）：`declare let`（頂層值宣告）、
  列表推導 `[for .. => body]`、可擴充 enum 與 `E::@pkg.C`、`errdefer`、
  位元組正則 `reb"..."`、`guard`／`guard!` 窮盡性、標籤區塊 `break :label v`、
  `Float::total_compare`、`moon prove`（實驗性定理證明）、`moon run -c` 腳本模式。
- **已知遷移風險**：下一版將改動 `Array` 在 JavaScript 後端的執行期佈局（本庫不依賴
  其原生陣列語意，僅用索引與 `length()`，故不受影響）。

## 公理宣告（謹慎且正確）

馬可夫範疇作為**局部可執行公理套件**宣告（非假設為全域）：

- (A1) 對稱單oidal：單位與結合、交換、重括號、張量函子性與單位；
- (A2) 每物件交換餘單oid：Δ 結合/餘交換/餘單位；
- (A3) ⊗ 相容（自然性）；
- (A4) 單位為終對象：X→1 態射唯一（皆 = `!`）；
- (A5) **不公設 copy 自然性**：FinStoch 中 f 保持 Δ ⇔ f 確定；
      隨機核（如 coin）為反例——殘差 > 0 是可計算證據。

公理總檢：`axiom_report()` 逐條 PASS（13 條），見 `standard.mbt` 與定理報告 A1–A5。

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
| `cmd/main/main.mbt` | **定理報告**（228 項，與測試 ID 一一對應） |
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
        Container(ntf1, "神經張量融合 ntf*.mbt", "自由能→張量網絡", "ntf / ntf_tail / ntf_tcore（收斂 · 幾何尾巴 · 不物化 FMA）")
        Container(edsl1, "eDSL edsl.mbt", "26 種語法", "20 高階 + 6 底層")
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
        Container(low, "底層整合 lowlevel.mbt", "五引擎 + ll_*×18", "重寫 / 零拷貝 / 稀疏增量 / 數值加速 / 快取PIM / V128")
        Container(iface5, "接口 iface.mbt", "握手 / 黏合 + 互模擬類·共軛等變產生器", "dsl_*×12、gen_*×2")
    }
    Container(pipe, "markov/pipe", "雙向管線 pipeline.mbt", "push / pull / circulate / roundtrip / external_in·out")
    Rel(edsl1, ntf1, "融合層語法")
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
- **NTF 專屬**：`optics/ntf_test.mbt`（T-ntf-1..10，範疇2）＋ `optics/ntf_lens_test.mbt`、
  `fep/ntf_free_test.mbt`、`sheaf/ntf_section_test.mbt`、`ops/ntf_sched_test.mbt`
  （各範疇之新語法）＋ `lm/pause_test.mbt`（暫停閘）；共 34 條新測試。
  第七輪再加 `ntf_tail_test.mbt`、`ntf_tcore_test.mbt`、`ntf_slave_test.mbt`
  （T-ntf-tail-1..4、T-ntf-tcore-1..4、T-ntf-2ts-1..5，共 13 條）；
  幾何尾巴以「守恆殘差」與「幾何餘項界」雙重量測（不混用下溢界與截斷界），
  奴役標度律以 `dt` 小到 `α_f·dt ≪ 1` 才量測 `O(α_s/α_f)`。
  譜分解以 `‖Kᵀu‖` 直接量測奇異值（避免 √ 放大捨入誤差），
  δ-截斷與容量比皆以「殘差 = 0」形式核對而非僅比大小。
