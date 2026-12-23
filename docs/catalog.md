# 目錄（catalog）— eDSL · 檔案 · 定理 · 測試

> 本檔是**深度目錄**：給需要查表的讀者。入門從 [README.md](../README.md) 開始；
> 數學正文見 [theory.md](theory.md)；記號約定見 [notation.md](notation.md)。
> 計數基準（2026-12-23）：eDSL **103** 種、cmd 定理 **242** 項、測試 **548** 條
> （wasm/native；wasm-gc/js 544）。

## 一、eDSL 語法目錄（103 種）

設計規格（參數、描述值、trait、運算子的決策表）見 [edsl.md](edsl.md)。
名稱標 `*` 者為底層語法；「主張」欄是產生當下對範例集逐一裁決的結果。

<!-- 以下由 `moon run cmd/catalog` 產生，請勿手改 -->

### 範疇1 馬可夫範疇（根套件） · 21 種

| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |
|---|---|---|---|---|---|
| 1 | `dagger` | bayes | T-bayes-1..4 | (2⇝4)† \| Δ2 | 成立 |
| 2 | `dis` | conditional | T-dis-1..3 | 2⇝4 = g·h, \|Z\|=2 | 成立 |
| 3 | `ae` | ae | T-ae-1..4 | 2⇝4 =_μ 2⇝4, μ : Δ2 | 成立 |
| 4 | `glue` | presheaf | T-pf-2,3 | {1} ⟵ {0} ⟶ {2} | 成立 |
| 5 | `query` | blanket | T-ca-1..3 | 0 ⫫ 2 ∣ {1} | 成立 |
| 6 | `order` | blackwell | T-bl-1..4 | 2⇝4 ⪯ 2⇝2 | 成立 |
| 7 | `indep` | kproduct | T-kp-1..4 | Δ2 ⊗ Δ3 | 成立 |
| 8 | `lift` | param | T-par-1..4 | 2⇝2 ⋉ Δ2 | 成立 |
| 9 | `fiberwise` | indexed | T-idx-1 | [2→4] ∘ᵢ [2→2] | 成立 |
| 10 | `lens` | indexed | T-lens-1..3 | lens(get 6→3, put 18→6) | 成立 |
| 11 | `evolve` | coalgebra | T-co-1..3 | (2⇝4)^3 | 成立 |
| 12 | `det` | det | T-det-1..4 | x ↦ [0, 1, 1]_2 | 成立 |
| 13 | `rewrite`* | rewrite | T-rw-1..3 | ⟦(id4 ∘ 2→4)⟧ | 成立 |
| 14 | `view`* | zerocopy | T-zc-1..3 | k[1, ·] | 成立 |
| 15 | `reblanket` | blanket | T-ca-4..6 | MB(2; G + 2→3) | 成立 |
| 16 | `migrate` | zerocopy | T-zc-4 | k[1:+2, 1:+2] | 成立 |
| 17 | `twin` | causal | T-cf-1..4 | P(V, V′ \| do({0}=1, {}=0)) | 成立 |
| 18 | `reinterpret`* | zerocopy | T-zc-4 | k ⇒ 3×4 | 成立 |
| 19 | `zshare`* | envelope | T-zc-5 | markov@cat1 ⇄ [0:] | 成立 |
| 20 | `zdd` | zdd | T-zdd-1..8 | (F2 ∪ F1) ⊆ 2^3 | 成立 |
| 21 | `cfactor` | ccfactor | T-cc-1..4 | P(v) = ∏ Q_S, \|V\|=2/2 | 成立 |

### 範疇2 雙向光學（`optics/`） · 23 種

| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |
|---|---|---|---|---|---|
| 1 | `action` | action | T2-ac-1..2 | (3→4) ∘ σ = τ ∘ (3→4) | 成立 |
| 2 | `pdouble` | pdouble | T2-pd-1..3 | v(2→2) : (4→4) ⇒ (4→4) | 成立 |
| 3 | `repar2` | pdouble | T2-pd-2 | id2 ⊗ u(2→2) | 成立 |
| 4 | `optic` | optic | T2-op-1..3 | lens(get 6→2, put 12→6) ⨟ lens(get 2→2, put 4→2) | 成立 |
| 5 | `coend` | coend | T2-co-1..3 | ∫ᶜ P(c,c), \|P\|=[2, 1] | 成立 |
| 6 | `residual` | residual | T2-rs-1..2 | Σ_y ν(y)·post_y = μ, f : 3→4 | 成立 |
| 7 | `tambara` | tambara | T2-tm-1..2 | ζ_2 : (3·Y)·2 ≅ (3·2)·Y | 成立 |
| 8 | `six` | six | T2-sx-1..2 | {lᵢ : [2, 2] ⇆ [2, 2]} | 成立 |
| 9 | `groth` | groth | T2-gr-1..3 | ∫ {lᵢ : [2, 2] ⇆ [2, 2]} | 成立 |
| 10 | `blex` | blex | T2-ex-1..2 | exact(μ : 1→3, o : 3→2) | 成立 |
| 11 | `bvar` | bvar | T2-vb-1..4 | ln p(y=0) − ELBO(q) | 成立 |
| 12 | `popt` | popt | T2-po-1..2 | lens_P(\|S\|=2, \|A\|=2, \|P\|=2) | 成立 |
| 13 | `fb` | fb | T2-fb-1..4 | E_ν KL(post_y‖q), exact(μ : 1→3, o : 3→2) | 成立 |
| 14 | `dyn` | dynamic | T2-dy-1..4 | l ~ g @ depth 3, l : 4→2 | 成立 |
| 15 | `cl`* | perf | T2-pf-1 | walk(4) / line 2 × LRU 2 | 成立 |
| 16 | `dma`* | perf | T2-pf-2 | src[1:+6] ⇢ staging 4 | 成立 |
| 17 | `db`* | perf | T2-pf-3 | front ⇄ back [3] | 成立 |
| 18 | `ntf_lens` | ntf_lens | T-ntf-lens-1..2 | put∘get : 4→4 via 2→4, λ=0, δ=0 | 成立 |
| 19 | `ntf_fill` | ntf | T-ntf-1..5 | fuse(4→4; λ=0, δ=0) | 成立 |
| 20 | `ntf_project` | ntf | T-ntf-3..4 | K·QᵀQ, rank ≤ 2, K : 4→4 | 成立 |
| 21 | `ntf_pack`* | ntf | T-ntf-9 | K·QᵀQ / 4×4, K : 4→4 | 成立 |
| 22 | `ntf_tail` | ntf_tail | T-ntf-tail-1..4 | σ̂ = 1·σ_r·ρʲ, λ=0, δ=0.05 | 成立 |
| 23 | `ntf_tcore`* | ntf_tcore | T-ntf-tcore-1..4 | xᵀ(U·Σ·Q)y, dims [4, 4], bond [4] | 成立 |

### 範疇3 自由能（`fep/`） · 18 種

| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |
|---|---|---|---|---|---|
| 1 | `vfe` | vfe | T3-vfe-1..2 | F[q \| y=0], X=3 | 成立 |
| 2 | `surprise` | surprise | T3-sur-1 | −ln p(1) | 成立 |
| 3 | `complex` | vfe | T3-vfe-2 | KL(q ‖ μ), X=3 | 成立 |
| 4 | `gfe` | policy | T3-ef-1 | G(a=0), S=3, O=3 | 成立 |
| 5 | `value` | policy | T3-val-1 | I(S; O \| a=0) | 成立 |
| 6 | `precision` | precision | T3-prec-1..2 | eᵀΓe, n=2 | 成立 |
| 7 | `fisher` | fisher | T3-fig-1 | F(σ²=2)⁻¹·g | 成立 |
| 8 | `ness` | ness | T3-ness-1 | EPR(π, 3→3) | 成立 |
| 9 | `fp` | fp | T3-fp-1..2 | ∂ₓ(1·x·ρ + 1·∂ₓρ) = 0 | 成立 |
| 10 | `gencoord` | motion | T3-gm-1 | e^(0.5·D)·x̃, 階 3 | 成立 |
| 11 | `sync` | sync | T3-sync-1 | ∃h : h·P = Q·h, P : 3→3 | 成立 |
| 12 | `pc` | pc | T3-pc-1 | x ← x − 0.15·∇F ×2000, y=2.5 | 成立 |
| 13 | `bethe` | bethe | T3-bf-1..2 | F_Bethe(u₀—u₁—u₂), k=2 | 成立 |
| 14 | `scratch`* | perf | T3-pf-1 | y += 0.5·x | 成立 |
| 15 | `logtab`* | perf | T3-pf-2 | ln on [1, 2] / 64 | 成立 |
| 16 | `sypack`* | perf | T3-pf-3 | Sym(2)·x | 成立 |
| 17 | `ntf_free` | ntf_free | T-ntf-free-1..3 | T ← T + η*·(K−T)QᵀQ, K : 4→4 | 成立 |
| 18 | `ntf_slave` | optics/ntf_slave | T-ntf-2ts-1..5 | ḟ=50(a−f), ṡ=0.5(a−s), r=2/4 | 成立 |

### 範疇4 層論（`sheaf/`） · 22 種

| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |
|---|---|---|---|---|---|
| 1 | `restrict` | site | T4-res-1 | s\|{0, 1, 2, 3} → s\|{0, 1, 2} | 成立 |
| 2 | `site` | site | T4-site-1 | (C, J), \|C\|=8 | 成立 |
| 3 | `descent` | descent | T4-descent-1a | s\|{0, 1, 2} ∪ s\|{1, 2, 3} | 成立 |
| 4 | `germ` | stalk | T4-germ-1a | germₓ(s\|{0, 1, 2}) = germₓ(s\|{0, 1, 2, 3}) | 成立 |
| 5 | `sheafify` | sheafify | T4-sheaf-1b | η(1\|{0, 1}) = η(1)\|{0, 1} | 成立 |
| 6 | `pullback` | geom | T4-geo-pull-1 | i*F({0, 1}) → i*F({0}), A={0, 1, 2} | 成立 |
| 7 | `pushforward` | geom | T4-geo-push-1 | i₊F({0, 1, 2, 3}) → i₊F({0, 1, 2}), A={0, 1, 2} | 成立 |
| 8 | `cellular` | cellular | T4-cell-1 | δ¹∘δ⁰ = 0 on △ | 成立 |
| 9 | `laplacian` | laplacian | T4-lap-1 | ⟨x, Lx⟩ = ‖δx‖² + ‖δᵀx‖² | 成立 |
| 10 | `cech` | cech | T4-cech-1..2 | Ȟ⁰(𝒰), \|𝒰\|=2, \|X\|=4 | 成立 |
| 11 | `vorobev` | vorobev | T4-vorobev-1a | ∃ join tree over 2 contexts | 成立 |
| 12 | `ci` | ci | T4-ci-1 | IPFP(2 margs → Δ(2^3)) ×50 | 成立 |
| 13 | `maxent` | ci | T4-maxent-1 | H(p*) ≥ H(q), 同 3 個邊緣 | 成立 |
| 14 | `behaviour` | behaviour | T4-behav-1 | B[1,5] → B[2,4] → B[3,3] on 0..<6 | 成立 |
| 15 | `bsr`* | perf4 | T4-pf-1 | BSR(4×4 / 2)·x | 成立 |
| 16 | `dirty`* | perf4 | T4-pf-2 | v0 ← 2, \|V\|=3 | 成立 |
| 17 | `zview`* | perf4 | T4-pf-3 | v[1:+2] | 成立 |
| 18 | `chord` | chordal | T4-ch-1..2 | G ⊆ chordal(G), \|V\|=4 | 成立 |
| 19 | `jtree` | junction | T4-jt-1..4 | jtree(G), \|V\|=3 | 成立 |
| 20 | `hyper` | hypergraph | T4-hg-1..4 | H=(3, 2) | 成立 |
| 21 | `coglue` | cosheaf | T4-coh-1..3 | Z⁻¹·∏φₑ, H=(3, 2) | 成立 |
| 22 | `ntf_section` | ntf_section | T-ntf-sec-1..3 | res(glue(3→4))\|1, λ=0, δ=0 | 成立 |

### 範疇5 操作元（`ops/`） · 19 種

| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |
|---|---|---|---|---|---|
| 1 | `typed` | typed | T5-typed-1 | (3→2 ⊗ 2→4) ∘ (2→3 ⊗ 2→2) | 成立 |
| 2 | `circuit` | circuit | T5-circuit-3 | ⟦(([3→2] ∘ (id3 ∘ [2→3])) ⊗ Tr2σ2,2)⟧ | 成立 |
| 3 | `opalg` | opalg | T5-opalg-1 | ∏ₖPₖ ∈ Stoch, k=2 | 成立 |
| 4 | `trace` | traced | T5-trace-1 | Tr3(σ) = id3 | 成立 |
| 5 | `poly` | poly | T5-poly-1 | y^2 + y^1 | 成立 |
| 6 | `dynorg` | dynorg | T5-dynorg-2 | (g∘f)₊ = g₊∘f₊ : 3 ↪ 4 ↪ 5 | 成立 |
| 7 | `odsys` | odsys | T5-odsys-1 | ⟨1→1; x1⟩ ∘ ⟨1→1; x1⟩ ∘ ⟨1→1; x1⟩ | 成立 |
| 8 | `flow` | tangent | T5-flow-1 | e^0.3M · e^0.5M = e^0.8M, M : 2×2 | 成立 |
| 9 | `dyncat` | dyncat | T5-dyncat-2 | (S₂⊗T₂)∘(S₁⊗T₁), 2⊗2 | 成立 |
| 10 | `bisim` | bisim | T5-bisim-1..2 | S/∼, \|S\|=4 | 成立 |
| 11 | `sds` | sds | T5-sds-1 | P^5 = P^2·P^3, P : 2→2 | 成立 |
| 12 | `behav` | behavior | T5-behav-1 | B(id2)(u) = u, T=2 | 成立 |
| 13 | `sram`* | perf5 | T5-sram-1 | pin1 / 2, \|trace\|=5 | 成立 |
| 14 | `fuse`* | perf5 | T5-fuse-1 | map(g∘f) = map g ∘ map f, \|probe\|=4 | 成立 |
| 15 | `tile`* | perf5 | T5-tile-1 | A·B / 2×2 | 成立 |
| 16 | `pim`* | perf5 | T5-pim-1 | Σx = Σ_{b<2} Σ x_b | 成立 |
| 17 | `coarsen` | coarsen | T5-qc-1..2 | ‖KP − PḠ‖ ≤ 1e-9, 4 ↠ 2 | 成立 |
| 18 | `colgen` | colgen | T-cg-1 | min c·x : Ax = b, x ≥ 0, A : 2×3 | 成立 |
| 19 | `ntf_sched`* | ntf_sched | T-ntf-sch-1 | V128(K·QᵀQ) / 2, K : 4→4 | 成立 |

合計 103 種：83 種高階、20 種底層（標 `*`）。


## 二、檔案地圖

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
| `notation.mbt` / `refined.mbt` / `edsl.mbt` | eDSL 底座（`Notation`、`Syntax`、`Sign`、`Verdict`、`Sheet`）；精化型別（`Stoch`、`Law`、`Vars`）；範疇1 的 21 種語法 |
| `rewrite.mbt` / `zerocopy.mbt` | `Expr` 語法樹、運算子、型別推導與圖重寫；zero-copy 緩衝與結構遷移（zcast/zslide/zwire） |
| `envelope.mbt` | 範疇間的中立載荷：`Cat`、`Port`、`Layout`、`Envelope`，以及主序乘積編碼 `prod_encode`/`prod_decode` |
| `linalg.mbt` | 第一同構定理（RREF 分解）與三特化：正交（Gram–Schmidt）、對偶（伴隨）、商（quot_compress） |
| `optics/ntf.mbt` | **神經張量融合層**（修訂二版由範疇1 搬至範疇2）：自由能譜駐點／奇異值自動補全／正交投影儲存／容量、TT bond 選擇、三演算法（A1 正交、A2 對偶、A3 商）、V128 f64x2 FMA 底層（T-ntf-1..10） |
| `optics/ntf_lens.mbt` | 融合層之雙向光學：get（讀出座標）／put（自由能收縮寫回）＋ put-get 律（T-ntf-lens-1..2） |
| `fep/ntf_free.mbt` | 融合層對偶空間自由能步：E = K−T、PE = P·E、最優步長（T-ntf-free-1..3，委派範疇2 `optics`） |
| `sheaf/ntf_section.mbt` | 部分張量截面黏合：遮罩截面、層座標限制、容量單調（T-ntf-sec-1..3） |
| `ops/ntf_sched.mbt` | 融合投影排程與硬體加速：Tile 分塊 + V128 FMA、lane 覆蓋、工作集（T-ntf-sch-1..3） |
| `optics/ntf_tail.mbt` | **幾何尾巴**：`GeoTail`、`geo_energy`/`geo_rho_closed`/`geo_rho_bisect`（守恆二分）、下溢截斷 `geo_tail_len`/`geo_tail_values`、幾何餘項界 `geo_trunc_bound`、`ntf_fuse_geo`、`geo_orthogonality_residual`（T-ntf-tail-1..4） |
| `optics/ntf_tcore.mbt` | **tcore 打包·雙緩衝·不物化**：`TCore` 佈局 `[σ][u][q]`、`TCore::TCore`/`tcore_active`/`tcore_swap`/`tcore_stage_sigma`、`dot_range_v128`（FMA 單一真實來源）、`tcore_quad`/`tcore_energy`、搬運流量比、`tcore_flush_underflow`（T-ntf-tcore-1..4） |
| `optics/ntf_slave.mbt` | **快慢奴役**：`SlaveSys`、`slave_step`/`slave_run`（快 f 追 s、慢 s 追 a、序參數 i<r）、Lyapunov 違反量、絕熱界、吸引流形殘差、`slave_from_layer`（T-ntf-2ts-1..5） |
| `lm/pause.mbt` | 預訓練暫停閘（單一開關）：`pretrain_paused`／理由／替代入口（T-lm-pause-1..2） |
| `causal.mbt` | 干預截斷（圖手術/CPD 衰減）與反事實孿生圖（共享外生逆 CDF、do 查詢） |
| `optics/action.mbt` / `pdouble.mbt` / `optic.mbt` | 範疇2：作用範疇、參數化雙範疇、雙向光學合成 |
| `optics/coend.mbt` / `residual.mbt` / `tambara.mbt` / `six.mbt` | 餘端與雙自然性、上下文記憶、坦巴拉模組、纖維光學族 |
| `optics/groth.mbt` / `blex.mbt` / `bvar.mbt` / `popt.mbt` | 格羅滕迪克構造、精確/變分貝氏透鏡、參數化光學 |
| `optics/fb.mbt` / `dynamic.mbt` / `perf.mbt` | 散度反饋、動態透鏡、Cache/DMA/雙緩衝三件套 |
| `optics/edsl.mbt` / `edsl_ntf.mbt` | 範疇2 的 23 種語法（後者為 6 種神經張量語法與 `FreeEnergy`） |
| `fep/vfe.mbt` / `surprise.mbt` / `precision.mbt` | 自由能下界、驚奇度、精度加權誤差 |
| `fep/policy.mbt` / `fisher.mbt` | 預期自由能與價值、費雪自然梯度 |
| `fep/ness.mbt` / `fp.mbt` / `motion.mbt` | 非平衡穩態、Fokker–Planck/亥姆霍茲、廣義運動座標 |
| `fep/sync.mbt` / `pc.mbt` / `bethe.mbt` | 同步映射、預測編碼、貝特/菊池自由能 |
| `fep/perf.mbt` / `edsl.mbt` | scratch/查表/半存儲三底層；範疇3 的 18 種語法 |
| `sheaf/order.mbt` / `section.mbt` / `site.mbt` | 偏序態射、函式層截面、景（J1/J2/J3 公理） |
| `sheaf/descent.mbt` / `stalk.mbt` / `sheafify.mbt` | 下降黏合、莖與芽、層化函子 |
| `sheaf/geom.mbt` / `cellular.mbt` / `laplacian.mbt` | 拉回/前推、胞腔層與上邊界、層拉普拉斯 |
| `sheaf/cech.mbt` / `vorobev.mbt` / `ci.mbt` / `behaviour.mbt` | 切赫上同調、沃羅比約夫、IPFP/最大熵、行為層 |
| `sheaf/chordal.mbt` / `junction.mbt` / `hypergraph.mbt` / `cosheaf.mbt` | 弦圖（MCS/PEO/三角化/極大團）、團樹與變數消去、超圖（primal/對偶/α-非循環）、超圖餘層黏合 |
| `sheaf/perf4.mbt` / `edsl.mbt` | BSR/髒擴散/視圖三底層；範疇4 的 22 種語法 |
| `ops/typed.mbt` / `circuit.mbt` / `opalg.mbt` / `traced.mbt` | 有型操作元與對稱、線路圖、操作元代數、跡么半範疇 |
| `ops/poly.mbt` / `dynorg.mbt` / `odsys.mbt` | 多項式函子、動態組織、開放動力系統（介面餘代數） |
| `ops/tangent.mbt` / `dyncat.mbt` / `bisim.mbt` | 切叢與廣義座標流、動力系統雙範疇、互模擬與半共軛 |
| `ops/sds.mbt` / `behavior.mbt` | 隨機動力系統（CK/遍歷）、行為函子 |
| `ops/coarsen.mbt` | 有界損失商圖壓縮（粗粒化缺陷、同態精確、函子性界）＋三空間特化 |
| `ops/prim.mbt` / `perf5.mbt` / `edsl.mbt` | 共用原語；SRAM/融合/Tile/PIM 四底層；範疇5 的 19 種語法 |
| `cmd/main/main.mbt` | **定理報告**（242 項，與測試 ID 一一對應） |
| `cmd/catalog/main.mbt` | 本檔 §1 的產生器：走訪五個 `gallery()`，逐一裁決後印成 Markdown |
| `optics/iface.mbt` 等四檔 | 各範疇原生型別與 `Envelope` 的互轉（`iface_glue`↔`iface_release`；根套件的在 `envelope.mbt`） |
| `pipe/pipeline.mbt` / `layers.mbt` | 雙向管線 `Route`（路徑描述值，`+` 串接、`run` 執行）；46 層表與結構契約 |
| `attn/attn.mbt` | 注意力五格 |
| `lm/norm.mbt` | ①文字正規化器＋②預分詞（詞/標點/空白三類 piece） |
| `lm/bpe.mbt` | ③BPE＋字元：詞表、合併規則/分數表、分詞器 |
| `lm/embed.mbt` | ④詞嵌入：Arena 上的 V×d 視圖（Kernel 1×d / ZView） |
| `lm/head.mbt` | ⑤輸出投影：計數似然＋嶺迴歸投影＋`LogTab` 對數機率 |
| `lm/head2.mbt` | ⑤′投影頭（第四輪）：截斷嶺迴歸＋自然梯度校準（sypack×CG；`cg_packed` 與線上快權重共用） |
| `lm/state.mbt` | ⑦多詞上下文狀態：leaky 雙層×OpenSys 串聯×BSR 稀疏（StateDyn） |
| `lm/decode.mbt` | ⑥解碼器：EFE 動作選擇＋Kernel 採樣＋一致性自檢 |
| `lm/ssm.mbt` / `think.mbt` / `online.mbt` | ⑧驚奇度門控 SSM×槽庫；⑨`<think>` 主動推理閉環；⑩推理期線上自然梯度 |
| `lm/bpe_big.mbt` / `pretrain5.mbt` | ⑪增量 BPE 訓練；⑫第五輪預訓練管線（受暫停閘控制） |
| `lm/factor_embed.mbt` / `ecache.mbt` / `ce_train.mbt` | 因子化嵌入與綁定輸出頭；E_cache 與有序融合；可微 CE 訓練步 |
| `lm/grammar.mbt` / `inject.mbt` / `trace.mbt` | 語法硬遮罩；段落編碼器與 `inject_segment`；憑證鏈 `trace_verify` |
| `lm/budget.mbt` / `sha256.mbt` | 呈現量與側流上限；SHA-256 指紋 |
| `lm/hctx.mbt` 與 `optics`、`fep`、`sheaf` 之 `hctx.mbt` | 層級上下文定理 T-hctx-* / T-lkri-* 的檢查函式 |
| `lm/corpus/corpus.mbt` | 語料 I/O（授權受限，只有 `lm/` 內部工具可用） |
| `lm/pretrain.mbt` | 預訓練管線：PPMI 嵌入→k-means 狀態→gate→head→NLL 評估 |
| `lm/sample_text.mbt` | 測試用確定性文字生成器（30 句） |
| `lm/demo/main.mbt` | LM 示範程式（`@@HEADER/@@PRETRAIN/@@VAL/@@SAMPLE/@@GEN`） |
| `lm/README.md` | LM 層設計文件（六模組、自檢不變量、失敗與權衡） |
| `world/` | 模型世界×四機制（第二輪任務）：`world.mbt` 生成環境、`model.mbt` θ/毯/反事實、`efe.mbt` EFE/列生成、`audit.mbt` 審計、`main.mbt` 460-tick 主迴圈 |
| `probe/` | 診斷工具：重現 world RNG 流各階段統計量 |
| `docs/theory.md` / `docs/edsl.md` | 數學結構、定理清單與編碼約定；eDSL 設計規格 |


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

## 四、測試目錄（548 條）

| 後端 | 數量 | 備註 |
|---|---|---|
| wasm / native | 548 / 548 | `moonc v1.0.0-rc3` 下四目標 debug + release 均全數通過（含 native `panic` 測試） |
| wasm-gc / js | 544 / 544 | 少 4：3 條 corpus async-IO ＋ 1 條 corpus whitebox 為 wasm+native only |

- 命名：**test id = 定理 id**（`T-lm-norm-1`、`T-kp-6`…）；新增測試沿用。
- 分層：黑盒 `*_test.mbt`（走公開 API、共享 `close*` 輔助）、白盒 `*_wbtest.mbt`
  （內部不變量）、定理報告 `cmd/main`（同 id 獨立實例）。
- 測試輔助（各套件一份）：`check_close`/`check_kernel`（根）、`check_close2`/`check_kernel2`（optics）、
  `close3`（fep）、`close4`（sheaf）、`close5`（ops）。
- 恆真永綠審查：斷言須可證偽（獨立路徑計算、負見證、實測量測），見 README「測試與驗證策略」。
