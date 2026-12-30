# 目錄（catalog）— eDSL · 檔案 · 定理 · 測試

> 本檔是**深度目錄**：給需要查表的讀者。入門從 [README.md](../README.md) 開始；
> 數學正文見 [theory.md](theory.md)；記號約定見 [notation.md](notation.md)。
> 計數基準（2026-12-30）：eDSL **133** 種、cmd 定理 **213** 項、測試 **493** 條
> （四後端相同）。

## 一、eDSL 語法目錄（133 種）

設計規格（參數、描述值、trait、運算子的決策表）見 [edsl.md](edsl.md)。
名稱標 `*` 者為底層語法；「主張」欄是產生當下對範例集逐一裁決的結果。

<!-- 以下由 `moon run cmd/catalog` 產生，請勿手改 -->

### 範疇1 馬可夫範疇（`markov/`） · 19 種

| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |
|---|---|---|---|---|---|
| 1 | `dagger` | bayes | T-bayes-1..4 | (2⇝4)† \| Δ2 | 成立 |
| 2 | `dis` | conditional | T-dis-1..3 | 2⇝4 = g·h, \|Z\|=2 | 成立 |
| 3 | `ae` | ae | T-ae-1..4 | 2⇝4 =_μ 2⇝4, μ : Δ2 | 成立 |
| 4 | `glue` | presheaf | T-pf-2,3 | {1} ⟵ {0} ⟶ {2} | 成立 |
| 5 | `query` | blanket | T-ca-1..3 | 0 ⫫ 2 ∣ {1} | 成立 |
| 6 | `order` | blackwell | T-bl-1..5 | 2⇝4 ⪯ 2⇝2 | 成立 |
| 7 | `indep` | kproduct | T-kp-1..4 | Δ2 ⊗ Δ3 | 成立 |
| 8 | `lift` | param | T-par-1..4 | 2⇝2 ⋉ Δ2 | 成立 |
| 9 | `fiberwise` | indexed | T-idx-1 | [2→4] ∘ᵢ [2→2] | 成立 |
| 10 | `lens` | indexed | T-lens-1..3 | lens(get 6→3, put 18→6) | 成立 |
| 11 | `evolve` | coalgebra | T-co-1..3 | (2⇝4)^3 | 成立 |
| 12 | `det` | det | T-det-1..4 | x ↦ [0, 1, 1]_2 | 成立 |
| 13 | `reblanket` | blanket | T-ca-4..6 | MB(2; G + 2→3) | 成立 |
| 14 | `migrate` | markov | T-zc-4 | k[1:+2, 1:+2] | 成立 |
| 15 | `twin` | causal | T-cf-1..4 | P(V, V′ \| do({0}=1, {}=0)) | 成立 |
| 16 | `counter` | causal | T-cf-4..6 | P(x2′ \| do(x0=1), x2=0), w≤20 | 成立 |
| 17 | `zdd` | zdd | T-zdd-1..10 | (F2 ∪ F1) ⊆ 2^3 | 成立 |
| 18 | `rules` | logic | T-lg-1..4 | P(x \| 2 rules), \|x\|=4 | 成立 |
| 19 | `cfactor` | ccfactor | T-cc-1..8 | P(v) = ∏ Q_S, \|V\|=2/2 | 成立 |

### 範疇2 雙向光學（`optics/`） · 18 種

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
| 15 | `ntf_lens` | ntf_lens | T-ntf-lens-1..2 | put∘get : 4→4 via 2→4, λ=0, δ=0 | 成立 |
| 16 | `ntf_fill` | ntf | T-ntf-1..5 | fuse(4→4; λ=0, δ=0) | 成立 |
| 17 | `ntf_project` | ntf | T-ntf-3..4 | K·QᵀQ, rank ≤ 2, K : 4→4 | 成立 |
| 18 | `ntf_tail` | ntf_tail | T-ntf-tail-1..4 | σ̂ = 1·σ_r·ρʲ, λ=0, δ=0.05 | 成立 |

### 範疇3 自由能（`fep/`） · 15 種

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
| 14 | `ntf_free` | ntf_free | T-ntf-free-1..3 | T ← T + η*·(K−T)QᵀQ, K : 4→4 | 成立 |
| 15 | `ntf_slave` | optics/ntf_slave | T-ntf-2ts-1..5 | ḟ=50(a−f)−5(f−s), ṡ=0.5(f−s), r=2/4 | 成立 |

### 範疇4 層論（`sheaf/`） · 21 種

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
| 12 | `diffuse` | diffusion | T4-dif-1..5 | ẋ = −δᵀΓ(δx − b), 3 links | 成立 |
| 13 | `contexts` | vorobev | T4-vorobev-2..4 | ∃p ∀C : p\|_C = μ_C, 3 contexts | 成立 |
| 14 | `ci` | ci | T4-ci-1..2 | IPFP(2 margs → Δ(2^3)) ×50 | 成立 |
| 15 | `maxent` | ci | T4-maxent-1 | H(p*) ≥ H(q), 同 3 個邊緣 | 成立 |
| 16 | `behaviour` | behaviour | T4-behav-1 | B[1,5] → B[2,4] → B[3,3] on 0..<6 | 成立 |
| 17 | `chord` | chordal | T4-ch-1..2 | G ⊆ chordal(G), \|V\|=4 | 成立 |
| 18 | `jtree` | junction | T4-jt-1..4 | jtree(G), \|V\|=3 | 成立 |
| 19 | `hyper` | hypergraph | T4-hg-1..4 | H=(3, 2) | 成立 |
| 20 | `coglue` | cosheaf | T4-coh-1..3 | Z⁻¹·∏φₑ, H=(3, 2) | 成立 |
| 21 | `ntf_section` | ntf_section | T-ntf-sec-1..3 | res(glue(3→4))\|1, λ=0, δ=0 | 成立 |

### 範疇5 操作元（`ops/`） · 14 種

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
| 13 | `coarsen` | coarsen | T5-qc-1..2 | ‖KP − PḠ‖ ≤ 1e-9, 4 ↠ 2 | 成立 |
| 14 | `colgen` | colgen | T-cg-1 | min c·x : Ax = b, x ≥ 0, A : 2×3 | 成立 |

### 跨範疇黏合（`glue/`） · 26 種

| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |
|---|---|---|---|---|---|
| 1 | `glue[1,2]` | glue | T-glue-2 | ⟨1 ⊞ 2⟩ | 成立 |
| 2 | `glue[1,3]` | glue | T-glue-2 | ⟨1 ⊞ 3⟩ | 成立 |
| 3 | `glue[2,3]` | glue | T-glue-2 | ⟨2 ⊞ 3⟩ | 成立 |
| 4 | `glue[1,4]` | glue | T-glue-2 | ⟨1 ⊞ 4⟩ | 成立 |
| 5 | `glue[2,4]` | glue | T-glue-2 | ⟨2 ⊞ 4⟩ | 成立 |
| 6 | `glue[3,4]` | glue | T-glue-2 | ⟨3 ⊞ 4⟩ | 成立 |
| 7 | `glue[1,5]` | glue | T-glue-2 | ⟨1 ⊞ 5⟩ | 成立 |
| 8 | `glue[2,5]` | glue | T-glue-2 | ⟨2 ⊞ 5⟩ | 成立 |
| 9 | `glue[3,5]` | glue | T-glue-2 | ⟨3 ⊞ 5⟩ | 成立 |
| 10 | `glue[4,5]` | glue | T-glue-2 | ⟨4 ⊞ 5⟩ | 成立 |
| 11 | `glue[1,2,3]` | glue | T-glue-3 | ⟨1 ⊞ 2 ⊞ 3⟩ | 成立 |
| 12 | `glue[1,2,4]` | glue | T-glue-3 | ⟨1 ⊞ 2 ⊞ 4⟩ | 成立 |
| 13 | `glue[1,3,4]` | glue | T-glue-3 | ⟨1 ⊞ 3 ⊞ 4⟩ | 成立 |
| 14 | `glue[2,3,4]` | glue | T-glue-3 | ⟨2 ⊞ 3 ⊞ 4⟩ | 成立 |
| 15 | `glue[1,2,5]` | glue | T-glue-3 | ⟨1 ⊞ 2 ⊞ 5⟩ | 成立 |
| 16 | `glue[1,3,5]` | glue | T-glue-3 | ⟨1 ⊞ 3 ⊞ 5⟩ | 成立 |
| 17 | `glue[2,3,5]` | glue | T-glue-3 | ⟨2 ⊞ 3 ⊞ 5⟩ | 成立 |
| 18 | `glue[1,4,5]` | glue | T-glue-3 | ⟨1 ⊞ 4 ⊞ 5⟩ | 成立 |
| 19 | `glue[2,4,5]` | glue | T-glue-3 | ⟨2 ⊞ 4 ⊞ 5⟩ | 成立 |
| 20 | `glue[3,4,5]` | glue | T-glue-3 | ⟨3 ⊞ 4 ⊞ 5⟩ | 成立 |
| 21 | `glue[1,2,3,4]` | glue | T-glue-4 | ⟨1 ⊞ 2 ⊞ 3 ⊞ 4⟩ | 成立 |
| 22 | `glue[1,2,3,5]` | glue | T-glue-4 | ⟨1 ⊞ 2 ⊞ 3 ⊞ 5⟩ | 成立 |
| 23 | `glue[1,2,4,5]` | glue | T-glue-4 | ⟨1 ⊞ 2 ⊞ 4 ⊞ 5⟩ | 成立 |
| 24 | `glue[1,3,4,5]` | glue | T-glue-4 | ⟨1 ⊞ 3 ⊞ 4 ⊞ 5⟩ | 成立 |
| 25 | `glue[2,3,4,5]` | glue | T-glue-4 | ⟨2 ⊞ 3 ⊞ 4 ⊞ 5⟩ | 成立 |
| 26 | `glue[1,2,3,4,5]` | glue | T-glue-5 | ⟨1 ⊞ 2 ⊞ 3 ⊞ 4 ⊞ 5⟩ | 成立 |

### 底層（`edsl_low/`） · 20 種

| # | 語法 | 模組 | 定理 | 記號（範例集） | 主張 |
|---|---|---|---|---|---|
| 1 | `rewrite`* | rewrite | T-rw-1..3 | ⟦(id4 ∘ 3→4)⟧ | 成立 |
| 2 | `view`* | zerocopy | T-zc-1..3 | k[1, ·] | 成立 |
| 3 | `reinterpret`* | zerocopy | T-zc-4 | k ⇒ 3×4 | 成立 |
| 4 | `zshare`* | envelope | T-zc-5 | markov@cat1 ⇄ [0:] | 成立 |
| 5 | `cl`* | cache | T2-pf-1 | walk(4) / line 2 × LRU 2 | 成立 |
| 6 | `dma`* | cache | T2-pf-2 | src[1:+6] ⇢ staging 4 | 成立 |
| 7 | `db`* | cache | T2-pf-3 | front ⇄ back [3] | 成立 |
| 8 | `ntf_pack`* | fma | T-ntf-9 | K·QᵀQ / 4×4, K : 4→4 | 成立 |
| 9 | `ntf_tcore`* | tcore | T-ntf-tcore-1..4 | xᵀ(U·Σ·Q)y, 4×4, bond 2 | 成立 |
| 10 | `scratch`* | table | T3-pf-1 | y += 0.5·x | 成立 |
| 11 | `logtab`* | table | T3-pf-2 | ln on [1, 2] / 64 | 成立 |
| 12 | `sypack`* | table | T3-pf-3 | Sym(2)·x | 成立 |
| 13 | `bsr`* | sparse | T4-pf-1 | BSR(4×4 / 2)·x | 成立 |
| 14 | `dirty`* | sparse | T4-pf-2 | v0 ← 2, \|V\|=3 | 成立 |
| 15 | `zview`* | sparse | T4-pf-3 | v[1:+2] | 成立 |
| 16 | `sram`* | tile | T5-sram-1 | pin1 / 2, \|trace\|=5 | 成立 |
| 17 | `fuse`* | tile | T5-fuse-1 | map(g∘f) = map g ∘ map f, \|probe\|=4 | 成立 |
| 18 | `tile`* | tile | T5-tile-1 | A·B / 2×2 | 成立 |
| 19 | `pim`* | tile | T5-pim-1 | Σx = Σ_{b<2} Σ x_b | 成立 |
| 20 | `ntf_sched`* | fma | T-ntf-sch-1 | V128(K·QᵀQ) / 2, K : 4→4 | 成立 |

合計 133 種：113 種高階、20 種底層（標 `*`）。

## 二、檔案地圖

### `markov/` 範疇1（只依賴 core）

| 檔案 | 內容 |
|------|------|
| `markov.mbt` / `standard.mbt` | 公理層：`Kernel`、張量、交換、重括號、全套 `law_*`、`max_err`；公理總檢與線路圖求值 |
| `det.mbt` / `conditional.mbt` / `bayes.mbt` / `ae.mbt` | 確定性態射、解體重建、貝氏恆等式與匕首、幾乎處等 |
| `kproduct.mbt` | 乘積、邊緣、KL、互資訊、條件互資訊（緊密 rank 打包） |
| `linalg.mbt` | 第一同構定理 `first_iso`（RREF 分解）與正交、對偶、商三特化 |
| `param.mbt` / `indexed.mbt` / `coalgebra.mbt` | 參數族；狀態索引範疇與貝氏透鏡；隨機餘代數與熵率 |
| `presheaf.mbt` / `blanket.mbt` | 邊緣預層與 CI 點黏合；因果馬可夫毯、d-分離、`Dag`、稠密 `bn_joint` |
| `potential.mbt` | **因式化推論**：`Potential`、`sum_product`（變數消去；超寬時給夾住真值的上下界 `Interval`）、連結樹、團覆蓋（T-ve-1..4） |
| `farkas.mbt` | **二擇一、最小衝突核與最省修復**：`farkas` 回傳可行解或無解憑證；`conflict_core`、`cheapest_repair`（T-fk-1..3） |
| `causal.mbt` | 圖手術、孿生圖；`cf_query` 以同一函式回答觀測、介入、反事實，不展開聯合表（T-cf-1..6） |
| `ccfactor.mbt` | c-component 分解；`c_factor` 只消去潛在祖先（T-cc-1..8） |
| `blackwell.mbt` | 布萊克威爾序的完整判定：粗化核或決策問題憑證（T-bl-1..5） |
| `zdd.mbt` | 零抑制決策圖：雜湊唯一表、記憶化集合代數、計數、加權計數、一次掃描得全部邊際、極小碰集 `zdd_blocker` 與最省成員（T-zdd-1..10） |
| `logic.mbt` | 命題規則：編譯成決策圖或勢表、`rule_conflict`、`rule_repair`、`wmc_posterior`（T-lg-1..4、T-zdd-5） |
| `notation.mbt` / `refined.mbt` / `edsl.mbt` | eDSL 底座（`Notation`、`Syntax`、`Sign`、`Cat`、`Verdict`、`Sheet`）；精化型別（`Stoch`、`Law`、`Vars`）；19 種語法 |

### `edsl_low/` 底層（只依賴 `markov` 與 core）

| 檔案 | 內容 |
|------|------|
| `rewrite.mbt` / `zerocopy.mbt` | `Expr` 語法樹、型別推導與圖重寫；零拷貝視圖 `ZView`、`zcast`、`zslide`、`zwire` |
| `encoding.mbt` | 編碼標籤、多維步長 `Strided`、競技場 `Arena`、雙生序 `TwinSeq` |
| `envelope.mbt` | 範疇間的中立載荷：`Port`、`Layout`、`Envelope`、主序乘積編碼 |
| `cache.mbt` / `table.mbt` / `sparse.mbt` / `tile.mbt` | Cache、DMA、雙緩衝；scratch、對數查表、半存儲；BSR、髒擴散、視圖；SRAM、融合、分塊、PIM |
| `fma.mbt` / `tcore.mbt` | V128 融合乘加內積、分塊投影與排程；`TCore` 打包、雙緩衝、不物化二次型、補空間殘餘 |
| `flat.mbt` / `ldl.mbt` | 平面列主序矩陣原語；稀疏對稱正定矩陣的 LDLᵀ 直接解（T-low-ldl-1、2） |
| `edsl.mbt` | 20 種底層語法 |

### `optics/` 範疇2

| 檔案 | 內容 |
|------|------|
| `action.mbt` / `pdouble.mbt` / `optic.mbt` | 作用範疇、參數化雙範疇、雙向光學合成 |
| `coend.mbt` / `residual.mbt` / `tambara.mbt` / `six.mbt` | 餘端與雙自然性、上下文記憶、坦巴拉模組、纖維光學族 |
| `groth.mbt` / `blex.mbt` / `bvar.mbt` / `popt.mbt` | 格羅滕迪克構造、精確與變分貝氏透鏡、參數化光學 |
| `fb.mbt` / `dynamic.mbt` | 散度反饋、動態透鏡 |
| `ntf.mbt` | **神經張量融合層**：強凸自由能譜、等變補全（方向不補、能量記入預算）、投影儲存、bond 選擇、三演算法（T-ntf-1..10） |
| `ntf_tail.mbt` | 幾何尾巴：守恆的無方向譜包絡 `GeoTail`（T-ntf-tail-1..5） |
| `ntf_slave.mbt` | 快學慢存：`SlaveSys` 的精確流與 Lyapunov 速率（T-ntf-2ts-1..5） |
| `ntf_lens.mbt` | 融合層的 get／put（T-ntf-lens-1、2） |
| `edsl.mbt` / `edsl_ntf.mbt` | 18 種語法（後者為 4 種神經張量語法與 `FreeEnergy`） |

### `fep/` 範疇3

| 檔案 | 內容 |
|------|------|
| `vfe.mbt` / `surprise.mbt` / `precision.mbt` | 自由能下界、驚奇度、精度加權誤差 |
| `policy.mbt` / `fisher.mbt` | 預期自由能與價值、費雪自然梯度 |
| `ness.mbt` / `fp.mbt` / `motion.mbt` | 非平衡穩態、Fokker–Planck／亥姆霍茲、廣義運動座標 |
| `sync.mbt` / `pc.mbt` / `bethe.mbt` | 同步映射、預測編碼、貝特自由能 |
| `ntf_free.mbt` / `edsl.mbt` | 融合層的對偶自由能步（T-ntf-free-1..3）；15 種語法 |

### `sheaf/` 範疇4

| 檔案 | 內容 |
|------|------|
| `order.mbt` / `section.mbt` / `site.mbt` | 偏序態射、函式層截面、景（J1／J2／J3） |
| `descent.mbt` / `stalk.mbt` / `sheafify.mbt` / `geom.mbt` | 下降黏合、莖與芽、層化、拉回與前推 |
| `cellular.mbt` / `laplacian.mbt` / `cech.mbt` | 胞腔層與上邊界、層拉普拉斯、切赫上同調 |
| `diffusion.mbt` | **任意圖上的精度加權層擴散**：`GraphSheaf`、`Link`、能量、極限、障礙憑證、最小衝突核與最省修復（T4-dif-1..5） |
| `vorobev.mbt` | **聯合分佈的存在判定**：`glue_marginals`、`bell_violation`、`conflict_contexts`、`repair_contexts`（T4-vorobev-1..4） |
| `ci.mbt` / `behaviour.mbt` | 因子化 IPFP 與最大熵 `Gibbs`、時間區間行為層 |
| `chordal.mbt` / `junction.mbt` / `hypergraph.mbt` / `cosheaf.mbt` | 弦圖與極大團、團樹、超圖、餘層黏合 |
| `ntf_section.mbt` / `edsl.mbt` | 部分張量的截面黏合（T-ntf-sec-1..3）；21 種語法 |

### `ops/` 範疇5

| 檔案 | 內容 |
|------|------|
| `typed.mbt` / `circuit.mbt` / `opalg.mbt` / `traced.mbt` | 有型操作元與對稱、線路圖、操作元代數、跡么半範疇 |
| `poly.mbt` / `dynorg.mbt` / `odsys.mbt` | 多項式函子、動態組織、開放動力系統 |
| `tangent.mbt` / `dyncat.mbt` / `bisim.mbt` | 切叢與廣義座標流、動力系統雙範疇、互模擬與半共軛 |
| `sds.mbt` / `behavior.mbt` | 隨機動力系統（CK／遍歷）、行為函子 |
| `coarsen.mbt` / `colgen.mbt` | 有界損失商圖壓縮；列生成（revised simplex 與對偶憑證） |
| `prim.mbt` / `edsl.mbt` | `OperadMorphism` 與 `dist_step`（平面原語引自 `edsl_low`）；14 種語法 |
| `iface.mbt` | 範疇5 中立載荷：`TypedOp` ↔ `Envelope`（`Dense(inn, out)`、`In(Ops)`）與 `iface_roundtrip_residual` 零拷貝往返 |

### `glue/` 跨範疇黏合

| 檔案 | 內容 |
|------|------|
| `component.mbt` | 五範疇局部截面 `Component`：共同邊界先驗與各範疇原生不變量（`Stoch`、`Ctx`、`VarFree::prior`＋VFE、`glue_marginals`／`bell_violation`／`ipfp_marginal_residual`、`TypedOp` 非單位函子性）經 `Envelope` 投影；退化補丁／先驗失配／維度不合皆明確拒絕 |
| `glue.mbt` | `Glue` 描述值與執行層：`fiber_strides`／`marginal_patch` 單一實作、`glue_joint`、交集／原生／歸一／限制復原殘差、`patch`、`project`、`coherence_residual`、`Notation`／`Syntax` |
| `edsl.mbt` | 校驗過的 `glue_of`、`glue_of_mask`、26 個具名入口 `glue_1_2`…`glue_1_2_3_4_5`、`all_masks`、`gallery()` |
| `glue_test.mbt` | 六條測試：Envelope 往返、26 語法、逐格乘積公式、跨 arity 協調律、可證偽負見證、具名入口 |

### 其他

| 檔案 | 內容 |
|------|------|
| `cmd/main` | **定理報告**：每條是與測試不同的獨立實例；有失敗即非零退出 |
| `cmd/catalog` | 本檔 §1 的產生器：走訪六個 `gallery()`，逐一裁決後印成 Markdown；有主張不成立即非零退出 |
| `{optics,fep,sheaf,ops}/iface.mbt` | 各範疇原生型別與 `Envelope` 的互轉（範疇1 的在 `edsl_low/envelope.mbt`） |
| `{optics,fep,sheaf}/hctx.mbt` | 層級上下文定理 T-hctx-2..10 的檢查函式 |


## 三、定理目錄（`cmd/main` 213 項）

以 `moon run cmd/main` 執行，逐條印 ✓／✗，末行為合計；有任何一條不成立即以非零狀態結束。
內容分 **15 個分區**（`id: "——"` 的標題列，不計入定理數）。報告的 id 是定理編號或族名
（如 `T-kp-1`、`T3-ness`），與測試是同一族定理的獨立實例，不保證逐一同名。

### 3.1 分區與 id 域

| 分區 | 項數 | id 域 |
|---|---|---|
| 公理層 | 5 | A1–A5 |
| 確定性、解體、貝氏反演、幾乎處等 | 10 | T-det、T-dis、T-bayes、T-ae |
| 資訊論、參數化、索引範疇、透鏡、布萊克威爾 | 17 | T-kp、T-par、T-idx、T-lens、T-bl |
| 餘代數、預層黏合、因果毯、標準實例 | 18 | T-co、T-pf、T-ca、T-std、T-rw、T-zc |
| 範疇1 語法所依賴的數值核心 | 3 | T-dsl、T-wb |
| 範疇2 | 17 | T2-* |
| 範疇3 | 16 | T3-* |
| 範疇4 | 20 | T4-* |
| 範疇5 與底層語法 | 17 | T5-*、T-low |
| 線性特化、因果、因式化推論、動態毯、弦／樹／超圖、商壓縮 | 20 | T-lin、T-cf、T-ve、T-fk、T-ca、T4-ch、T4-jt、T4-hg、T4-coh、T5-qc、T-zc |
| ZDD、規則、c-component、列生成、編碼系統 | 10 | T-zdd、T-lg、T-cc、T-cg、T-enc、T-zc |
| 神經張量融合層 | 16 | T-ntf、T-dsl |
| 幾何尾巴、tcore、快學慢存、層級上下文 | 23 | T-ntf-tail、T-ntf-tcore、T-ntf-2ts、T-hctx |
| 範疇5 三空間、衍生演算法與橋接（見 3.2） | 14 | T5-typed、T5-trace、T5-odsys、T5-circuit、T5-br |
| 跨範疇黏合（見 3.3） | 7 | T-glue-* |

### 3.2 範疇5：三空間、衍生演算法與跨範疇橋接（14 條）

| 族／橋接 | 模組 | 新 id | 測試落點 |
|---|---|---|---|
| T5-typed 三空間 | `ops/typed.mbt` | `T5-typed-4a/4b/4c` | `ops/bridge_and_algo_test.mbt` |
| T5-trace 三空間 | `ops/traced.mbt` | `T5-trace-5a/5b/5c` | `ops/bridge_and_algo_test.mbt` |
| T5-odsys 三空間 | `ops/odsys.mbt` | `T5-odsys-4a/4b/4c` | `ops/bridge_and_algo_test.mbt` |
| T5-circuit 演算法 | `ops/circuit.mbt` | `T5-circuit-34` | `ops/bridge_and_algo_test.mbt` |
| Cat 1–4 ↔ Cat 5 橋接 | `ops/{typed,circuit,poly,dyncat,bisim,tangent,sds,behavior}.mbt` | `T5-br-1/2/3/4` | `ops/bridge_and_algo_test.mbt` |
| 範疇5 永久回歸測試 | `ops/{coarsen,dyncat,traced,colgen,odsys,circuit}.mbt`、`edsl_low/tile.mbt` | `REG-1`..`REG-9` | `ops/regression_test.mbt` |

### 3.3 跨範疇黏合（7 條）

| 族 | 模組 | id | 測試落點 |
|---|---|---|---|
| 兩兩／三三／四四／五全黏合 | `glue/{glue,edsl}.mbt` | `T-glue-2`、`T-glue-3`、`T-glue-4`、`T-glue-5` | `glue/glue_test.mbt` |
| 跨 arity 協調律、負見證、Envelope 往返 | `glue/glue.mbt`、`ops/iface.mbt` | `T-glue-coh`、`T-glue-neg`、`T-glue-env` | `glue/glue_test.mbt` |

## 四、測試目錄（493 條）

四後端（wasm／wasm-gc／js／native）數目相同，debug 與 release 皆全過。

| 套件 | 條數 |
|---|---|
| `markov/` | 147 |
| `edsl_low/` | 80 |
| `optics/` | 77 |
| `fep/` | 37 |
| `sheaf/` | 71 |
| `ops/` | 75 |
| `glue/` | 6 |

- 命名：定理測試的標題以定理 id 開頭（`T-kp-5 …`）；回歸測試用 `REG-n` 或「回歸：…」；
  語法、接口與輔助函式的測試用描述式標題。
- 分層：黑盒 `*_test.mbt`（走公開 API、共享 `close*` 輔助）、白盒 `*_wbtest.mbt`
  （內部不變量）、定理報告 `cmd/main`（獨立實例）。
- 測試輔助（各套件一份）：`check_close`/`check_kernel`（markov）、`check_close2`/`check_kernel2`（optics）、
  `close3`（fep）、`close4`（sheaf）、`close5`（ops）。
- 恆真永綠審查：斷言須可證偽（獨立路徑計算、負見證、實測量測），見 README「測試與驗證策略」。
