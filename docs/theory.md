# THEORY — 馬可夫範疇的數學結構與可執行定理

> **文檔定位**：本文是專案的**理論正文**（原根目錄 `THEORY.md`，2026-12-22 隨文檔重構
> 遷入 `docs/`）。入口見 [README.md](../README.md)；記號與容差約定見
> [notation.md](notation.md)；eDSL/檔案/定理查表見 [catalog.md](catalog.md)；
> 版本歷程見 [CHANGELOG.md](../CHANGELOG.md)；配套注腳（輪次記錄）已歸檔至
> [archive/THEORY-注腳.md](archive/THEORY-注腳.md)。
> 維護規則見 [AGENTS.md](../AGENTS.md)「文檔架構守則」。

本文對應專案中的每一個模組、每一條定理及其可執行驗證。所有定理 ID 與
`*_test.mbt`、`cmd/main` 定理報告一一對應；數值殘差統一以 eps = 1e-9 比較。

> **注腳**：§0（公理宣告與 A1–A5）及 §1–§30 各章的「實際意義／工程價值」完整說明
> 見 [`archive/THEORY-注腳.md`](archive/THEORY-注腳.md)——§29、§30 另各附 12 項子項注腳。

---

## 0. 宣告：馬可夫範疇作為局部可執行公理套件

**宣告（謹慎且正確）**：本專案不假設馬可夫範疇為全域公理系統，而是將其宣告為
**局部可執行公理套件**——每一條公理都是可計算的殘差斷言（`markov.mbt` 的 `law_*`），
對任何具體對象（FinStoch 核）逐條驗證。特別地：

> **不公設 copy 自然性。** 在 FinStoch 中，態射 f 保持複製（Δ∘f = (f⊗f)∘Δ）
> **當且僅當** f 為確定性態射。隨機核（如幣核 coin）是反例：其殘差為正且可計算。
> 因此「馬可夫範疇」與「確定性子範疇」必須分層宣告（A5）。

公理條目（`standard.mbt::axiom_report`，13 條，全 PASS）：

| 條目 | 公理 | 殘差斷言 |
|------|------|----------|
| A1 | 對稱單oidal：單位、結合 | `law_id_left/right`、`law_assoc` ≤ 1e-9 |
| A2 | 交換、重括號、張量函子性、張量單位 | `law_swap_involute`、`law_reassoc`、`law_tensor_functorial`、`law_tensor_unit` |
| A3 | 交換餘單oid：Δ 結合、餘交換、餘單位 | `law_copy_coassoc/counit/swap` |
| A4 | 單位終結：X→1 態射唯一（皆 = !_X） | `law_discard_unique` |
| A5 | copy 自然性：隨機態射【必不成立】、確定態射成立 | `law_copy_naturality(f) > 1e-9` ∧ `…(det) ≈ 0` |

驗證：測試 `markov_test.mbt`（A1–A5）、`standard_test.mbt`（T-std-1）、
定理報告 A1–A5。

---

## 1. 確定性態射與特徵定理（`det.mbt`）

確定性態射 = 各行為 δ 的核（每行恰一 1）。

- **T-det-1**：確定性對 ∘、⊗、⟨·,·⟩ 封閉（確定性子範疇）。
- **T-det-2**：Δ 與 ! 皆確定。
- **T-det-3（特徵定理）**：`preserves_copy(f) ⟺ is_deterministic(f)`，
  樣本族雙向驗證（含隨機核、複合、張量樣本）。

## 2. 條件化、貝氏反演與 a.e.（`conditional.mbt`、`bayes.mbt`、`ae.mbt`）

- **解體** `disintegrate(f, z) : X → Y×Z ⟹ (邊緣 μ, 條件核 h)`：
  - **T-dis-1/2**：重建 `μ·h = f` 精確復原（含零邊緣列的均勻約定）；
  - **T-dis-3**：條件核即貝氏後驗 `h(x,y,z) = f(x, y·z) / μ(x,y)`。
- **貝氏恆等式（T-bayes-1）**：`μ(x)·f(x)(y) = ν(y)·f†(y)(x)`，ν = μf。
- **往返（T-bayes-2）**：全支援先驗下 `f†† = f` 精確；零支援列僅 a.e. 復原
  （與 `ae_eq` 銜接——約定差異不影響推前分佈）。
- **匕首三律（T-bayes-3）**：隨機同構的 `dagger_iso`：id† = id、對合、反序
  `(g∘f)† = f†∘g†`。
- **T-bayes-4**：可逆列隨機核必為置換（候選反例的矩陣逆含負元，不可為隨機核）。
- **a.e.（T-ae-1..3）**：`=_μ` 為等價關係（零測列可任意差異）；a.e. 相等 ⟹
  推前分佈相等；解體零測約定差異僅 a.e. 相等。

## 3. 柯爾莫哥洛夫乘積與資訊論（`kproduct.mbt`）

- **T-kp-1**：乘積邊緣復原 `marg(μ⊗ν) = μ, ν`。
- **T-kp-2**：`KL(μ⊗ν ‖ ρ⊗σ) = KL(μ‖ρ) + KL(ν‖σ)`（可加性）。
- **T-kp-3**：鏈式法則 `KL(p‖μ⊗ν) = KL(p_X‖μ) + KL(p‖p_X⊗ν)`。
- **T-kp-4**：獨立刻畫 `I(X;Y) = 0 ⟺ p = μ⊗ν`；相依聯合 `I > 0`。
- **T-kp-5**：條件互信息——CI 黏合 `I(B;C|A) = 0`；邊緣上經共同因相依 `> 0`；
  相依例 `C = B` 給定 A 仍 `> 0.1`。

## 4. 布萊克威爾序（`blackwell.mbt`）

實驗 e : Ω → Y；**e1 ⪯ e2 ⇔ ∃ 馬可夫核 g : Y₂→Y₁，e1 = g∘e2**（e1 是 e2 的
garbling = 較不資訊豐富）。搜尋（音訊：Some 必經殘差核驗）：

- `garbling_push`：e2 為隨機同構時 `g = e1∘e2†`（完備於此類）；
- `garbling_const`：e1 各列全同時常數行（完備於此類）；
- `garbling_det`：確定映射窮舉 `|Y₁|^{|Y₂|} ≤ 10000`（對確定 g 完備；超限時 `blackwell_le` 回 `None`＝未定）；
- 證偽證書（**音訊：true ⟹ 不存在任何隨機 garbling**）：
  - `R-pin`：e2 確定 → 每纖維上 e1 列必須全同，否則矛盾；
  - `R-rows`：e2 各列全同而 e1 有相異列 → `g∘e2` 各列必全同。

定理：

- **T-bl-1**：自反（g = id）與傳遞性（複合 g₁₂∘g₂₃ 經殘差核驗）。
- **T-bl-2**（確定實驗）：`e1 ⪯ e2 ⟺ fiber(e2) 細化 fiber(e1)`
  （`fiber_class`/`refines` 與搜尋雙向一致；反向由 R-pin 證偽）。
- **T-bl-3**：有噪 ≼ 無噪（同構推送構造）；信息不減——常數（全噪）實驗
  無法 garbling 出有區別的實驗（證書 + 搜尋雙重驗證）。
- **T-bl-4**：非可比對——纖維互不細化的兩確定實驗，雙向皆由證書證偽。

## 5. 參數化範疇（`param.mbt`）

- **Family**：P 索引的態射族 `{f_p : X→Y}`，逐點合成 = 族範疇。
- **T-par-1（Kleisli 單位律）**：`δ` 為單位；族合成逐點滿足結合律（化歸 A1）。
- **T-par-2（強制子定律）**：`lift(f, ν) : X×P → Y×P` 保留 P（邊緣復原）、
  捨棄輸出 P 等於「先輸入丟 P 再 f」。
- **T-par-3（共享參數定理）**：先驗抽 p ~ ν 後以 f_p、g_p 獨立產生輸出，
  聯合 = 混合 `Σ_p ν(p)·(f_p⊗g_p)`（`shared_param` 推前復原）。
- **T-par-4**：輸出條件獨立於 P：`I(Y;Y′|P) = 0`（編碼 k=(y·2+y′)·2+p）。

## 6. 狀態索引範疇與貝氏透鏡（`indexed.mbt`）

- **T-idx-1（函子性）**：纖維映射 `fiber_seq` 逐點滿足單位律與結合律
  （`fiber_id`、`fiber_max_diff`）。
- **透鏡三律**（get: S→A，put: S×A→S）：
  - **T-lens-1**：典範投影透鏡（get = π₁，put 更新位元）三律皆成立；
  - **T-lens-2**：後驗式貝氏透鏡**違反 GetPut**（遺忘隱狀態——更新後再讀取
    不復原，殘差 > 1e-3）；
  - **T-lens-3（更新定理）**：後驗透鏡 `PutGet ⟺ 觀測無噪`——確定滿射觀測
    殘差 ≈ 0，有噪觀測 `PutGet = 預測分佈 − δ_a > 0`。

## 7. 隨機餘代數與多項式動力系統（`coalgebra.mbt`）

隨機餘代數 c : X → X×Y（狀態 + 觀測）。

- **T-co-1**：行為函式 `behavior(c, y, n) : X → Yⁿ` = 路徑和
  `Σ_{x₁..xₙ} Π_t c(xₜ)(xₜ₊₁, yₜ)`（兩獨立實現逐位元相等）；`step` 邊緣一致。
- **T-co-2**：冪迭代求平穩分佈——2×2 解析例收斂至 (4/7, 3/7)，且 πP = π。
- **T-co-3（多項式系統）**：F(x) = round(Σ aᵢ·xⁱ) mod m；全混雜核 ⇒
  平穩分佈均勻（1/m）、**熵率 = ln m**（可計算的遍歷量）。

## 8. 邊緣預層與條件獨立黏合（`presheaf.mbt`）

邊緣 = 預層：對遮罩 N ⊆ M 的限制 `restrict(μ, M, N)`（邊緣化）。

- **T-pf-1（預層定律）**：`μ|N|M = μ|(N∩M)`（限制結合）與單位 `μ|M = μ`。
- **T-pf-2（兩集黏合）**：`glue2(μ_M, μ_N)` = 以交集分佈為條件核的黏合：
  (a) 相容邊緣復原；(b) **給定交集 CI**（I(M∖N; N∖M | M∩N) = 0）；
  (c) 黏合為決定性運算、選取 CI 耦合（一般聯合 ≠ 黏合結果——邊緣不決定聯合）。
- **T-pf-3（CI 點黏合）**：`glue(μ_A, K_B, K_C)` 邊緣復原且 `I(B;C|A) = 0`
  （與 T-kp-5 交叉驗證）。
- **T-pf-4（非唯一性）**：奇偶族 `j₁ ∝ 1 + λ·(−1)^{popcount}` 與均勻 j₀
  所有成對邊緣相同、聯合相異 ⇒ 邊緣不決定聯合。
- **T-pf-5（不相容證書）**：函式關聯矛盾（B=A、C=A 而 μ_BC 要求 B≠C）
  必被 `certify_inconsistent` 識破；相容邊緣不誤報。

## 9. 因果馬可夫毯與 d-分離（`blanket.mbt`）

- **d-分離（Bayes-ball）**：狀態 (node, dir)，撞點開啟 ⇔ ∈ ancestors(S)。
  - **T-ca-3**：鏈/叉/撞點經典模式（給定中間/共同因分離；conditioning 撞點
    及其後代開啟；conditioning 父節點不開啟）。
- **T-ca-1（soundness + completeness 實例）**：d-分離 ⟺ BN 條件獨立——
  鏈：`I(0;2|1) ≈ 0` 而邊緣 `I(0;2) > 0`；撞點：邊緣獨立而給定撞點相依。
- **T-ca-2（馬可夫毯局部定理）**：`MB(v) = parents ∪ co-parents`，且
  `v ⊥ non-desc∖MB | MB`（d-sep 與 CMI 雙重驗證）。
- `bn_joint`：全支援 CPD 的貝葉斯網絡聯合（rank 編碼）。

## 10. 標準馬可夫範疇實例與線路圖（`standard.mbt`）

- **T-std-1**：公理總檢 13 條全 PASS（見 §0）。
- **T-std-2**：線路圖求值 = 層核之 ∘ 合成（與層分割/括號化無關 —— A1 推論），
  隨機盒與確定盒同驗。
- **T-std-3（確定封閉）**：確定盒 + 置換路由 ⇒ 整體確定；恆等層插入不變。

## 11. 底層加速：圖重寫與 zero-copy（`rewrite.mbt`、`zerocopy.mbt`）

**圖重寫**（R 規則：R1 單位消除、R2 右結合正規、R3 張量融合、
R4 `Δ;(f⊗g) → ⟨f,g⟩`、R5 `(!⊗!)∘Δ → !`、R6 原子折疊；R3–R6 亦套用於右結合鏈頭
`a;(b;rest)`）。`optimize` 跑到不動點：每次改寫使 (⊗ 節點數, 節點數, Σ 左子樹大小)
字典序嚴格下降，故必終止。

- **T-rw-1/2**：`eval(optimize(e)) = eval(e)`（保義）且節點數不增、
  單位冗餘樣本嚴格下降至單一原子；
- **T-rw-4**：複製推送與餘單位重寫命中正確範疇形態且保義。

**zero-copy**（Kernel 之 (off, rs, cs) 視圖模型 + 全線接口共享緩衝）：

- **T-zc-1**：列視圖與底層 Array 別名（視圖寫入立即可見於原核）；
- **T-zc-2**：`compose_into` 回傳同一緩衝（零分配）且 ≡ `compose`；
  就地寫入函式（`*_into`、`zwire`）若 `out` 與輸入重疊到會讀回已覆寫的值則中止，
  不重疊或讀取不落後於寫入（同佈局原地更新）照常執行；
- **T-zc-3**：`mk_flat` 與 `zrow` 共享底層緩衝；
- **T-zc-4**：零成本結構遷移態射：`zcast`（reshape 重讀，同 buf/off/0 分配）、
  `zslide`（子視圖窗口）與 `zwire`（out 緩衝上就地接線，回傳共享視圖，≡ compose）；
- **T-zc-5**：接口全線零拷貝：五範疇 `iface_release`↔`iface_glue` 以
  `mk_view`/共享緩衝交換載荷，Envelope 攜 `off`；`zshare` 以 physical_equal
  見證 release→glue 全程同一 Array；管線 push/pull/circulate_full 全程不複製。
  （僅限緊湊載荷：切片／轉置等步長視圖於 cat1 往返以 4 元 marks 保持零拷貝，
  跨範疇時由 `envelope_compact` 複製壓緊。）

## 12. eDSL 19 種語法（`edsl.mbt`）

見 README 表。15 種高階邏輯（dagger/dis/ae/glue/query/order/indep/lift/
fiberwise/lens/evolve/det）+ 2 種底層加速（rewrite 圖重寫、view zero-copy 視圖）。
驗證：`edsl_test.mbt`（三組冒煙，全數可用）與定理報告 T-dsl-1/2。

---

## 13. 範疇2 · 作用範疇與參數化雙範疇（`optics/action.mbt`、`pdouble.mbt`）

以範疇1 馬可夫公理為基底的態射層：

- **作用範疇**：對自同構 σ、τ，f 等變 ⇔ `f∘σ = τ∘f`（T2-ac-1 殘差 = 0）；
  迭代 n 次閉合（T2-ac-2，n ≤ 8）；共軛構造 `conjugate = p∘σ∘p⁻¹` 自動等變。
- **參數化雙範疇**：`Param1 f : X×P → Y×P`；2-態射 v : f ⇒ g ⇔
  `(id_Y⊗v)∘f = g∘(id_X⊗v)`（T2-pd-1 恆等、T2-pd-2 重參數化共軛方塊與垂直黏合、
  T2-pd-3 非交換方塊被殘差檢出）；`repar1_via` 由參數同構構造 g。

## 14. 單態光學與雙向光學（`optics/optic.mbt`）

- `MonoOptic`（僅 get）忘卻函子 `mono_of : Lens → MonoOptic` 保 get 與合成
  （T2-op-3）；雙向合成 `comp_lens` **要求兩 get 確定**（確定性定理的應用），
  put 按核積公式黏合，合成後三律殘差 = 0（T2-op-2）；`lens_law_max` 回報
  GetPut/PutGet/PutPut 三律殘差最大值（T2-op-1）。

## 15. 餘端與雙自然性（`optics/coend.mbt`）

有限 profunctor P 的餘端 `∫^c P(c,c) = ∐_c P(c,c)/~`，~ 由雙自然性配對
`dina_pairs` 生成，union-find 求商（T2-co-2：連通 zigzag → 單類、分離 → 兩類 = π₀）。
泛性質（T2-co-1）：h 常數於同類 ⇔ 存在唯一因子 `coend_factor`（機械驗證唯一性
由商映射滿射保證）；非雙自然 h 無因子（反例可計算）。

## 16. 殘差物件與上下文記憶（`optics/residual.mbt`）

`Ctx = (μ 先驗, f 似然)`：`remember` 保留似然、`update(y)` 以觀測重加權先驗、
`recall` 回憶不變。定理：T2-rs-1 全概率復原 `Σ_y ν(y)·後驗_y = μ`；
T2-rs-2 逐點貝氏恆等式（與範疇1 T-bayes 跨模組閉環）。

## 17. 坦巴拉模組（`optics/tambara.mbt`）

固定 D 的分配律同構 `iso_{x,y} = id_x ⊗ swap(y,d) : x*y*d ≅ x*d*y`：
T2-tm-1 與逆皆為恆等；T2-tm-2 對 g : y→y′ 自然（方塊交換殘差 = 0）。

## 18. 狀態索引範疇（`optics/six.mbt`）

`FiberLens`：索引族 {L_i : S_i → A_i}（範疇1 Lens 為底）。T2-sx-1 逐點律 =
max_i 纖維殘差，合法族逐點合成仍合法；T2-sx-2 忘卻索引逐點給出總空間律（接 §19）。

## 19. 格羅滕迪克構造與透鏡（`optics/groth.mbt`）

總空間透鏡 `∫L : Σ_i S_i → A`（值型常值，put 留同纖維 = 射影纖維化）：
T2-gr-1 總 get 切片 = 纖維 get；T2-gr-2 ∫(id 族) = 標籤射影型透鏡；
T2-gr-3 合法族 ⇔ 總空間合法（雙向，破壞纖維 → 總空間殘差 > 0 見證）。

## 20. 精確貝氏透鏡（`optics/blex.mbt`）

狀態 = 先驗 μ；get = 預測 ν = μ∘o；put(ν′) = 混合後驗 Σ_y ν′(y)·post_y。
T2-ex-1 精確性 `put(get(μ)) = μ`（全概率 = GetPut）；T2-ex-2 **反證法**：
確定觀測 PutGet 殘差 = 0，噪聲觀測 > 1e-3——假設 PutGet 成立與計算矛盾。

## 21. 變分／近似貝氏透鏡（`optics/bvar.mbt`）

T2-vb-1 ELBO 落界恒等式 `ln ν(y) − ELBO(q) = KL(q‖p) ≥ 0`（反向 KL——變分方向），
q = p 等號；T2-vb-2 **機率法**：隨機實例上，真子族 Q_S 中由 `project_to_support(p,S)`
見證嚴格次優 q（gap = KL(q‖p) > 0）。

## 22. 參數化光學（`optics/popt.mbt`）

`get : S×P → A`、`put : S×P×A → S×P`（參數隨 put 演化 = 記憶）。T2-po-1 三律
（狀態 = S×P 的透鏡律，含參數位）；T2-po-2 參數同構重參數化後三律殘差不變。

## 23. 拉回預測誤差與散度反饋（`optics/fb.mbt`）

橋接路徑 `p_τ(x|y) ∝ p(x|y)^τ·q(x)^(1−τ)`（對數權重穩定歸一化）。
T2-fb-1 τ=1 = 精確後驗；T2-fb-2 **橋恆等式**
`E_{y∼ν}[KL(p_y‖q)] = H(μ) + KL(μ‖q) − H(X|Y)`；T2-fb-3 τ↑1 誤差 → 0（收斂）。

## 24. 動態透鏡與開放系統介面（`optics/dynamic.mbt`）

`DynLens{obs, put, step}`。T2-dy-1 三律；T2-dy-2 雙模擬 = {同觀測} ∧ {put 逐點同}
的最大不動點（**餘歸納**：迭代 ≤ x·x′+1 收斂）；T2-dy-3 重新打開（標籤化狀態：
PutGet/PutPut 全空間、GetPut 於一致子空間 ⇔ 原律）；T2-dy-4 深度 k 軌跡不變量
（雙模擬 ⇒ obs/next 軌跡一致，有限見證）。

## 25. 底層優化三件套（`optics/perf.mbt`）

- **T2-pf-1 Cache Line**：行主序 vs stride 遊走命中率可計算，行主序 > stride；
- **T2-pf-2 DMA 分段預取**：分段 staging 搬運 ≡ 直接複製（逐位元相等、無撕裂）；
- **T2-pf-3 雙緩衝**：front 寫入、`swap` 引用交換零拷貝（ping-pong 保持）。

## 26. 範疇2 eDSL 17 種語法（`optics/edsl2.mbt`）

見 README 表。17 高階（14 原 + 新增 e_chord/e_jtree/e_hyper/e_coglue）之原 14 為（e_action/e_pdouble/e_repar2/e_optic/e_coend/e_residual/
e_tambara/e_six/e_groth/e_blex/e_bvar/e_popt/e_fb/e_dyn）+ 3 底層（e_cl/e_dma/e_db）。
驗證：`optics/edsl2_test.mbt` 全 17 冒煙與定理報告 T2-edsl。

---

## 27. 範疇3 底層優化三件套（`fep/perf.mbt`）

- **T3-pf-1 scratch**：`axpy_into` 就地預分配（無 per-step 分配），
  與參考版逐元素等值，含別名 y≡x 見證。
- **T3-pf-2 查表**：`mk_logtab` 預計算 ln 網格 + 線性插值；小端先把 x 乘 2^k 推入
  `[hi/2, hi]` 再查表、減 k·ln 2（單靠均勻網格，[1e-6, 1] 的表在 1e-5 處錯約 2 nats）。
  誤差 ≤ h²/(8·a²)，a = max(lo, hi/2 − h)（二階泰勒界；對數均勻 1000 點採樣實測 ≤ 界）。
- **T3-pf-3 半存儲**：對稱矩陣上三角打包 n(n+1)/2，
  `sypack_matvec` 非對角項散射兩側，與全矩陣 matvec 等值。

## 28. 範疇3 · 自由能原理與主動推論（`fep/`，22 tests）

公理基底同範疇1/2：**局部可執行公理套件**（不公設 copy 自然性）。
13 個數學結構、16 eDSL（13 高階 + 3 底層）、16 條 T3 定理：

1. **變分自由能**（`vfe.mbt`）：**T3-vfe-1** F = KL(q‖post) − ln ν ≥ −ln ν（q=post 等號），
   `elbo_vfe` = −F = ln ν − KL ≤ ln ν（log 為證據上界，q=post 取等），
   報告交叉驗證 F = −ELBO（`@optics.elbo`）；**T3-vfe-2** F = 複雜度 C − 準確度 A。
2. **驚奇度**（`surprise.mbt`）：**T3-sur-1** 鏡式法則 H(X,Y) = H(X) + H(Y|X)（1×(n·m) 聯合）。
3. **複雜度與準確度**：C = KL(q‖μ)、A = E_q[ln o]（T3-vfe-2 分解）。
4. **預期自由能**（`policy.mbt`）：**T3-ef-1** G(a) = Σ_o Q(o|a)F(q_o) 精確推斷塌縮
   G = E_Q[−ln ν]；分解 G = E[C] − E[A]。
5. **認知價值／實用價值**：**T3-val-1** V_e = H(Q(O)) − E_s[H(P(·|s))] ≥ 0、
   獨立 ⇔ 0（見證）；V_p = E_Q[ln pref]（零 pref → −1e300 計）。
6. **精度**（`precision.mbt`）：**T3-prec-1** w* = 1/σ² 最優（var* = 1/Σ1/σ²，
   三組擾動皆劣）；**T3-prec-2** SWE(cΓ) = c·SWE(Γ)、SWE(Γ,0) = 0。
7. **費雪資訊與自然梯度**（`fisher.mbt`）：**T3-fig-1** 自然梯度為逆變向量
   F_φ⁻¹g_φ = J·(F_θ⁻¹g_θ)（J=[[1,2],[3,1]] 非對稱），普通梯度 J⁻ᵀg ≠ J·g 見證；
   高斯族 F = diag(1/σ², 2/σ²)。
8. **非平衡穩態**（`ness.mbt`）：**T3-ness-1** 高斯消元穩態 πP=π；可逆 ⇔ EPR = 0、
   循環鏈 EPR > 1e-6（兩向見證）。
9. **Fokker–Planck 與亥姆霍茲**（`fp.mbt`）：**T3-fp-1** OU 平穩 ρ*（k=D=1, L=4, n=401）
   半點流散度 < 1e-3；**T3-fp-2** Hodge 分解 v=∇φ+w：div(w) ≈ 0（∇ 前向差分、∇· 後向差分之伴隨對，
   ∇·∇ = 5 點 Laplacian）、∇φ 離散無旋。
10. **廣義運動座標**（`motion.mbt`）：**T3-gm-1** 移位 D 冪零（D^n=0、D^{n−1}≠0），
    exp(tD) 級數與矩陣兩路徑一致，導數樣本重構首分量 = f(t)。
11. **同步映射**（`sync.mbt`）：**T3-sync-1** 置換共軛 h∘P=Q∘h 窮舉判定（Lehmer 碼 n≤6），
    共軛構造 `conjugate`（Q = h∘P∘h⁻¹，置換校驗）、共軛殘差 0、
    非共軛（譜不變量異）→ None（搜尋窮盡即證明）。
12. **預測編碼**（`pc.mbt`）：**T3-pc-1** 線性高斯 PC GD 固定點 = 閉式後驗（<1e-9），
    自由能序列單調不增。
13. **貝特／菊池自由能**（`bethe.mbt`）：**T3-bf-1** F_Bethe = Σ_e b ln b − Σ_內部 b ln b
    − Σ⟨ln ψ⟩，BP 固定點 = −ln Z（樹上精確）；**T3-bf-2** 擾動消息信念 F ≥ −ln Z。

eDSL：見 README 範疇3 表（`fep/edsl3.mbt` 檔頭對照表）；
報告 T3-* 16 條（86/86）；範疇4 見 §29。

---

## 29. 範疇4 · 層論與黏合原理（`sheaf/`，25 tests）

馬可夫範疇公理基底（A1–A5，見 §1）之上構造層論；兩套世界分檔不混用：
**函式層/點世界**（開集 = 位元遮罩、截面 = 長 n 向量、限制 = 外點清零，
`fn_restrict` ≠ cat1 marginalize）與**分佈世界**（沿用 cat1 全局位元遮罩）。

- **預層與限制**（`site.mbt`、`order.mbt`）：限制映射族 M_ij 滿足
  恆等與結合（`functorial_residual = 0`）；`is_monotone` 判定序相容。
- **景與格羅滕迪克拓撲**（`site.mbt`）：子集格聯集覆蓋；J1（極大篩 + 生成元真覆蓋）、
  J2（穩定性：u ∧ g 聯集 ⊇ g）、J3（局部性：向下封閉篩列舉 2^|↓j| 驗蘊涵）——
  `j_axioms(subset_coverage(3)) = true`。
- **層條件/下降**（`descent.mbt`）：函式層相容截面唯一黏合（`fn_glue`/`fn_glue_unique`）；
  分佈預層存在（`glue2`/`joint_from_pair_marginals`）但**不唯一**——
  奇偶見證 `parity_witness`：同邊緣、異聯合（0.25/0 vs 0.5/0.5）。
- **莖與芽**（`stalk.mbt`）：`germ_restrict_residual = 0`（穩定性）、
  `germs_determine`（函式層芽決定截面）；分佈預層反例 `germ_presheaf_failure`：
  單點芽全同而聯合相異——非層。
- **層化函子**（`sheafify.mbt`）：常數預層 `const_presheaf_failure`（空交覆蓋
  交集為空、全同芽）；F⁺（常數→函式層）`sheafify_glue_ok`、單位自然 `sheafify_unit_natural`。
- **幾何態射**（`geom.mbt`）：拉回 i* 與限制交換（`pullback_natural_residual = 0`）、
  前推 ε∘η = id（`counit_identity`）、單位自然（`unit_natural_residual = 0`）。
- **胞腔層與上邊界**（`cellular.mbt`）：δ⁰s(e_ij) = α_ij s_i + β_ij s_j；
  `compatible_gamma` 高斯消元求 δ¹δ⁰ = 0 之核 γ（`coboundary_residual = 0`，
  破壞 γ 見證 > 0）。
- **層拉普拉斯**（`laplacian.mbt`）：L⁰ = (δ⁰)ᵀδ⁰、L¹ = δ⁰(δ⁰)ᵀ + (δ¹)ᵀδ¹；
  PSD 恆等 ⟨x, L⁰x⟩ = ‖δ⁰x‖²、⟨t, L¹t⟩ = ‖δ⁰ᵀt‖² + (δ¹t)²（`lap_psd_residual* = 0`）；
  調和刻畫 L¹t = 0 ⟺ δ⁰ᵀt = 0 ∧ δ¹t = 0（`harmonic_residual1` 零集一致）。
- **切赫上同調**（`cech.mbt`）：δ⁰/δ¹ 以高斯消元求秩，
  函式層鬆弛，故任意覆蓋皆 dim H⁰ = |X|、H¹ = 0（`cech_h1_dim = 0`）。
- **沃羅比約夫定理**（`vorobev.mbt`）：連結樹情境 `glue_along_tree`
  （邊緣復原 `marginals_restored`）；三角環 `triangle_contextuality`
  → （無連結樹、不相容證書 = true）——μ_AB=B、μ_BC=C 函式、μ_AC=A≠C，
  三單邊緣全同而無聯合。
- **條件獨立黏合/最大熵提升**（`ci.mbt`）：IPFP 逐遮罩校正
  `p.buf[col] *= μ[key]/p_M[key]` + 歸一（`ipfp_marginal_residual < 1e-9`）；
  最大熵 `maxent_witness`（KL(q‖p*) ≥ 0）、`maxent_entropy_order`（H(q) ≤ H(p*)），
  奇偶 q 見證嚴格小（H = ln4 < ln8）。
- **時間區間行為層**（`behaviour.mbt`）：區間遮罩、`behaviour_functorial_residual = 0`、
  相容黏合復原軌跡、不相容無黏合。
- **底層三件套**（`perf4.mbt`）：**BSR** 分塊壓縮（`bsr_residual = 0`、省存儲）、
  **髒標記局部影響域擴散**（拓撲序增量 = 全量 `dirty_equivalence_residual = 0`、
  髒集合 = 影響域閉包 `dirty_closure_residual = 0`）、
  **zero-copy 視圖**（切片/複合/別名 `zview_*`，底層變更即時可見）。

eDSL：見 README 範疇4 表（`sheaf/edsl4.mbt` 檔頭對照表，18 高階 + 3 底層 = 21）；
報告 T4-* 17 條（`moon run cmd/main` 103/103）。

---

## 30. 範疇5 · 操作元與線路圖及動力系統（`ops/`，36 tests）

**公理沿用**：馬可夫範疇公理（§1 局部可執行公理套件）；12 結構自抽象中、
計算中、推論出、參透出定理與算法——全部以 `*_residual` 可執行見證：

1. **有型操作元/對稱多範疇**（`typed.mbt`）：`mk_op` 型別/維度檢查；
   交換律 `(f′⊗g′)∘(f⊗g) = (f′∘f)⊗(g′∘g)`、對稱 `swap∘swap = id`、
   自然性 `swap∘(f⊗g) = (g⊗f)∘swap`、單位 `f∘id = f`。
2. **線路圖操作元**（`circuit.mbt`）：鏈/層語意、串聯融合重寫
   （邊界融合 + 結合律）、恆等線插入（頭/中/尾）語意不變。
3. **操作元代數**（`opalg.mbt`）：馬可夫核複合封閉（行歸一保持）、
   伴隨反同態 `(g∘f)† = f†∘g†`、張量相容、†對合、秩一馬可夫投影冪等。
4. **跡么半範疇與延遲保護**（`traced.mbt`）：曳尾 `Tr(τ) = id`、
   消去律 II `Tr^{X⊗Y} = Tr^X∘Tr^Y`、自然性（dinaturality，指標映射）、
   延遲保護 `|b|<1` 級數收斂至固定點、無守衛 `b=1` 線性發散見證
   （`y_n/(n|a|) → 1`）。
5. **多項式函子範疇**（`poly.mbt`）：`P = Σ_s X^{I_s}` 複合、arity 多重集、
   `poly_equiv` 單位/結合律、`map` 恆等與複合函子性。
6. **動態組織範疇**（`dynorg.mbt`）：態射 = 嵌入（保邊映射）、
   複合封閉、單位嵌入、輸送函子性 `transport(g∘f) = transport(g)∘transport(f)`。
7. **開放動力系統/介面餘代數**（`odsys.mbt`）：狀態×輸入×輸出×介面，
   串聯結合律 `(s₁∘s₂)∘s₃ = s₁∘(s₂∘s₃)`、恆等介線單位律（閉合煤炭序列）
   —— 行為 = `run_series` 輸出序列（§24 之動態透鏡同構）。
8. **切叢與廣義座標流**（`tangent.mbt`）：`expm` 泰勒、流半群
   `φ_s∘φ_t = φ_{s+t}`、切映射函子性 `J(g∘f) = J(g)·J(f)`、
   切 lift `(q,v) ↦ (f(q), J·v)`、線性系統雅可比驗證。
9. **動力系統雙範疇**（`dyncat.mbt`）：1-胞 = 系統同型態射、
   2-胞 = 交換方塊 `S∘A = A′∘S`；垂直/水平複合封閉、單位、
   交換律（`interchange_law_residual = 0`，Jordan 塊與對角見證）。
10. **互模擬與半共軛**（`bisim.mbt`）：`bisim_of` 逐步精化（觀測相容 +
    步進相容）得最大互模擬 = 等價關係（自反/對稱/傳遞性殘差）；
    商映射 `h` 證半共軛 `h∘f = g∘h`。
11. **隨機動力系統**（`sds.mbt`）：`kernel_pow`、Chapman–Kolmogorov
    `P^k·P^m = P^{k+m}`、不動分佈 `πP = π`（邊緣收斂 + 兩初值同極限
    遍歷性）、二態遍歷核見證。
12. **行為函子**（`behavior.mbt`）：`behavior = 輸入→(狀態*,輸出*)`、
    恆等系統行為 = 恆等流、串聯複合 `B(s₂∘s₁) = B(s₂)∘B(s₁)`、
    座標共軛不變 `B(h s h⁻¹) = h·B(s)`。

**底層四件套**（`perf5.mbt`）：**SRAM 暫存器駐留**（存取省 >0、
全駐留零 DRAM）、**算子融合**（融合前後語意相等、寫流量省 n）、
**Tile 分塊**（分塊乘 = 朴素乘、搬運 O(n³/√c)）、**PIM 存算一體**
（部分和 = 全和、搬運 k < n）。

eDSL：見 README 範疇5 表（`ops/edsl5.mbt` 檔頭對照表，14 高階 + 4 底層 = 18）；
報告 T5-* 16 條（`moon run cmd/main` 139/139）。
矩陣一律行主序 flat `Array[Double]`（`idx = i·cols + j`，`mat_mul_flat` 共用）。

**審查輪（錯誤/缺失/多餘/隱患 + 恆真永綠修正）**：
- 恆真修正：寫流量改由**實際物化長度量測**（`fuse_write_traffic` 返回
  [未融合 2n, 融合 n]，取代恆等函式 `fuse_writes_saved(n)=n`）；
  刪除永真斷言 `saved ≤ naive`（由減法構造恆真）；空序列/banks≥n 邊界補測。
- 負見證（可證偽性）：`is_org_embedding` 補非單射與破壞邊兩個證偽用例
  ——正向見證之外，檢測器必須能拒絕壞輸入。
- 隱患守衛：`pin_hot`/`org_transport`/`org_compose` 越界 abort（附訊息）、
  `matmul_naive/tiled` 維度檢查、`pim_partial_sums` 放寬 banks≥n（空 bank
  總和不變）、`behavior_conjugacy` sv 維度、`ergodic_kernel2` 0<r<1。
- 去重減債：`fuse_writes_saved`（死恆等函式）移除；全包死碼 0、未用 pub 0。

---

## 30b. 第二輪擴充：第一同構定理特化 · 因果截斷 · 動態毯 · 弦/樹/超圖 · 商壓縮

### 30b.1 第一同構定理與三種空間特化（`linalg.mbt`）

**普適定理**：任意矩陣 f : X → Y 有典範分解 f = m ∘ e，e 滿（epi）、m 單（mono），
rank = dim(X/ker f)；RREF 構造性證明（左變換 V、RREF R = V·f、
e = V⁻¹[:, :r]、m = R[:r, :] 皆零複製子核切片）。

- **T-lin-1**：`first_iso_residual(f) = ‖m∘e − f‖ = 0`；`is_epi/is_mono` 見證。
- **T-lin-2**（正交空間特化）：修正 Gram–Schmidt：f = C·Q，Q 行正交；
  P = QᵀQ 對稱冪等；`orth_residual` 殘差 0。
- **T-lin-3**（對偶空間特化）：伴隨 F† = Fᵀ：配對恆等式 ⟨uF, v⟩ = ⟨u, F†v⟩、
  反同態 (F·G)† = G†·F†、對合 F†† = F（殘差 0）。
- **T-lin-4**（商空間特化）：`quot_compress`＝epi（核對之餘等化子）；
  V⁻¹·R = f；rank-nullity（rows = r + dim ker）。
- **T-lin-5**：正交解 `orth_solve`（正規方程）給相容系統 uF = v 之極小範數解。

### 30b.2 因果干預截斷與反事實孿生圖（`causal.mbt`）

- **T-cf-1**：截斷＝圖手術：CPD 衰減（父列為常量）與刪入邊同聯合
  （`do_truncation_residual = 0`）；`graph_surgery` 只刪入邊、保留出邊。
- **T-cf-2**：後門調整 P(y|do(x)) = Σ_z P(y|x,z)P(z)（以截斷模型比對）；
  混淆例有偏差（naive ≠ do）、無混淆例退化。
- **T-cf-3**：孿生圖一致：共享外生 u 之逆 CDF 機制下，孿生聯合
  （2^{2n} 位元編碼）之事實邊緣 = 原 BN 聯合、反事實邊緣 = 截斷模型聯合。
- **T-cf-4**：反事實查詢 P(Y′|E) 由孿生聯合條件化求得（溯因／前推／邊緣化）；
  一致性律：do 與觀測一致時退化為觀測條件機率。

### 30b.3 馬可夫毯動態重劃分（`blanket.mbt` 擴充）

- **T-ca-4**：增邊 u→w 後自 `blanket` 重算：新毯 ⊇ 舊毯、w 之子/共父閉合，
  局部馬可夫性 CMI ≈ 0 在新結構上仍成立；
- **T-ca-5**：毯最小性：抽掉任一毯節點則 CMI > 0（全支援 CPD 例）；
- **T-ca-6**：重劃分可逆：增邊後刪同邊則毯集合復原（不漂移）。

### 30b.4 弦圖・樹分解・超圖・超圖餘層黏合（`sheaf/` 新 4 模組）

- **T4-ch-1/2**（`chordal.mbt`）：MCS 序之逆為 PEO；三角化後弦且邊單調增；
  非弦 C4/C5 的 PEO 判準給出反例；極大團 = PEO 袋之極大。
- **T4-jt-1..4**（`junction.mbt`）：團樹 running-intersection 殘差 0；
  變數消去合流（Σ_aΣ_b f = Σ_bΣ_a f）；消去 = 邊緣化；三角化等價。
- **T4-hg-1..4**（`hypergraph.mbt`）：α-非循環 = primal 弦且共形；對偶對合；
  超邊覆蓋（primal 含超邊完全子圖）；超圖最大熵黏合 IPFP 邊際復原。
- **T4-coh-1..3**（`cosheaf.mbt`）：餘層黏合 Z 消去法 = 直接法；
  邊緣保真（rank/全域編碼正確對齊）；因子乘積結合律。

### 30b.5 有界損失商圖壓縮（`ops/coarsen.mbt`）

- **商算子代數**：`partition_proj`（P : n×k）、`partition_lift`（U : k×n，`U·P = I_k`）、
  `partition_projector`（Π = P·U，對任意等長／不等長分割恆滿足 `Π² = Π, Πᵀ = Π`）、
  商核 `Ḡ = U·K·P`。
- **T5-qc-1/2（修正為緊確列 L¹ 缺陷）**：
  `r₁(K, π) = ‖K·P − P·Ḡ‖_{∞→1} = max_x Σ_{c'} |m(x, c') − Ḡ(π(x), c')| = sup_μ ‖π_*(Kμ) − Ḡπ_*μ‖₁`
  （於 Dirac `δ_{x*}` 取到緊確等號；修正舊版 L∞ 定義於 Dirac 上違背 `L¹ ≤ r` 之缺陷）；
- **T5-qc-3**：r₁ = 0 ⟹ π_*(Kᵗ) = Ḡᵗ（t=1..4 歸納）；
- **T5-qc-4**：由算子恆等式 `U(K₁K₂)P − Ḡ₁Ḡ₂ = U K₁(K₂P−PḠ₂) + U(K₁P−PḠ₁)Ḡ₂` 嚴格推得
  `‖coarsen(K₁K₂) − Ḡ₁Ḡ₂‖_{row-L1} ≤ r₁(K₁) + r₁(K₂)`；
- **衍生演算法 `lumpability_refine`**：隨機馬可夫鏈分割細化，以半徑 `tol / 2` 分群
  （三角不等式保證直徑 ≤ `tol` ⟹ 至類平均 `L¹ ≤ tol`）並輔以最大偏離狀態剝離後備，
  嚴格保證收斂至 `coarsening_residual ≤ tol`（確定性核 `tol = 0` 與 `bisim.mbt` 最大雙模擬一致）。

### 30b.6 eDSL 第二輪擴充（+8 高階 + 2 底層，分配至既有範疇）

高階 8：`reblanket`（cat1, 15）、`migrate`（cat1, 16）、`twin`（cat1, 17）、
`e_chord`（cat4, 18）、`e_jtree`（cat4, 19）、`e_hyper`（cat4, 20）、
`e_coglue`（cat4, 21）、`e_coarsen`（cat5, 13）。
底層 2：`reinterpret`（cat1, 18：zero-copy 視圖重讀）、`zshare`（cat1, 19：共享捆綁見證）。
總數見證：`edsl_export() == 19`（cat1，第二輪）、`edsl4_export() == 21`、`edsl5_export() == 17`，
合計 90 = 80 + 10（不另開範疇）。第三輪再 +3（見 §30c）：`edsl_export() == 21`、
`edsl5_export() == 18`，合計 93 = 90 + 3（不另開範疇）。

## 30c. 第三輪擴充：ZDD · c-component 分解 · 列生成 · 編碼重構（+3 eDSL → 93）

在既有五範疇內（**不另開範疇**）加入三項數學結構清除技術債，並重構編碼系統：

### 30c.1 零抑制二元決策圖（`zdd.mbt`，cat1）

零抑制規則：hi 分支為 ⊥ 的節點即消去（`zdd_node(v, lo, hi=0) = lo`）；
唯一表共用節點（正準形式）。變數由小至大自根向下（root 為最小 var）。
- **T-zdd-1..4**：正準表示（`zdd_of_mask/zdd_of_masks` 的集合族與 `zdd_to_masks`
  互逆）、成員查詢 `zdd_member`（升冪掃描）、`zdd_count` 與 `zdd_weighted`（加權計數
  之遞推 = 成員總和）、布林代數 `zdd_union/inter/diff` 與集合族運算一致、節點共用
  （唯一表：同族不同構造得同一 root）。
- **T-zdd-5**：節點數不超過族內集合數 × 變數數（ZDD 壓縮界）。
- 三空間特化（普適定理置換）：
  **T-zdd-6 正交空間** `zdd_orth_decomp`（沿樹遞迴分解 P = P|v̄ ⊔ v·P₁，
  殘差 = 0，`zdd_orth_witness` 分解恆等）；
  **T-zdd-7 對偶空間** `zdd_dual`（族之對偶 = 補集族，`zdd_dual_witness` 成員對偶）；
  **T-zdd-8 商空間** `zdd_quotient`（沿超平面 v=1 之商族，`zdd_quotient_witness`
  商映射保成員）。

### 30c.2 c-component 分解（`ccfactor.mbt`，cat1）

Tian–Pearl c-factorization：DAG 之 c-component（雙向固定外生父集之連通分量）
以 union-find 分割（`ccomponents/ccomponent_masks`）；逐點 `cc_factor_at`
建構 Q_S(v_S | t) = P(v_S, t_{V\S}) / P(t_{V\S})（只需觀測模型 `mk_sm` +
`sm_do`），`c_factor_product` 乘積 = 聯合分佈。
- **T-cc-1..4**：c-component 分割為分割（`ccomponent_partition_witness`）、
  c-factorization 殘差（front-door 模型 err 1.39e-17）、c-factor 歸一化
  （∀ 其餘纖維 Σ_{v_S} Q_S(v_S|t)=1，`c_factor_normalization_residual`）、
  鏈式分解（`c_factor_chain_residual`）、單元/共享潛變數（`cc_shared_latent`）。
- 三空間特化：**T-cc-5 正交空間** `cc_orth_marginal_residual`（邊緣化正交投影）、
  **T-cc-6 對偶空間** `cc_dual_pairing_witness`（對偶配對）、
  **T-cc-7 商空間** `cc_quotient_factor_witness`（商因子每條其餘纖維歸一）。

### 30c.3 列生成（`ops/colgen.mbt`，cat5）

`Lp{m,n,a,b,c}`（min cᵀx, Ax = b, x ≥ 0）；revised simplex `cg_solve`
（`init_basis` 起始基、Bland 平手規則抗循環、`CgResult{x,y,obj,iters,optimal,unbounded,added}`）。
- **T-cg-1**：最優性憑證（primal/dual 可行 + 對偶間隙 < 1e-9，`cg_duality_gap`）。
- **T-cg-2**：與全基枚舉 `cg_brute_opt2`（m ≤ 3, n ≤ 7，委派 `@markov.rank_k` 去重）最優值一致。
- **T-cg-3 正交空間**：`cg_orth_price_residual`（對真實最優基底矩陣 `A_B` 以 `@markov.orth_factor(A_Bᵀ)`
  建立正交標架 Q，同時驗證 `‖QQᵀ − I_m‖` 與標架定價等值，修正舊版對 `I_m` 做 GS 之恆真缺陷）。
- **T-cg-4 對偶空間**：`cg_dual_witness`（對偶變數 y 之定價與互補鬆弛憑證）。
- **T-cg-5**：結構界 `cg_structure_witness`（含對偶可行與強對偶）+ 商空間 `cg_quotient_opt` + 機率極射線 δ_v 特化。

### 30c.4 編碼重構（`encoding.mbt`）

見「編碼約定（第四代）」章：廢除全域位元遮罩；保留主序乘積、緊密 rank 打包、
函式層點世界；新增 TwinSeq、Arena、Strided 與 TAG_* 編碼標籤 + `recode_zero_copy`；
zero-copy 原地運算 `zc_*`（T-enc-1..5、T-zc-6/7）。

### 30c.5 eDSL 第三輪擴充（+3，分配至既有範疇）

cat1：`zdd`（#20）、`cfactor`（#21）→ `edsl_export() == 21`；
cat5：`e_colgen`（#18）→ `edsl5_export() == 18`。
總計 21+17+16+21+18 = 93。`cmd/main` 新增 5 條匯總定理
T-zdd/T-cc/T-cg/T-enc/T-zc-6 → 139 條。

### 30c.6 範疇5 結構重構與深層審計：消除孤島、衍生演算法與跨範疇橋接（2026-12-23）

以 MoonBit `v1.0.0-rc3` 現代語法（`#derive(Eq, Debug)`、`pub(open) trait OperadMorphism` / `operad_shape` / `impl ... with fn`、`guard`、列表推導 `[for ... => ...]`）
重寫範疇5 結構基底，使定理與演算法皆直接由已實作的數學結構與範疇 1–4 推演而出：

1. **Cat 1 ↔ Cat 5**：`TypedOp` 直接委派 `@markov` 矩陣／張量／編織／伴隨，並透過協變函子
   `op_from_markov(k) = kᵀ` 與編譯器 `circuit_from_markov_expr` 銜接 `@markov.Expr`；
   `Circuit` 真實操作元 AST（含 `CTrace`）衍生不動點代數優化器 `circuit_optimize` 與
   第一同構低秩瓶頸壓縮 `circuit_compress_rank`（入口強制形狀驗證＋最優 Kronecker 分階收縮 `circuit_flops`，`T5-typed-4a/b/c`、`T5-circuit-34`、`T5-br-1`）。
2. **有跡單範疇與回饋解算**：修正 `trace_vanishing_residual` 為真兩次 `partial_trace` 複合、
   將反自然性推廣至任意線性 `TypedOp`（`trace_dinaturality_op`），並實作 Elgot/Conway 矩陣回饋跡
   `feedback_trace = A + B(I−D)⁻¹C` 與 Neumann 收斂見證（`T5-trace-5a/b/c`）。
3. **Cat 2 ↔ Cat 5**：`Poly` 補全 Dirichlet 張量 `poly_tensor` 與真正態射 `PolyLens`（Yoneda 自然變換）
   並編譯為 `@optics.DynLens`；`dyncat.mbt` 改為連續定量殘差並橋接 `@optics.action_hom_residual`；
   `bisim.mbt` 橋接 `@optics.dyn_bisim`（`T5-br-2`）。
4. **Cat 3 ↔ Cat 5**：`tangent.mbt` 實作一般光滑切叢 `TangentMap`、自適應早停 `expm`、橋接 `@fep.motion_shift`/`motion_expmv_matrix`，
   並以 `markov_generator_flow` 連結連續時間馬可夫生成元流與 `sds.mbt`（O(log k) 快速冪＋`@fep.stationary` 橋接）；
   `dyncat.mbt` 置換纏繞子（重用 `org_embedding_op(h, n).adjoint()`）橋接 `@fep.sync_residual`（`T5-br-3`）。
5. **Cat 4 ↔ Cat 5 & 完整 Kalman 極小實現**：`OpenSys` 補全並聯 `opensys_parallel`、閉迴路 `opensys_feedback`、
   對偶 `opensys_dual`、一般可逆共軛 `opensys_conjugate`（`iface.mbt::gen_conjugacy_equivariant` 採 `O(n²)` 直接對角共軛），
   由 `@markov.orth_factor(O)` 與 Kalman 對偶雙趟正交投影衍生**完整 Kalman 極小實現 `opensys_minimize`**（同時消除不可觀測與不可控狀態、零損失降維，`T5-odsys-4a/b/c`）；
   多通道輸出軌跡橋接 `@sheaf.behaviour_glue` 時間區間層黏合，且確定性雙模擬精確等價於 `coarsen` 強可聚併性（`T5-br-4`）。

## 30d. 第四輪擴充：語言模型層 `lm/`（文字前端＋LM 六模組，對話模板不建）

> 檔案：`lm/norm.mbt`、`lm/bpe.mbt`、`lm/embed.mbt`、`lm/head.mbt`、`lm/decode.mbt`、
> `lm/pretrain.mbt`、`lm/corpus_data.mbt`、`lm/demo/main.mbt`；設計文件 `lm/README.md`。

### 30d.1 六模組與不變量

- **① 正規化 `normalizeText`**（`norm.mbt`）：UTF-8 清理＋基礎標點正規化。
  規則：智慧引號／破折號／省略號／中文標點→ASCII；全形 FF01–FF5E→ASCII 並小寫；
  控制字元（除 `\t\n\r`）／C1／私用區／`FFFD·FEFF·200B–200F·00AD`／非字元丟棄；
  空白統一為 `' '` 並摺疊、去頭尾；ASCII 大寫→小寫。回傳 `NormStats`（可審計）。
  定理：T-lm-norm-1（標點）、T-lm-norm-2（全形）、T-lm-norm-3（丟棄/摺疊）、T-lm-norm-5（冪等）。
- **② 預分詞 `preTokenize`**（`norm.mbt`）：詞字元（ASCII 英數／底線／非 CJK 標點區的
  非 ASCII）連續成 piece，其餘字元（標點/空白）各為獨立 piece。
  定理：T-lm-norm-4（三類 piece 不混類 ⇒ 合併不跨邊界）。
- **③ BPE 2048＋字元**（`bpe.mbt`）：詞表＝字元表 C（排序唯一）＋M=2048 merges＋`<unk>`；
  合併：重算配對頻次→取最大（平手 `(a,b)` 字典序）→賦 rank 與分數→全詞貪心套用；
  分詞器：字元序列起始→反覆合併最小 rank 配對（輸出唯一）；`bpe_token_string` 遞迴展開。
  定理：T-lm-bpe-1（展開一致＋分數表）、T-lm-bpe-2（編解碼來回＋unk）、
  T-lm-bpe-3（邊界不黏）、T-lm-bpe-4（確定性）、T-lm-bpe-5（2048 上限＋字元排序）。
- **④ 詞嵌入**（`embed.mbt`）：V×d 表以 `arena_alloc` 一次性配在 Arena 池（`TAG_ARENA`）；
  單 token＝1×d `subkernel` 視圖與 `zrow` ZView（同一緩衝）；`physical_equal` 別名見證。
  定理：T-lm-emb-1（Arena 別名＋zset 寫入回讀）、T-lm-emb-2（偏移 id·d、ZView.len=d）、
  T-lm-emb-3（row 與 zview 逐元素一致）。
- **⑤ 輸出投影**（`head.mbt`）：似然核 `likes[h]`（1×V，列隨機）＝軟門控計數＋`α·p1` 平滑；
  投影 `likes_proj[h]`＝對殘差 `ln likes[h] − ln p1` 做加權嶺迴歸 `(EᵀWE+λI)w_h = EᵀWr_h`
  （`@fep.solve_linear`），`zc_matmul_into` 算 `Z = E·Wᵀ`（H×V 寫進出緩衝），`softmax(Z+log p1)`；
  對數機率 `@fep.e_logtab`（`mk_logtab(1e-6,1,4096)`）查表，驚奇度 `@fep.e_surprise`。
  定理：T-lm-head-1（列隨機＋log_p1）、T-lm-head-2（投影忠實度）、
  T-lm-head-3（logtab 誤差界＋surprisal＝−ln P＋混合歸一）。
- **⑥ 解碼器**（`decode.mbt`）：bandit 主動推論＝cat3 Fep 實例；動作 a＝溫度列
  τ∈{0.9,0.95,1.0,1.1,1.25}、`likes_a[h][o] ∝ likes[h][o]^(1/τ)`、pref＝unigram p1；
  每步 `select_g`→`e_gfe`→`predict_out` Q 核→LCG 逆 CDF 採樣→mu := `gate(token)`。
  一致性自檢：c1 Q 隨機；c2 `g_collapse_residual`（G＝E_Q[−ln ν]）；
  c3 `g_decomp_residual`（G＝E[C]−E[A]）；c4 MC 2048 樣本經驗驚奇度 z-score < 5。
  定理：T-lm-dec-1..5（形狀、c1–c3、MC、生成合法性、確定性）。
- **預訓練管線**（`pretrain.mbt`）：語料→正規化→預分詞→BPE→unigram→PPMI（C=64 高頻上下文）
  →LCG 決定性投影 ℝ^16→行列歸一→k-means（H=16，最遠點加權初始化）→軟門控 `gate`
  →計數 `cnt[h][o]`→投影頭→驗證 NLL。定理：T-lm-pre-1..5。

### 30d.2 實測（`moon run lm/demo --release`，wasm，`results/lm_demo.log`）

| 指標 | 值 |
|------|-----|
| 語料 | 144602 chars（Alice in Wonderland，Gutenberg #11） |
| 正規化後 | 143127 chars；62043 pieces；2705 unique |
| 詞表 | 45 字元＋2048 merges＋unk = **2094** |
| token / 壓縮 | 64708 tokens（2.21 chars/token） |
| 驗證 NLL（後 20%） | unigram **4.112**／計數混合 **3.929**／投影混合 **3.965** |
| 投影忠實度 | mean&#124;proj−cnt&#124; = 2.52e-4 |
| 解碼一致性 | c1=true；c2=8.88e-16；c3=1.04e-13；c4（MC z）=1.75 |
| 生成 120 token | g_mean=3.073、surp_mean=3.056、c2_max=4.44e-16 |
| 執行時間 | 預訓練 2.8s（wasm release 全線 11s 含解碼） |

### 30d.3 失敗與權衡（誠實記錄）

1. `post_out` 貝氏濾波在長序列塌縮成 delta（第 60 步後只生成空白與引號）→ 改 `gate(token)` 編碼器回饋；
2. 溫度帶過寬（0.6..1.8）時 argmin G 永遠選最尖銳列 → 收窄至 1.0 附近；
3. 小樣本（1464 train tokens）計數似然略遜 unigram（3.83 vs 3.77）；12000 字元以上反超；
4. 投影頭為低秩對數線性逼近（d=16），維持 NLL 但多樣性有限；
5. 對話模板（項目 7）依指示暫不建。

### 30d.4 第四輪實作：多詞上下文狀態、容量、sheaf 視窗、特殊 token

> 檔案：`lm/state.mbt`（新）、`lm/head2.mbt`（新）、`lm/norm.mbt`/`bpe.mbt`/`decode.mbt`/`pretrain.mbt`（改）。

- **容量**：d=128、H=256；詞表 2099（＋5 特殊 token）。PPMI 右向（C=128）→ LCG 投影 ℝ^128；
  k-means 首中心修零列 bug＋確定性 jitter 平手破除（無空叢集：min 1／med 4／max 449）。
- **多詞上下文狀態**（`StateDyn`）：快層 leaky `x₁' = (ρI + γTᵀ)x₁ + (1−ρ)u`（ρ=0.1）、
  慢層 `x₂' = ρ₂x₂ + (1−ρ₂)x₁'`（ρ₂=0.02）、`y = d2s·x₁' + w₂ρ₂·x₂`（w₂=0.5）；
  兩層以 `@ops.opensys_series` 串聯（2H=512 狀態），系統矩陣 A 以 `@sheaf.bsr_from_dense`
  （bs=8，198 塊）稀疏存儲，每步 `@sheaf.bsr_matvec`；串聯殘差 1.3e-15、`e_bsr` 殘差 8.9e-16。
  T 過渡核由訓練段 leaky 支撐累積（列歸一＋閾值 0.15）。
- **投影頭**（`head_new2`）：截斷嶺迴歸（top-256 token 加權 Gram＋相對嶺 0.03）＋
  自然梯度校準（32 狀態×3 輪；截斷費雪 Kf=128；`@fep.sypack_pack` 上三角＋`@fep.e_sypack`
  packed matvec＋CG；對角阻尼 0.05，lr 0.5）。
- **解碼器 v3**：`mu = state_step(dyn, gate(o))`（帶遺忘因子連續遞推，取代 `mu := gate(token)`）；
  sheaf 滑動視窗（8 token 函式層截面，`@sheaf.fn_restrict`/`fn_eq`：週期 1→1.0、週期 2→0.5）
  ＋候選懲罰（重複 ×0.25/×0.1、bigram ×0.5、trigram ×0.25）；active-set 切片 Fep
  （top-16 狀態×top-256 token；`e_gfe` 125ms/步 → 6ms/步）。
- **特殊 token**：`special_tokens()`＝`<think>` `</think>` `<answer>` `</answer>` `<eos>`；
  `preTokenize` 最長優先整體成 piece；`bpe_train` 排除；`bpe_encode_piece` 單一 id；
  詞表佈局：字元／合併／特殊／`<unk>`。
- **第四輪實測**（`moon run lm/demo --release`，wasm，`results/lm_demo_v4.log`）：
  vocab=2099、tokens=64708、train_n=51766、d=128、hsz=256、t_blocks=198、t_saves=true；
  NLL unigram 4.1120／計數 3.4753／投影 3.6041（對照 v1：4.1119／3.9292／3.9646）；
  投影忠實度 4.84e-4；c1=true c2=8.9e-16 c3=2.2e-15 c4=1.91；
  切片捕獲質量 0.6747（狀態）／0.8445（token）；生成 120 token：g_mean=2.679、
  surp_mean=3.055、penalties=2、floods=0；預訓練 24.3s（全線 29.6s）。
- **測試**：lm 26→39 條（＋norm-6、bpe-6、state-1..4、head2-1..3、dec-6..7、pre-6..7）
  → 全套件 288 條（四後端 × debug/release 全綠）。

### 30d.5 第五輪實作：驚奇度門控 SSM×槽庫、<think> 閉環、線上 NG、8192 BPE、大語料

> 檔案（新）：`lm/ssm.mbt`、`lm/think.mbt`、`lm/online.mbt`、`lm/bpe_big.mbt`、`lm/pretrain5.mbt`、
> `lm/corpus/{corpus.mbt,moon.pkg}`、`lm/demo5/main.mbt`、`lm/train/main.mbt`、`lm/data/corpus.gz`（80 本、28.5MB）；
> （改）：`lm/decode.mbt`（SSM 解碼補丁：`decoder_new_ssm`）、`lm/state.mbt`。

- **驚奇度門控 SSM（`Ssm5`）**：廢除固定遺忘因子。`s̄_t = ema·s̄_{t−1} + (1−ema)·surp_t`；
  `g_t = σ((s̄_t − s0)/τ_s)`；`ρ_t = ρ_min + (ρ_max − ρ_min)(1 − g_t)`；
  `surp_t = −ln Σ_h μ_{t−1}[h]·likes1[h][o_t]`（`@fep.e_surprise` 同式）。每層以 `state_step_rho`
  （BSR matvec＋動態 ρ 修正）遞推；ρ_t ≡ ρ 時與 v4 逐位等價。
- **慢層粗粒化槽庫**：π : {0..H−1} → {0..K−1}（`@ops.mk_partition`，k-means 最遠點分槽）；
  商核 Ḡ = `@ops.coarsen_kernel`；缺陷 r = `@ops.e_coarsen`；每步 z = π_*(μ)、m ← λ·m + (1−λ)·z、
  z' = m·Ḡ、lift[h] = z'[π(h)]/|π(h)|、μ ← (1−w_slot)·μ + w_slot·lift。
- **多層 BSR 殘差堆疊**（ResNet 式）：`h_l = state_step_rho(layer_l, z_l, ρ_t)`、`r_l = h_l − z_l`、
  `acc += r_l`（`@fep.e_scratch` 就地）、`z_{l+1} ← h_l`（下一層輸入＝前一層輸出，非負）；
  `μ = normalize(acc)`；∑r_l 有界（|r_l|₁ ≤ 2）。L=1、w_slot=0 退化為 v4。
  ⚠ 首版把 signed 差分 `z_{l+1}=r_l` 饋入下一層 → 殘差爆炸 6e8；修正後 res_mean≈0.02–0.06。
- **`<think>` 主動推理閉環**（world 四機制移植）：多步規劃（active-set 切片 e_gfe 動作 a = 溫度列、
  受限母 LP `@ops.cg_solve`＋定價 `@ops.e_colgen` 憑證）／矛盾偵測（sheaf 滑動視窗殘差 ∨ 層塌縮殘差）／
  矛盾回溯（回溯點 jmax＝殘差 argmax；反事實餘量 margin = ln p(o_alt) − ln p(o_chosen) → accept/abstain）。
- **推理期線上自然梯度**（`OnlineNg`，快權重 ΔW）：`p_h(o) = softmax_o((W_h+ΔW_h)·e_o + ln p1[o])`；
  `g_h = (1/mass)·Eᵀ(p̄−t̄)`；`F_h = Eᵀ diag(p̄|top-Kf) E − (Eᵀp̄)(Eᵀp̄)ᵀ + damp·I`；
  `@fep.sypack_pack` 上三角＋CG（`@fep.e_sypack`）解 `F_h Δ = g_h`；`ΔW ← ΔW − lr·Δ`。
- **增量 BPE 8192**：`bpe_word_freq`（串流計頻，迭代器＋pushback；不展開 Char 陣列）→
  `bpe_train_freq`（自寫最大堆＋配對計數 f·m 遞減/加新，與 v4 `bpe_train` 等價 T-lm-bpebig-1）→
  `bpe_encode_prefix`（嚴格截斷）。⚠ 大語料 `to_array()`（75.8M 字元 ≈300MB）曾 OOM，全部改串流。
- **語料 I/O**：`lm/corpus` 套件（`load_gzip_text`/`exists`/`size_of`；async fs＋gzip＋utf8；
  `options allow-experimental-packages`）＋`lm/data/corpus.gz`（80 本 Gutenberg、raw 77.1MB；
  每本 `***** BOOK <id> START/END *****` 標記）＋`corpus_manifest.txt`。
- **第五輪實測 1 — Alice（`moon run lm/demo5 --release --target native`）**：
  vocab=2099、tokens=64708、L=2、K=16、w_slot=0.05；NLL unigram 4.1120／計數 3.4939／投影 3.6079；
  退化配置（L=1、K=0、ρ 固定 0.1）**3.475348065039075 與 v4 逐位相等**；mean_rho=0.1275、ssm_res_mean=0.0309；
  解碼 c1=true c2=8.9e-16 c3=4.9e-15 c4=1.93；生成 120 token：g_mean=2.648、surp_mean=2.861；
  `<think>`：accept=2、backtracks=2、lp_gap=0；線上 NG 3 步：3.5751→3.2898（Δ=0.2853、cg_resid=1.9e-11）；
  eDSL 見證：coarsen=0.9915、sypack=0、bsr=2.2e-16、odsys=1.4e-17、zview=0、colgen_gap=0。
- **第五輪實測 2 — 大語料（`moon run lm/train --release --target native`，`/home/user/results/lm5_train.log`）**：
  80 本 75,785,887 chars → BPE 8192（vocab=8349）→ tokens=2,000,000（train 1,600,000）；
  d=128、H=256、L=2、K=16；t_blocks=234（t_saves=true）；NLL（stride 16，399,999 樣本）
  unigram 4.7232／**計數 3.8782**／投影 4.2540；mean_rho=0.0864、ssm_res_mean=0.0239、slot_defect=0.9846；
  解碼 c1=true c2=4.4e-16 c3=2.2e-15 c4=1.99；生成 g_mean=3.161、surp_mean=3.652、floods=0；
  `<think>` accept=3、backtracks=3、res_max=0.0518；線上 NG 3 步 4.1724→3.5004（Δ=0.6719）；
  預訓練 382s（全線 483s）。
- **測試**：lm 39→**59 條**（＋ssm 6、think 4、online 4、bpebig 3、p5 3）＋新套件 `lm/corpus` 2 條
  ＝61（`-p lm`）；全套件 **310**（wasm/native；wasm-gc/js 不含 corpus 為 308）四後端 × debug/release 全綠。

## 30e. 第六輪擴充：神經張量融合層 NTF（`ntf.mbt` 等 6 檔，+7 eDSL → 100）

### 30e.0 定位與動機（不另開範疇）

NTF 屬**範疇2（參數化態射／雙向光學）**（修訂二版由範疇1 搬入），不新增範疇；它新增的是一條通道：

```
   觀測張量 K ──(1) 譜分解──► 譜 (σ, u, v)
                │
                ├─(2) 自由能最小化（低維譜上，成本 ∝ r 而非語料長度）
                │      σ* = argmin [ ½(σ−a)² + λ ln(σ+ε) ]   … T-ntf-1
                │
                ├─(3) 奇異值自動補全（未觀測模態 ← 容量先驗 σ̄）… T-ntf-2
                │
                ├─(4) δ-截斷 → 恰當 bond 維度 r                  … T-ntf-5
                │
                └─(5) 正交投影 P = QᵀQ → 神經張量儲存            … T-ntf-3
                                       讀出 K̂ = Σ_{t<r} σ*_t u_t v_tᵀ
```

**為何要「兩段式」**：自由能單獨學習必然容量不足（譜收縮使 Σσ*² < Σσ²，
κ = 1 − ρ > 0，T-ntf-4），而張量儲存容量受 bond 維度限制；把「快而小」的
自由能學習結果投影到正交基上儲存，即同時取得**學習速度**與**容量守恆**
（投影後 ρ = 1）。這正是「自由能容量不足」之解。

### 30e.1 定理 T-ntf-1（自由能譜駐點）

設譜泛函
$$F(\sigma)=\tfrac12\sum_i(\sigma_i-a_i)^2+\lambda\sum_i\ln(\sigma_i+\varepsilon),\quad \lambda\ge0,\ \varepsilon>0 .$$
逐模態分離，駐點方程為
$$(\sigma-a)+\frac{\lambda}{\sigma+\varepsilon}=0 \;\Longleftrightarrow\; (\sigma-a)(\sigma+\varepsilon)+\lambda=0 .$$
取正根：

$$\boxed{\ \sigma^*(\lambda)=\tfrac12\Big[(a-\varepsilon)+\sqrt{(a+\varepsilon)^2-4\lambda}\Big]\ }$$

性質（皆可執行核對，`fe_stationary_residual`）：
1. **λ = 0 還原**：σ*(0) = a（無收縮）；
2. **嚴格單調**：dσ*/dλ = −1/√((a+ε)²−4λ) < 0；
3. **湮滅**：λ > (a+ε)²/4 時判別式 < 0 ⇒ σ* = 0（該模態被自由能耗盡）；
4. **非負與有界**：0 ≤ σ* ≤ a；
5. 二階條件：F'' = 1 − λ/(σ+ε)² > 0 於駐點（當 λ ≤ (a+ε)²/4 且 σ ≥ …）——
   測試以 F(σ*) ≤ F(σ* ± δ) 直接核對極小性，避免只驗一階條件。

### 30e.2 定理 T-ntf-2（奇異值自動補全）

給門檻 τ，模態 i 為**已觀測**若 σ_i > τ，否則視為**未觀測**並以容量先驗
σ̄（已觀測譜之均值）代入 a_i。補全張量

$$\hat K=\sum_i \sigma_i^*(\lambda)\,u_iv_i^{\top}.$$

**命題**：(i) λ = 0 時，前 r_obs 個模態精確重建 K（已觀測分量不被擾動）；
(ii) 未觀測模態之譜值 σ* > 0，且其方向 (u_i, v_i) 落於 K 之正交補空間，
故 ‖K̂‖² − ‖K‖² = Σ_{未觀測} σ*² > 0（**容量被補回**）。
證明要點：σ = 0 時 u_i 為 K·Kᵀ 之零特徵向量、v_i 由標準基經 Gram–Schmidt
正交化補全（`svd_small`），故 (u_i v_iᵀ) 與已觀測模態在 Frobenius 內積下正交。

> **工程註記**：奇異值以 ‖Kᵀu_i‖ 直接量測而非 √(Jacobi 特徵值)。後者對近零
> 模態會把 1e-16 的特徵值誤差放大為 1e-8 的譜誤差（√ 的病態），使「零模態」
> 被誤判為已觀測——此為實作時發現並修正的數值缺陷。

### 30e.3 定理 T-ntf-3／T-ntf-4（正交投影儲存與容量恢復）

設 Q 為 r×n 行正交基（修正 Gram–Schmidt，經兩輪正交化抑制漂移），
P = QᵀQ。則

1. **冪等**：P² = Qᵀ(QQᵀ)Q = QᵀQ = P；
2. **自伴**：Pᵀ = P；
3. **殘差正交**：⟨K − PK, PK⟩ = ⟨K, PK⟩ − ‖PK‖² = ⟨K, K⟩_P − ‖PK‖² = 0；
4. **無損**：rank K ≤ r ⇒ K 之列空間 ⊆ span(Qᵀ) ⇒ PK = K。

**容量定理**：自由能階段儲存 K_F = Σ σ*_t u_t v_tᵀ 滿足
ρ_F = ‖K_F‖²/‖K‖² = Σσ*²/Σσ² < 1（λ > 0），κ_F = 1 − ρ_F > 0；
投影儲存 K_P = PK 滿足 ρ_P = 1、κ_P = 0（rank K ≤ r 時）。
兩者之差即 NTF 的價值：**自由能負責「快」，投影負責「不漏」**。

### 30e.4 定理 T-ntf-5（張量網絡維度選擇）

對 d 模態張量 T ∈ ℝ^{n_1×…×n_d}，第 k 展開矩陣 T_{(k)} 之秩 r_k 為 TT bond
維度之下界（展開秩引理）：r_k ≥ rank(T_{(k)})，等號可達。

**δ-截斷算法**（`bond_choose`）：取最小 r 使尾譜能量
$$\sum_{i\ge r}\sigma_i^2\le\delta\sum_i\sigma_i^2 .$$
於是重建誤差 ‖K − K_r‖²_F = Σ_{i≥r}σ_i² ≤ δ‖K‖²_F（Eckart–Young 精確式，
見 T-ntf-7），且參數量

$$\#\mathrm{TT}=\sum_{k=1}^{d} r_{k-1}\,n_k\,r_k \;\ll\; \prod_k n_k=\#\mathrm{dense}$$
（例：n = (4,4,4)、r = (2,2) ⇒ 32 vs 64）。融合層句柄 `NtfLayer` 以
(dims, bonds, u, q, sigma, λ) 記錄此選擇，`ntf_layer_params` 給出計數。

### 30e.5 三種空間 → 三種演算法（定理的計算機抽象）

沿用 `linalg.mbt` 第一同構定理 f = m∘e 之三種特化，將其套用於「學習→儲存」：

| 空間 | 演算法 | 數學內容 | 定理 |
|------|--------|----------|------|
| **正交空間** | A1 `ntf_orth_store` | 修正 Gram–Schmidt 建 Q，投影 P = QᵀQ 儲存；極小範數性質 | T-ntf-3 |
| **對偶空間** | A2 `ntf_dual_step` | 誤差梯度 E = K − T 在伴隨空間回投 PE = P·E；最優步長 η* = ⟨PE,E⟩/‖PE‖² | T-ntf-6 |
| **商空間** | A3 `ntf_quot_compress` | 譜截斷 = 商映射 K ↠ K_r（核之補空間被商掉）；Eckart–Young 精確 | T-ntf-7 |

**T-ntf-6（對偶伴隨步）**：P 自伴且冪等 ⇒
⟨PE, E⟩ = ⟨E, PᵀE⟩ = ⟨E, PE⟩ = ‖PE‖²（配對恆等式）。
最小化 φ(η) = ‖E − ηPE‖² 得 η* = ⟨PE,E⟩/‖PE‖²，且
‖E'‖² = ‖E‖² − ⟨PE,E⟩²/‖PE‖² ≤ ‖E‖²（Cauchy–Schwarz 取等 ⇔ E ∈ range(P)），
故**單調下降**、且 E ∈ range(P) 時**一步歸零**。

**T-ntf-7（商空間壓縮）**：rank-r 截斷之丟棄能量
‖K − K_r‖²_F = Σ_{i>r}σ_i²（精確等式，非不等式）；K ↦ K_r 即
X ↠ X/ker 之商映射代表，限制於觀測模態即 T-ntf-sec-1 之左逆。

**T-ntf-8（三演算法同構）**：對同一 rank-r 目標，三條路徑之重建殘差一致
（差 < 1e-12）——正交 A1 給 K·P、對偶 A2 由零張量一步給 K、商 A3 給 K_r，
三者於 rank ≤ r 時同為 K。

### 30e.6 定理 T-ntf-9（底層：V128 f64x2 FMA 與 Tile 分塊）

- **硬體加速**：內積與軸加以 `f64x2`（128-bit、2 lane、雙精度）與
  `f64x2.relaxed_madd`（融合乘加）實作；奇數長度以純量尾段補齊。
  等值性：|dot_v128(x,y) − dot_v(x,y)| / max(1,|dot_v|) < 1e-12（四後端）。
  FMA 之捨入與分離乘加不同，故比較以**相對殘差**而非位元相等。
- **Tile 分塊**：`ntf_block_project(k, q, bs)` 以列塊 bs 計算座標 C = K·Qᵀ 再
  回投 C·Q，與 naive 投影逐元素等值（< 1e-12）；工作集 = min(bs, rows)。

### 30e.7 分配到既有範疇之三條新語法

- **範疇2 `e_ntf_lens`**（`optics/ntf_lens.mbt`）：融合層即貝氏透鏡
  get : K ↦ K·Qᵀ、put : C ↦ C·Q；T-ntf-lens-1 put∘get = id（r ≥ rank K）；
  T-ntf-lens-2 自由能收縮律 ρ ≤ 1。
- **範疇3 `e_ntf_free`**（`fep/ntf_free.mbt`）：對偶空間自由能步（T-ntf-6 之
  FEP 版本），委派範疇2 之 `@optics.ntf_dual_step`（單一真實來源）。
- **範疇4 `e_ntf_section`**（`sheaf/ntf_section.mbt`）：部分張量是「觀測站點之
  截面」，補全即黏合；**限制必須在融合層座標中定義**（黏合後譜可退化為多個
  等值 σ̄，退化譜之重分解不唯一 ⇒「取首模態」不再是黏合之左逆）；
  T-ntf-sec-1 restrict_r(glue(s)) = s（λ = 0）、T-ntf-sec-2 容量單調、
  T-ntf-sec-3 r_obs 計數與滿維黏合。
- **範疇5 `e_ntf_sched`**（`ops/ntf_sched.mbt`）：T-ntf-9 之排程面
  （等值、lane 覆蓋率、工作集上界）。

### 30e.8 預訓練暫停（`lm/pause.mbt`，T-lm-pause-1..2）

第四／五輪之預訓練軌道（`lm_pretrain`／`lm5_pretrain`，77MB 語料 → 2M tokens，
native release ≈ 382s）**暫停**：級聯與回饋未改善 held-out NLL（見 README
「失敗與權衡」），而 NTF 路線之學習成本由譜維度 r 決定、不隨語料線性增長。
暫停為**單一開關**：`pretrain_paused() = true` ⇒ `moon run lm/train` 立即
`@@PAUSED` 退出；既有預訓練函式與已訓練狀態**凍結保留、行為不變**，故
測試仍全數通過、解碼與示範不受影響。

### 30e.9 內部整頓（去重 · 清死碼 · 除錯）

- **去重**：對偶步（`fep/ntf_free.mbt` → `@markov.ntf_dual_step`）、
  自由能收縮儲存（`optics/ntf_lens.mbt` → `ntf_fe_store`，同套件）、
  分塊投影（`ops/ntf_sched.mbt` → `@optics.ntf_block_project`）皆委派範疇2（修訂二版）；
- **清死碼**：移除 6 個孤兒函式（v4 遺留 `lm_online_context_adapt`、
  `online_new_for_model`；預訓練專用之 `lm5_audit`、`lm5_to_v4_config`；
  `head2_cfg_default`、`head2_seq_nll`）；
- **除錯（術語）**：coalgebra 誤譯「煤炭數」→「餘代數」、`linalg.mbt`
  「Colesky–Jordan」→「Gauss–Jordan」、「駻留／學取」→「駐留／存取」；
- **數值缺陷修正**：奇異值改以 ‖Kᵀu‖ 量測（見 §30e.2 工程註記）；
- **覆蓋率**：`moon coverage analyze` 1780 未覆蓋行 / 114 檔（新程式碼
  `ntf.mbt` 及其 4 個範疇檔皆不在未覆蓋前 20 名內）。

## 30f. 第七輪擴充：幾何尾巴 · tcore 不物化 · 快慢奴役（+3 eDSL → 103）

### 30f.0 定位：三個缺口，三個模組（仍不另開範疇）

第六輪的 NTF 層把「自由能學習 → 正交投影 → 張量網絡儲存」打通，留下三個缺口：

1. **被截掉的尾巴沒有數學身分**。δ-截斷在 r 處切一刀，`Σ_{i>r} σ_i²` 的能量憑空消失，
   「容量守恆」無從談起——這正是使用者所說「自由能容量不足」的第二個來源。
   第七輪改以**幾何尾巴** `σ̂_{r+j} = c·σ_r·ρ^j` 補齊（`ntf_tail.mbt`）。
2. **投影路徑仍會物化 rows×cols 的 K̂**。融合投影 `Qᵀ(σ̂ ⊙ (Uᵀ x))` 的兩次收縮若能全程
   只讀打包因式，則從頭到尾不存在 dense 張量——省下的是**搬運**而非僅是乘法
   （`ntf_tcore.mbt`）。
3. **「自由能快、儲存慢」只是口號**。融合層有兩個時間尺度：自由能最小化（快變量，
   速率 α_f）與張量網絡儲存（慢變量，僅序參數，速率 α_s）。第六輪只有一個更新率，
   等於假設 α_f = α_s；第七輪把兩者分離並補齊奴役（slaving）數學（`ntf_slave.mbt`）。

三支各配一條定理鏈，並依「定理 → 正交／對偶／商三空間」慣例登記到既有五範疇：
`e_ntf_tail`（範疇1 高階 #25）、`e_ntf_tcore`（範疇1 底層 #26）、
`e_ntf_slave`（範疇3 高階 #18）。

### 30f.1 幾何尾巴：守恆、二分、下溢（T-ntf-tail-1..4）

**模型**。固定 `c > 0`（呼叫者給定，預設 1），令 `a = c·σ_r`（σ_r 為最後一個保留奇異值），
尾巴譜為 `σ̂_{r+j} = a·ρ^j (j ≥ 1)`。尾巴能量

```
E(ρ) = Σ_{j≥1} (a ρ^j)² = a²ρ² / (1 − ρ²),   ρ ∈ [0,1)
```

**T-ntf-tail-1（存在唯一與二分收斂）**。`E'(ρ) = 2a²ρ/(1−ρ²)² > 0`（ρ>0），
`E(0)=0`、`E(ρ)→+∞ (ρ→1⁻)`，故對任意 `E_tail := Σ_{i≥r} σ_i² > 0`
存在唯一根 `ρ* ∈ (0,1)`。反解得**閉式證書**

```
ρ* = √( E_tail / (E_tail + a²) )
```

二分法維持不變量 `E(lo) ≤ E_tail ≤ E(hi)`，每步把區間減半（T-ntf-tail-2），
殘差 `|E(ρ_k) − E_tail| / max(1, E_tail) ≤ 2^{−k}`。實作以閉式證書交叉核對二分結果
（`geo_rho_closed` vs `geo_rho_bisect`，殘差 < 1e-9），二者互為獨立路徑，
不是由構造恆等的比較。

**T-ntf-tail-3（數值下溢截斷）**。只保留 `σ̂_{r+j} ≥ uf` 的項；由
`aρ^j ≥ uf ⇔ j ≤ ln(uf/a)/ln ρ`（ln ρ < 0）得

```
J = min( cap, ⌊ ln(uf/a) / ln ρ ⌋ )
```

- **殘項界**。被截掉的是幾何餘項
  `R = Σ_{j>J} (aρ^j)² = (aρ^{J+1})²/(1−ρ²)`。若下溢未觸發（`aρ^{J+1} < uf`），
  則 `R < uf²/(1−ρ²)`。
  > **實作踩過的坑（已修正）**：初版把 `uf²/(1−ρ²)` 當成**通用**界，於是當 `J` 被
  > 方向數 `cap` 截住時（本測試 cap=4，實際幾何長度 20），殘項由 `ρ^{J+1}` 而非 `uf`
  > 決定（實測殘項 3.9e-3 ≫ 1.3e-12），斷言必然失敗。教訓：**下溢界只在「下溢是唯一
  > 截斷原因」時有效**；通用界必須用幾何餘項本式。`geo_trunc_bound` 已改為本式，
  > 下溢界退化為其推論。
- **沖零**。`σ̂ < uf` 一律寫 0，避免 denormal 在 FMA 路徑上掉速；`geo_tail_values`
  與 `geo_tail_energy_actual` 分別給出「沖零後」與「幾何和」兩條能量路徑供核對。

**T-ntf-tail-4（正交補方向與能量可加）**。第 `r+j` 個尾巴模態取 `svd_small` 補全出的
正交補方向（`u_j ∈ span{u_1..u_r}^⊥`，`v_j` 同理），於是

```
⟨K_core, K_tail⟩_F = 0,   ‖K_core + K_tail‖² = ‖K_core‖² + ‖K_tail‖²
```

`geo_orthogonality_residual(layer, r_core)` 同時量測「內積為 0」與「能量可加」兩式；
把尾巴模態改成任意非正交方向即破壞兩式（可證偽）。

`ntf_fuse_geo(k, λ, ε, τ, δ, c, uf, iters)` 串起整條鏈：自由能收縮（`ntf_spectrum_prime`）
→ δ-截斷定 r → 幾何尾巴定 ρ（二分＋守恆）→ 下溢定 J → 擴展層 `NtfLayer`。

### 30f.2 tcore：打包、雙緩衝、不物化 FMA（T-ntf-tcore-1..4）

**佈局**。把 TT 因式打包為單一連續緩衝 `buf = [σ:n][u:n×rows][q:n×cols]`（行主序），
雙緩衝即 `TCore{buf, buf2, active, pending}`（`pending` 記錄哪塊緩衝持有未發布的暫存寫入）。

**T-ntf-tcore-1（不物化等值）**。二次型有兩種計算圖：

```
物化： K̂ = U diag(σ̂) Qᵀ,  xᵀK̂y
不物化： z = Qᵀy,  z' = σ̂ ⊙ (Uᵀx),  ⟨z', z⟩
```

同一多線性映射的兩種收縮次序，故數值相等（浮點捨入級差異）。
`tcore_quad_residual` 與 `tcore_energy_residual` 以物化參考逐項核對，殘差 < 1e-12；
全程 `rows×cols` 的張量從未配置——**省下的是搬運，不只是乘法**。

**T-ntf-tcore-2（雙緩衝對合）**。`tcore_stage_sigma` 只寫**非作用中**緩衝，
故 staging 對所有讀取不可見（能量不變）；同一輪的多次寫入累積在同一塊緩衝
（僅首次整塊複製作用中內容），`tcore_swap` 交換 active 指標時一次發布，
`swap∘swap = id`（對合）。寫入路徑因此不需要鎖，也不需要就地改寫作用中資料。
發布後須在 `tcore_swap` 回傳的視圖上繼續暫存：舊視圖的非作用中緩衝就是已發布的那一塊。

**T-ntf-tcore-3（搬運節省）**。打包長度 `n(1 + rows + cols)` vs 稠密 `rows·cols`；
低秩 `n ≪ min(rows,cols)` 時比值 < 1（8×8 低秩實測 < 0.5）。這是 T-ntf-5
「參數嚴格節省」的**流量**版本：不只參數量少，每個投影步驟的記憶體流量也少。

**T-ntf-tcore-4（下溢沖零誤差界）**。把 `σ̂_k < uf` 沖 0 造成的能量差
`≤ Σ_k (σ̂_k)² < n·uf²`，實作以 `uf²·n` 檢驗且沖零計數 ≤ n。

**V128 FMA**。`dot_range_v128(x,xo,y,yo,n)` 為全庫唯一的 FMA 內積核
（`f64x2_splat` + `f64x2_replace_lane` 組 lane、`f64x2_relaxed_madd` 融合乘加、
奇數尾段走純量）；`dot_v128` 已改為**委派**它（見 30f.5 之去重）。

### 30f.3 快慢奴役：兩時間尺度學習（T-ntf-2ts-1..5）

**模態分解後的座標系**。融合層 `K ≈ Σ_{i≤r} σ_i u_i v_iᵀ`。令 `a_i` 為自由能階段的
目標譜值，`s_i` 為**儲存**端的慢變量（只有序參數 `i < r` 有慢變量），`f_i` 為**自由能**
端的快變量。兩個時間尺度：

```
快（自由能最小化）  df_i/dt = α_f (s_i − f_i)
慢（張量網絡儲存）  ds_i/dt = α_s (a_i − s_i)   （i < r；i ≥ r 時 s_i ≡ 0，f_i 自由衰減）
```

**T-ntf-2ts-1（快變量指數收斂）**。`f(t) − s(t) = e^{−α_f t}(f(0) − s(0))`（s 常數時），
離散 Euler 核為 `(1 − α_f dt)^k`；實作以 `slave_run` 一步與解析核比對
（α_f = 5、dt = 0.1 ⇒ 因子恰為 0.5）。

**T-ntf-2ts-2（絕熱消去界）**。ε := α_s/α_f → 0 時快變量被「消去」，
`f → s`，慢系統退化為 `ds/dt = α_s(a − s)`。偏離量滿足

```
|f_i − s_i| ≤ (α_s/α_f) · ‖s − a‖_∞ = ε‖s − a‖_∞
```

故**誤差 ∝ 1/α_f**（α_f 加倍 ⇒ 誤差減半）。此即使用者要求的「自由能快速學習、
張量網絡慢慢儲存」之量化依據：α_f 越快，自由能端越「準地」役使於儲存端。

> **離散修正（誠實記錄）**：Euler 離散下 `e_n = f_n − s_n` 滿足
> `e_n = (1−α_f dt)(e_{n−1} − Δs_n)`，穩態量值為
> `|e_∞| = (1 − α_f dt) · α_s‖s − a‖ / α_f`。初版以 `dt = 0.01、α_f ∈ {25,50}`
> 量測比值得 **3.03**（不是 2），正是 `(1−0.25)/(1−0.5) = 1.5` 的離散因子；
> 修正為 `dt = 1e-3`（`α_f dt ≤ 0.05`）後比值 **2.0x**，與連續極限一致。
> 定理陳述的是連續極限，測試須先把離散修正壓到 `O(dt)` 以下才量標度。

**T-ntf-2ts-3（兩時間尺度 Lyapunov）**。取

```
F(f,s) = ½ Σ_{i<r} (f_i − s_i)² + ½ Σ_{i<r} (s_i − a_i)² + ½ Σ_{i≥r} f_i²
dF/dt = −α_f Σ_{i<r}(f_i − s_i)² − α_s Σ_{i<r}(s_i − a_i)² − α_f Σ_{i≥r} f_i² ≤ 0
```

故 `F` 沿軌道單調不減（等號僅在 `f = s = a` 且 `f_{i≥r} = 0`）。`slave_lyapunov_violation`
逐步檢查 `F_{n+1} ≤ F_n`（離散 Euler 在 `α_f dt ≤ 1、α_s dt ≤ 1` 下亦然），
違反量 > 0 即報錯。

**T-ntf-2ts-4（序參數歸屬）**。被役使模態的能量佔比

```
share(r) = Σ_{i≥r} σ_i² / Σ_i σ_i²
```

`share(r) ≤ δ ⇔ r ≥ bond_choose(σ, δ)`：**序參數個數恰為 bond 維度**。
奴役不是額外參數，它與 TT 截斷共用同一個 r。

**T-ntf-2ts-5（吸引流形）**。快慢比 ε 小時軌道被吸到準穩態流形 `M = {f = s}` 的
`O(ε)` 鄰域（Tikhonov 定理之離散版）；實作以 `slave_manifold_residual` 量測
`max_{i<r}|f_i − s_i|`，須為步長量級 `O(dt)`。`slave_from_layer(layer, r, …)`
以層譜啟動；`r = n` 為退化情形（`share = 0`，無役使），`r < n` 才真正觀察到奴役。

### 30f.4 定理 → 三種演算法 → eDSL 落點

| 空間 | 演算法 | 幾何尾巴／tcore／奴役之對應 | eDSL |
|---|---|---|---|
| 正交 | A1 正交投影儲存 | 尾巴取正交補方向（T-ntf-tail-4）；tcore 不物化等值（T-ntf-tcore-1） | `e_ntf_tail`、`e_ntf_tcore` |
| 對偶 | A2 對偶空間自由能步 | 快變量 = 對偶變量（自由能梯度流）；慢變量 = 原變量（儲存） | `e_ntf_slave` |
| 商 | A3 商空間壓縮 | 幾何尾巴 = 商掉被截子空間後的**解析殘項**（不再丟棄能量） | `e_ntf_tail`（`share`/`J`） |

三者共用 `ntf_spectrum_prime` 這一個譜前處理（觀測判定＋σ̄ 補全＋自由能收縮），
不另立第二條真實來源。

### 30f.5 本輪審核（摘要；全文見 `AUDIT-第七輪.md`）

- **修正 1**：`geo_trunc_bound` 由下溢界改為幾何餘項界（見 30f.1 之坑）。
- **修正 2**：`svd_small` 補全失敗原會靜默留下零列（破壞 `vt` 行正交、污染所有幾何量），
  現改為顯式 `abort`。
- **修正 3**：`fe_stationary_residual` 原在「有正駐點但被夾到 0」時回報 0（把 KKT 缺口
  藏起來），現只在真正湮滅（`disc ≤ 0`）時回 0。
- **修正 4**：`dot_v128` 與 `dot_range_v128` 是同一 FMA 核的兩份實作 → 前者改為委派。
- **修正 5**：`slave_from_layer` 原寫死 `r = n`（恆無役使），現顯式接收 `r`。
- **去重**：tcore staging 的複製迴圈抽出 `tcore_stage_copy`（單一實作）。
- **死碼**：新增三檔之 `pub fn` 全部有呼叫端（測試/定理報告）或為 eDSL 匯出；
  五範疇 `iface.mbt` 的 `dsl_*`／`core_*` 轉發層經查為**文件化的對外表面前瞻**
  （README 容器圖列舉），非孤兒，保留。

## 31. 線路圖圖解（Mermaid）

對應 §30 之線路圖操作元與跡公理；以 Mermaid 繪製（GitHub 原生渲染）。

### 交換律（interchange）：兩條路徑同型

```mermaid
flowchart TB
    subgraph L["左式：(f′⊗g′) ∘ (f⊗g)"]
        direction LR
        AC1["A ⊗ C"] -->|"f ⊗ g"| BD1["B ⊗ D"]
        BD1 -->|"f′ ⊗ g′"| EG1["E ⊗ G"]
    end
    subgraph R["右式：(f′∘f) ⊗ (g′∘g)"]
        direction LR
        AC2["A ⊗ C"] -->|"f′ ∘ f"| EG2["E ⊗ G"]
        AC2 -->|"g′ ∘ g"| EG2
    end
    L ===|"殘差 = 0"| R
```

### 融合重寫與恆等線（fuse / id-wire）：插入 id 與邊界融合不變語意

```mermaid
flowchart LR
    subgraph S1["原鏈 f ; g"]
        direction LR
        a0["A"] -->|"f"| b0["B"] -->|"g"| c0["C"]
    end
    subgraph S2["頭部插 id_A"]
        direction LR
        a1["A"] -->|"id"| a2["A"] -->|"f"| b1["B"] -->|"g"| c1["C"]
    end
    subgraph S3["邊界融合：g∘f 壓成單算子"]
        direction LR
        a3["A"] -->|"g ∘ f"| c3["C"]
    end
    S1 ===|"語意不變"| S2
    S2 ===|"融合重寫"| S3
```

### 跡公理：曳尾（yanking）與消去 II（vanishing）

```mermaid
flowchart LR
    subgraph YK["曳尾：Tr^Y(τ_{X,Y}) = id_X"]
        direction LR
        p1["X"] -->|"τ_{X,Y}"| p2["Y ⊗ X"]
        p2 -->|"Tr^Y"| p3["X"]
        p1 -.->|"≡ id"| p3
    end
    subgraph VN["消去 II：Tr^{X⊗Y} = Tr^X ∘ Tr^Y"]
        direction LR
        q1["(X ⊗ Y) ⊗ Z"] -->|"Tr^{X⊗Y}"| q2["Z"]
        q1 -->|"Tr^X 後 Tr^Y"| q2
    end
```

### 層語意 vs 鏈語意（layer / chain）：單元素層退化為鏈

```mermaid
flowchart LR
    subgraph CH["鏈語意 chain_semantics：序列複合"]
        direction LR
        h0["id_b"] --> h1["f : a→b"] --> h2["g : b→c"] --> h3["h : c→d"]
    end
    subgraph LY["層語意 layer_semantics：層內張量、層間複合"]
        direction LR
        l1["L₁ = id ⊗ f"] --> l2["L₂ = g ⊗ id"] --> l3["L₃ = h"]
    end
    CH ===|"單元素層：L_i ≅ 鏊段"| LY
```

### 雙向管線環流（pipe）：Envelope 表示重鑄

```mermaid
flowchart LR
    X0["Envelope@源"] -->|"push → 目標 glue↔release"| X1["Envelope@cat2"]
    X1 -->|"push"| X2["Envelope@cat3"]
    X2 -->|"push"| X3["Envelope@cat4"]
    X3 -->|"push"| X4["Envelope@cat5"]
    X4 -->|"pull → 源 glue↔release"| X5["Envelope@源"]
    X5 -.->|"roundtrip 往返律"| X0
```

---

## 編碼約定（第四代：三保留 + 三新增，`encoding.mbt`；全域位元遮罩已廢除）

第三輪編碼重構（`encoding.mbt` 檔頭有完整規格）：
**已廢除全域位元遮罩**（洞位恒 0 的 2^{maxbit+1} 編碼）——原 `mask_size(m)=2^{最高位+1}`
與「洞位恒 0」語意已全面替換為**緊密 rank 打包**；presheaf/blanket/causal/sheaf 之
所有邊緣表皆為 2^{|m|} 緊密表（`mask_size(m) = 2^{|m|}`）。

保留三套：
1. **主序乘積編碼**（kproduct 的 marginal/indep/kl）：`col = x·|Y| + y`（TAG_PROD）。
2. **緊密 rank 打包**（bn_joint CPD、ci_glue 的 K_B/K_C、`collect_marg/restrict/glue2/
   certify_inconsistent/ipfp/keep_marg`）：`mask_size(m) = 2^{|m|}`、
   `rank = Σ 2^{rank_in_mask}`；跨界經 `rank_of(key, mask)`/`expand_key(t, mask)` 互轉
   （白箱測試固定 `rank_of(5,5)=3`、`rank_of(4,6)=2`；T-enc-1 證互逆）（TAG_RANK）。
3. **函式層/點世界**（`sheaf/` 之 site/descent/stalk/sheafify/geom/behaviour）：
   截面 = 長 n 向量（`fn_restrict` 外點清零）、開集 = 遮罩、
   恆等檢查 `fn_eq`；與分佈世界（緊密 rank 表、`collect_marg` 投影）分檔不混用。

新增三套 + 標籤：
4. **雙生序列節點序**（TwinSeq，TAG_TWIN）：二部孿生圖之 2n 位元序列節點排序，
   事實副本在前（0..n−1）、反事實副本在後（n..2n−1）；`causal.twin_joint` 的
   col 編碼即此序，與 `twinseq_col(fact, cf)` 一致（T-enc-5 見證）。
5. **CSR 競技場**（Arena，TAG_ARENA）：一次性配置的共享池，切片視圖零拷貝；
   `Kernel` 由其 `mk_view` 切出（T-enc-3：physical_equal 且與獨立建構同值）。
6. **通用多維步長**（Strided，TAG_STRIDED）：任意維度 `dims + strides` 視圖，
   支援任意軸置換／切片／重讀零拷貝（T-enc-2：`at` 計算正確、切片/置換組合封閉）。

**編碼標籤**（`Kernel.tag : Int32`，`TAG_NONE=0`..`TAG_ARENA=5`）與
`recode_zero_copy`：任意編碼間轉換以「換視圖不改資料」完成（`zcast` 檢標籤、
`recode_zero_copy` 重貼標籤與形狀，皆不搬資料）；同標籤零轉換、異標籤轉換保語意
（往返恆等，T-enc-4）。
**zero-copy 原地運算**：`zc_sum/zc_max_abs/zc_pack_into/zc_matmul_into/zc_linc_into/
zc_max_diff_into` 直接讀寫呼叫端共享視圖（零配置，T-zc-6/7）。

測試常用位元位：`j3 = (y·2+y′)·2+p`（Y=bit2, Y′=bit1, P=bit0）；
CI 點黏合 A=bit0, B=bit1, C=bit2。

## 驗證策略（邏輯閉環自洽）

- **黑盒**：80 個 `*_test.mbt`（根包 28 + `optics/` 10 + `fep/` 6 + `sheaf/` 9 + `ops/` 11 + `pipe/` 1 + `lm/` 15，按定理域分檔），只走公開 API；
  `check_close`/`check_kernel`（範疇1）、`check_close2`/`check_kernel2`（範疇2）、
  `close3`/`kernel3`（範疇3）、`close4`（範疇4）、`close5`（範疇5）；
- **白盒**：`markov_wbtest.mbt`（遮罩工具、normalize、重寫輔助）；
- **定理報告**：`cmd/main` 168 項條目（既有 119：範疇1 53 + 範疇2 17 + 範疇3 16 + 範疇4 17
  + 範疇5 16；第二輪擴充 15：T-lin-1..5、T-cf-1/3、T-ca-4/6、T4-ch/jt/hg/coh、T5-qc、
  T-zc-4/5；第三輪擴充 5：T-zdd/T-cc/T-cg/T-enc/T-zc-6；第六輪擴充 15：
  T-ntf-1..10、T-ntf-lens/free/sec/sch、T-dsl-4；第七輪擴充 14：
  T-ntf-tail-1..4、T-ntf-tcore-1..4、T-ntf-2ts-1..5、T-dsl-5）與測試 ID 對應，
  獨立實例重算，`moon run cmd/main` 一鍵復核；
- **閘門**：`moon check --deny-warn`、`moon fmt`（CI diff 檢查）、
  `moon test --target all` 與 `--release`（349/349 × 4 目標 × 2 profile；wasm-gc/js 347）；
- 數值：所有比較以 `|a−b| < eps`（eps = 1e-9）手動進行，避免 `Double ==`
  的 IEEE 語義（NaN ≠ NaN）。
