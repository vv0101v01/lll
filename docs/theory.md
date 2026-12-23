# THEORY — 馬可夫範疇的數學結構與可執行定理

> **文檔定位**：本文是專案的**理論正文**（原根目錄 `THEORY.md`，2026-12-22 隨文檔重構
> 遷入 `docs/`）。入口見 [README.md](../README.md)；記號與容差約定見
> [notation.md](notation.md)；eDSL/檔案/定理查表見 [catalog.md](catalog.md)；
> 版本歷程見 [CHANGELOG.md](../CHANGELOG.md)；配套注腳（輪次記錄）已歸檔至
> [archive/THEORY-注腳.md](archive/THEORY-注腳.md)。
> 維護規則見 [AGENTS.md](../AGENTS.md)「文檔架構守則」。

本文說明各模組的數學結構、定理及其可執行驗證。定理測試的標題以定理 id 開頭，
`cmd/main` 定理報告以定理編號或族名列出獨立實例；容差分級見 [notation.md](notation.md) §5。
章節編號不重排，缺號是已移除的章節。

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
| A1 | 對稱么半：單位、結合 | `law_id_left/right`、`law_assoc` ≤ 1e-9 |
| A2 | 交換、重括號、張量函子性、張量單位 | `law_swap_involute`、`law_reassoc`、`law_tensor_functorial`、`law_tensor_unit` |
| A3 | 交換餘么半群：Δ 結合、餘交換、餘單位 | `law_copy_coassoc/counit/swap` |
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
粗化，資訊較少）。g 的存在是線性可行性問題，故由 `farkas`（T-fk-1）**完整**判定，
沒有「未定」：`blackwell(e1, e2)` 回傳 `Garbled(g)` 或 `Separated(w)`，兩者都可獨立代回檢查。

- **T-bl-1**：自反（g = id）與傳遞性（複合 g₁₂∘g₂₃ 經殘差核驗）。
- **T-bl-2**（確定實驗）：`e1 ⪯ e2 ⟺ fiber(e2) 細化 fiber(e1)`。
- **T-bl-3**：有噪 ⪯ 無噪；反向由決策問題證偽。
- **T-bl-4**：非可比對——纖維互不細化的兩確定實驗，兩個方向各有一個決策問題證偽。
- **T-bl-5**（Blackwell–Sherman–Stein）：e1 ⪯̸ e2 ⟺ 存在收益 w 使 V(e1;w) > V(e2;w)，
  其中 V(e;w) = Σ_y max_a Σ_ω w(ω,a)·e(ω,y)。
  *證*：無解時法卡斯給出 (w, v)，滿足 Σ_ω w(ω,a)e2(ω,y) + v(y) ≤ 0 與 ⟨w,e1⟩ + Σv > 0。
  前式對 a 取大再對 y 求和得 V(e2;w) ≤ −Σv；後式得 V(e1;w) ≥ ⟨w,e1⟩ > −Σv。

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
- 給定的邊緣互相矛盾時（如 B=A、C=A 而要求 B≠C），完整判定與最小衝突核見
  T4-vorobev-2..4（§29）；它涵蓋原 T-pf-5 只認得「函式性矛盾」的特例。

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

## 11. 底層加速：圖重寫與 zero-copy（`edsl_low/rewrite.mbt`、`edsl_low/zerocopy.mbt`）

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
- **T-zc-3**：`Kernel::flat` 與 `zrow` 共享底層緩衝；
- **T-zc-4**：零成本結構遷移態射：`zcast`（reshape 重讀，同 buf/off/0 分配）、
  `zslide`（子視圖窗口）與 `zwire`（out 緩衝上就地接線，回傳共享視圖，≡ compose）；
- **T-zc-5**：接口全線零拷貝：五範疇 `iface_release`↔`iface_glue` 以共享緩衝交換載荷，
  `Envelope` 攜 `off` 與 `Layout`；`zshare_witness` 以 `physical_equal` 見證 release→glue
  全程同一 Array。
  （僅限緊湊載荷：切片／轉置等步長視圖在 cat1 往返以 `Layout::Stepped` 保持零拷貝，
  跨範疇時由 `Envelope::of_kernel`／`Envelope::dense` 複製壓緊。）

## 12. 範疇1 eDSL（`edsl.mbt`）

語法表見 [catalog.md](catalog.md) §1，設計規則見 [edsl.md](edsl.md)。
驗證：`edsl_test.mbt`（主張成立、反例被判不成立、不合法描述建構不出來）與 T-dsl-1/2/3。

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
先驗 `mu` 原樣保留。定理：T2-rs-1 全概率復原 `Σ_y ν(y)·後驗_y = μ`；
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

## 25. 底層優化三件套（`edsl_low/cache.mbt`）

- **T2-pf-1 Cache Line**：行主序 vs stride 遊走命中率可計算，行主序 > stride；
- **T2-pf-2 DMA 分段預取**：分段 staging 搬運 ≡ 直接複製（逐位元相等、無撕裂）；
- **T2-pf-3 雙緩衝**：front 寫入、`swap` 引用交換零拷貝（ping-pong 保持）。

## 26. 範疇2 eDSL（`optics/edsl.mbt`、`optics/edsl_ntf.mbt`）

語法表見 [catalog.md](catalog.md) §1。驗證：`optics/edsl_test.mbt` 與定理報告 T2-edsl。

---

## 27. 底層優化三件套（`edsl_low/table.mbt`）

- **T3-pf-1 scratch**：`axpy_into` 就地預分配（無 per-step 分配），
  與參考版逐元素等值，含別名 y≡x 見證。
- **T3-pf-2 查表**：`LogTab(lo~, hi~, n~)` 預計算 ln 網格 + 線性插值；小端先把 x 乘 2^k 推入
  `[hi/2, hi]` 再查表、減 k·ln 2（單靠均勻網格，[1e-6, 1] 的表在 1e-5 處錯約 2 nats）。
  誤差 ≤ h²/(8·a²)，a = max(lo, hi/2 − h)（二階泰勒界；對數均勻 1000 點採樣實測 ≤ 界）。
- **T3-pf-3 半存儲**：對稱矩陣上三角打包 n(n+1)/2，
  `sypack_matvec` 非對角項散射兩側，與全矩陣 matvec 等值。

## 28. 範疇3 · 自由能原理與主動推論（`fep/`）

公理基底同範疇1/2：**局部可執行公理套件**（不公設 copy 自然性）。
數學結構與 T3 定理：

1. **變分自由能**（`vfe.mbt`）：**T3-vfe-1** F = KL(q‖post) − ln ν ≥ −ln ν（q=post 等號），
   `elbo_vfe` = −F = ln ν − KL ≤ ln ν（log 為證據上界，q=post 取等），
   報告交叉驗證 F = −ELBO（`@optics.elbo`）；**T3-vfe-2** F = 複雜度 C − 準確度 A。
2. **驚奇度**（`surprise.mbt`）：**T3-sur-1** 鏡式法則 H(X,Y) = H(X) + H(Y|X)（1×(n·m) 聯合）。
3. **複雜度與準確度**：C = KL(q‖μ)、A = E_q[ln o]（T3-vfe-2 分解）。
4. **預期自由能**（`policy.mbt`）：**T3-ef-1** G(a) = Σ_o Q(o|a)F(q_o) 精確推斷塌縮
   G = E_Q[−ln ν] = H(Q(O|a))；分解 G = E[C] − E[A]。此 G **不含偏好**：`select_g`
   只比較結果熵，要依偏好選動作須用 `select_value`（偏好由 V_p 進入）。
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

eDSL：`fep/edsl.mbt`，語法表見 [catalog.md](catalog.md) §1；範疇4 見 §29。

---

## 29. 範疇4 · 層論與黏合原理（`sheaf/`）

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
  PSD 恆等 ⟨x, L⁰x⟩ = ‖δ⁰x‖²、⟨t, L¹t⟩ = ‖δ⁰ᵀt‖² + (δ¹t)²（`lap_psd_residual0`／`lap_psd_residual1` = 0）；
  調和刻畫 L¹t = 0 ⟺ δ⁰ᵀt = 0 ∧ δ¹t = 0（`harmonic_residual1` 零集一致）。
- **切赫上同調**（`cech.mbt`）：δ⁰/δ¹ 對每個交集的每個點各立一行，以高斯消元求秩。
  函式層是鬆弛層，故任意覆蓋皆 dim H⁰ = |X|、H¹ = 0（`cech_h1_dim = 0`）。
  因此 **H¹ 不能用來偵測局部截面的矛盾**；要偵測矛盾，請比對重疊處（`fn_eq`）
  或看 `fn_glue` 是否有解。
- **沃羅比約夫定理與語境性**（`vorobev.mbt`）：語境 C 帶邊緣 μ_C，問是否存在聯合分佈。
  - **T4-vorobev-1**：有連結樹時兩兩相容即有聯合；沒有時可能兩兩相容而無聯合（三角環）。
  - **T4-vorobev-2（團樹化約）**：把語境族三角化，團族必有連結樹，故「聯合存在」等價於
    「存在團邊緣 q_K ≥ 0，沿樹兩兩相容，且限制到各語境為 μ_C」。這是線性可行性問題，
    未知數由 2ⁿ 降為 Σ_K 2^|K|。
  - **T4-vorobev-3（貝爾不等式即法卡斯憑證）**：無解時的憑證 y 滿足
    `max_x Σ_C y_C(x_C) ≤ 0 < Σ_C ⟨y_C, μ_C⟩`，即一條被資料違反的貝爾型不等式。
    *證*：把每個團的對偶不等式相加，分離集乘子兩兩抵銷。`bell_violation` 獨立驗算；
    CHSH 情境的門檻恰為 E = 1/2。
  - **T4-vorobev-4（最小衝突核）**：聯合存在對取子集封閉，故 `conflict_contexts` 以
    QuickXplain 給出極小的矛盾語境集——下一輪查證只需看這幾個來源。
- **條件獨立黏合／最大熵提升**（`ci.mbt`）：p* 必為吉布斯形式 ∏_k θ_k(x_k)，故 `ipfp` 只存
  θ_k，每步 θ_k ← θ_k·μ_k/p_k 的邊緣 p_k 由 `sum_product` 求得，不展開 2ⁿ 的表。
  有連結樹時依樹序掃一遍即精確（T4-ci-2）。最大熵 `maxent_witness`（KL(q‖p*) ≥ 0），
  奇偶 q 見證嚴格小（H = ln4 < ln8）。
- **精度加權層擴散**（`diffusion.mbt`）：頂點莖 R^{d_v}，連結 e = (u,v) 主張
  F_u x_u − F_v x_v = b_e，對角精度 Γ_e ≥ 0；單端連結 `Link::pin` 即一筆證據。
  E(x) = ½‖δx − b‖²_Γ，流 ẋ = −δᵀΓ(δx − b)。函式層鬆弛而 H¹ = 0，量不出矛盾；E 可以。
  - **T4-dif-1（隱式步無條件穩定）**：y = (I + hL)⁻¹(x + hδᵀΓb)、L = δᵀΓδ 滿足
    `E(x) − E(y) = ‖x−y‖²/h + ½‖δ(x−y)‖²_Γ`，任意 h > 0。
    *證*：E 為二次式，在 y 展開並代入 ∇E(y) = (x−y)/h。顯式步須 h < 2/λ_max，精度愈高
    步長愈小，此處沒有這個限制。
  - **T4-dif-2（極限）**：x(t) → x₀ − L⁺∇E(x₀)，即 E 的極小集上離 x₀ 最近的點；
    x₀ 在 ker L（整體截面）上的分量守恆。
  - **T4-dif-3（高斯等價）**：極限是 p(x) ∝ e^{−E(x)} 的眾數；單一頂點時 x* = ΣΓb/ΣΓ，
    即 T3-prec-1 的最優精度加權。
  - **T4-dif-4（障礙即憑證）**：ω = Γ(δx* − b) 滿足 δᵀω = 0 且 −⟨ω,b⟩ = 2E*。故 E* > 0 時
    不存在滿足所有主張的截面，而 ω 的支撐已是一組互相矛盾的連結；`conflict` 再縮到極小。
  - **求解**：線性系統用最小度序的 LDLᵀ（`edsl_low/ldl.mbt`）。樹無填充、線性時間
    （T-low-ldl-2）；後向誤差不隨條件數增長（T-low-ldl-1）。共軛梯度在精度跨 6–8 個
    數量級時失準，故不採用。
- **時間區間行為層**（`behaviour.mbt`）：區間遮罩、`behaviour_functorial_residual = 0`、
  相容黏合復原軌跡、不相容無黏合。
- **底層三件套**（`edsl_low/sparse.mbt`）：**BSR** 分塊壓縮（`bsr_residual = 0`、省存儲）、
  **髒標記局部影響域擴散**（拓撲序增量 = 全量 `dirty_equivalence_residual = 0`、
  髒集合 = 影響域閉包 `dirty_closure_residual = 0`）、
  **zero-copy 視圖**（切片/複合/別名 `ZView`，底層變更即時可見）。

eDSL：`sheaf/edsl.mbt`，語法表見 [catalog.md](catalog.md) §1。

---

## 30. 範疇5 · 操作元與線路圖及動力系統（`ops/`）

**公理沿用**：馬可夫範疇公理（§1 局部可執行公理套件）；12 結構自抽象中、
計算中、推論出、參透出定理與算法——全部以 `*_residual` 可執行見證：

1. **有型操作元/對稱多範疇**（`typed.mbt`）：`TypedOp(inn~, out~, m)` 建構時檢查維度；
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
   —— 行為 = `behavior(s, x0, us)` 輸出序列（§24 之動態透鏡同構）。
8. **切叢與廣義座標流**（`tangent.mbt`）：`expm` 泰勒、流半群
   `φ_s∘φ_t = φ_{s+t}`、切映射函子性 `J(g∘f) = J(g)·J(f)`、
   切 lift `(q,v) ↦ (f(q), J·v)`、線性系統雅可比驗證。
9. **動力系統雙範疇**（`dyncat.mbt`）：1-胞 = 系統同型態射、
   2-胞 = 交換方塊 `S∘A = A′∘S`；垂直/水平複合封閉、單位、
   交換律（`interchange_law_residual = 0`，Jordan 塊與對角見證）。
10. **互模擬與半共軛**（`bisim.mbt`）：`greatest_bisim` 逐步精化（觀測相容 +
    步進相容）得最大互模擬 = 等價關係（自反/對稱/傳遞性殘差）；
    商映射 `h` 證半共軛 `h∘f = g∘h`。
11. **隨機動力系統**（`sds.mbt`）：`kernel_pow`、Chapman–Kolmogorov
    `P^k·P^m = P^{k+m}`、不動分佈 `πP = π`（邊緣收斂 + 兩初值同極限
    遍歷性）、二態遍歷核見證。
12. **行為函子**（`behavior.mbt`）：`behavior = 輸入→(狀態*,輸出*)`、
    恆等系統行為 = 恆等流、串聯複合 `B(s₂∘s₁) = B(s₂)∘B(s₁)`、
    座標共軛不變 `B(h s h⁻¹) = h·B(s)`。

**底層四件套**（`edsl_low/tile.mbt`）：**SRAM 暫存器駐留**（存取省 >0、
全駐留零 DRAM）、**算子融合**（融合前後語意相等、寫流量省 n）、
**Tile 分塊**（分塊乘 = 朴素乘、搬運 O(n³/√c)）、**PIM 存算一體**
（部分和 = 全和、搬運 k < n）。

eDSL：`ops/edsl.mbt`，語法表見 [catalog.md](catalog.md) §1。
矩陣一律行主序 flat `Array[Double]`（`idx = i·cols + j`，`mat_mul_flat` 共用）。

**審查輪（錯誤/缺失/多餘/隱患 + 恆真永綠修正）**：
- 恆真修正：寫流量改由**實際物化長度量測**（`fuse_write_traffic` 返回
  [未融合 2n, 融合 n]，取代一個恆等函式）；
  刪除永真斷言 `saved ≤ naive`（由減法構造恆真）；空序列/banks≥n 邊界補測。
- 負見證（可證偽性）：`is_org_embedding` 補非單射與破壞邊兩個證偽用例
  ——正向見證之外，檢測器必須能拒絕壞輸入。
- 隱患守衛：`pin_hot`/`org_transport`/`org_compose` 越界 abort（附訊息）、
  `matmul_naive/tiled` 維度檢查、`pim_partial_sums` 放寬 banks≥n（空 bank
  總和不變）、`behavior_conjugacy_residual` 維度、`ergodic_kernel2` 0<r<1。
- 去重減債：死恆等函式移除。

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
- **T-lin-4**（商空間特化）：`first_iso` 的 e 即商映射（核對之餘等化子）；
  V⁻¹·R = f；rank-nullity（rows = r + dim ker）。
- **T-lin-5**：正交解 `orth_solve`（正規方程）給相容系統 uF = v 之極小範數解。

### 30b.2 因果干預截斷與反事實孿生圖（`causal.mbt`）

- **T-cf-1**：截斷＝圖手術：CPD 衰減（父列為常量）與刪入邊同聯合
  （`do_truncation_residual = 0`）；`graph_surgery` 只刪入邊、保留出邊。
- **T-cf-2**：後門調整 P(y|do(x)) = Σ_z P(y|x,z)P(z)（以截斷模型比對）；
  混淆例有偏差（naive ≠ do）、無混淆例退化。
- **T-cf-3**：孿生圖一致：共享外生 u 之逆 CDF 機制下，孿生聯合之事實邊緣 = 原 BN 聯合、
  反事實邊緣 = 截斷模型聯合。`twin_joint`（2^{2n} 格）只作 n ≤ 6 的稠密對照。
- **T-cf-4**：`cf_query(dag, cpds, y, pin=, given=, rules=)` 同一函式回答三層問題：
  觀測 P(y|e)、介入 P(y|do)、反事實 P(y′|do, e)。u 積掉後，孿生聯合分解為每節點的
  區間重疊長度 |I_v(x_v) ∩ I′_v(x′_v)|，逐因子寫成局部勢表再消去。
- **T-cf-5（孿生合併）**：v 不是 pin 的後代時 X′_v = X_v 幾乎必然（父值與 u_v 皆同），
  兩份變數可合併；只有 pin 的後代需要副本。
- **T-cf-6（貧節點）**：只需保留查詢與證據的祖先，其餘求和得 1。
  兩者合用後成本只取決於剩餘圖的誘導寬度：100 節點鏈、60 節點混淆網路皆精確求解。

### 30b.2b 因式化推論與衝突核（`potential.mbt`、`farkas.mbt`）

分佈一律以 p(x) ∝ Π_f φ_f(x_f) 表示；變數是編號而非位元遮罩，故節點數沒有 32 的上限。

- **T-ve-1（消去 = 邊緣化）**：任何消去序都得到 Σ_{x∖keep} Π_f φ_f，成本 Σ_v 2^{|團_v|}。
- **T-ve-2（微桶夾擠）**：合併範圍超過 `width` 時把桶拆成 B₁..B_k。φ ≥ 0，故
  `(ΣΠB₁)·Π_{i>1} min_v ΠB_i ≤ Σ_v ΠB ≤ (ΣΠB₁)·Π_{i>1} max_v ΠB_i` 逐格成立。
  每格帶 [lo, hi]，結果必夾住真值；沒有拆桶時 lo、hi 是同一陣列，即精確解。
  寬度不足時用它而不退回 Bethe：Bethe 在有環圖上沒有誤差保證。
- **T-ve-3（條件機率）**：Z₁/(Z₀+Z₁) 對 Z₁ 增、對 Z₀ 減，故 [l₁/(l₁+h₀), h₁/(h₁+l₀)] 夾住真值。
- **T-ve-4（連結樹）**：集合族有連結樹 ⟺ 以交集大小為權的最大生成樹滿足 running
  intersection；O(m²) 判定，不必窮舉次序。
- **T-fk-1（二擇一）**：∃x ≥ 0: Ax = b，或 ∃y: yᵀA ≤ 0 且 yᵀb > 0，恰有一者。第一階段單純形
  同時給出兩邊的憑證。
- **T-fk-2（最小衝突核）**：相容性對取子集封閉時，`conflict_core` 以 O(k·log(n/k)) 次判定
  回傳去掉任一項即相容的子集。規則、語境、層連結三處共用。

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

- **商算子代數**：P : n×k（推前）、U : k×n（類均勻抬升，`U·P = I_k`）、
  Π = P·U 對任意等長／不等長分割恆滿足 `Π² = Π, Πᵀ = Π`、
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

## 30c. 第三輪擴充：ZDD · c-component 分解 · 列生成 · 編碼重構

在既有五範疇內（**不另開範疇**）加入三項數學結構清除技術債，並重構編碼系統：

### 30c.1 零抑制二元決策圖（`zdd.mbt`，cat1）

零抑制規則：hi 分支為 ⊥ 的節點即消去（`zdd_node(v, lo, hi=0) = lo`）；
唯一表共用節點（正準形式）。變數由小至大自根向下（root 為最小 var）。
- **T-zdd-1..4**：正準表示（`zdd_of_mask/zdd_of_masks` 的集合族與 `zdd_to_masks`
  互逆）、成員查詢 `zdd_member`（升冪掃描）、`zdd_count` 與 `zdd_weighted`（加權計數
  之遞推 = 成員總和）、布林代數 `zdd_union/inter/diff` 與集合族運算一致、節點共用
  （唯一表：同族不同構造得同一 root）。
- **T-zdd-5（貝氏網路即加權計數）**：每節點 v、每父列 r 引入獨立參數原子 θ_{v,r}，權重
  (p, 1−p)、p = P(X_v=1|r)；狀態原子權重 (1, 1)；約束「父列為 r 時 x_v = θ_{v,r}」。
  θ 唯一決定 x，故 W(F) = 1，x_v 的邊際即 P(X_v=1)；再加規則則 W(F) = P(規則)，邊際即後驗。
  `wmc_posterior` 一次編譯得全部節點，與逐點的 `cf_query(rules=)` 同值。
- **T-zdd-9（一次掃描得全部後驗）**：W(F) 對每個 w_v 為一次式，故
  Σ_{S∈F, v∈S} 權重 = w_v·∂W/∂w_v；由下而上得 W、由上而下得所有偏導，總成本 O(n·|ZDD|)。
- 唯一表以雜湊實作、集合運算以 (a, b) 記憶化，節點數與時間皆 ≤ |F|·|G|，與 2ⁿ 無關；
  變數上限 4096。`zdd_count` 以 `Int64` 計數（n ≤ 62）。
- 三空間特化（普適定理置換）：
  **T-zdd-6 正交空間** `zdd_orth_decomp`（沿樹遞迴分解 P = P|v̄ ⊔ v·P₁，
  殘差 = 0，`zdd_orth_witness` 分解恆等）；
  **T-zdd-7 對偶空間** `zdd_dual`（族之對偶 = 補集族，`zdd_dual_witness` 成員對偶）；
  **T-zdd-8 商空間** `zdd_quotient`（沿超平面 v=1 之商族，`zdd_quotient_witness`
  商映射保成員）。

### 30c.2 c-component 分解（`ccfactor.mbt`，cat1）

Tian–Pearl c-factorization：DAG 之 c-component（雙向固定外生父集之連通分量）
以 union-find 分割（`ccomponents`／`ccomponent_sets`）。
- **T-cc-8（因子化求值）**：`c_factor(m, group, v)` =
  Σ_u Π_{i∈S} P(v_i|pa_i)·Π_{u∈U_S} P(u|pa_u)，U_S 為 S 的潛在祖先。觀測值全部代入，只需消去
  潛在變數，成本取決於潛在圖的寬度而非 |V|；S 取全體觀測節點即得 P(v)。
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

### 30c.3b 命題規則（`logic.mbt`，cat1）

規則 `Clause(body, head)` 讀作 ⋀body → ⋁head；head 空為約束，body 空為事實或選言。
一階規則的接地就是對論域每組代入各產生一條 `Clause`；論域與規則由呼叫端以資料傳入。

- **T-lg-1（兩後端一致）**：決策圖 `compile` 與 0/1 勢表 `Clause::factor` 給出相同的加權和。
  圖小而誘導寬度大時用前者，原子之間有機率相依時用後者。
- **T-lg-2（規則即證據）**：以規則條件化等於貝氏更新；單元規則退化為觀測。
- **T-lg-3（最小衝突規則）**：`rule_conflict` 給出去掉任一條即可滿足的核。

### 30c.4 編碼重構（`edsl_low/encoding.mbt`）

見「編碼約定（第四代）」章：廢除全域位元遮罩；保留主序乘積、緊密 rank 打包、
函式層點世界；新增 TwinSeq、Arena、Strided 與 TAG_* 編碼標籤 + `recode_zero_copy`；
zero-copy 原地運算（`zc_sum`、`zc_pack_into` 等）（T-enc-1..5、T-zc-6/7）。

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
   對偶 `opensys_dual`、一般可逆共軛 `opensys_conjugate`，
   由 `@markov.orth_factor(O)` 與 Kalman 對偶雙趟正交投影衍生**完整 Kalman 極小實現 `opensys_minimize`**（同時消除不可觀測與不可控狀態、零損失降維，`T5-odsys-4a/b/c`）；
   多通道輸出軌跡橋接 `@sheaf.behaviour_glue` 時間區間層黏合，且確定性雙模擬精確等價於 `coarsen` 強可聚併性（`T5-br-4`）。

## 30e. 第六輪擴充：神經張量融合層 NTF（`ntf.mbt` 等 6 檔，+7 eDSL → 100）

### 30e.0 定位與動機（不另開範疇）

NTF 屬**範疇2（參數化態射／雙向光學）**，不新增範疇；它新增的是一條通道：

```
   觀測張量 K ──(1) 譜分解──► 譜 (σ, u, v)
                │
                ├─(2) 自由能最小化（低維譜上，成本 ∝ r 而非資料量）
                │      σ* = argmin [ ½(σ−a)² + λ ln(σ+w) ]   … T-ntf-1
                │
                ├─(3) 未觀測能量記入變異數預算（不指派方向）    … T-ntf-2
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

### 30e.1 定理 T-ntf-1（強凸自由能譜）

$$F(\sigma)=\tfrac12(\sigma-a)^2+\lambda\ln(\sigma+w),\quad \sigma\ge0,\qquad w=\max(\varepsilon,\sqrt{2\lambda}).$$

$F''=1-\lambda/(\sigma+w)^2\ge\tfrac12$，故極小唯一且為全域極小：

$$\sigma^*=\begin{cases}\tfrac12\big[(a-w)+\sqrt{(a+w)^2-4\lambda}\,\big] & a>\lambda/w\\ 0 & a\le\lambda/w\end{cases}$$

1. **λ = 0 還原**：σ* = a；0 ≤ σ* ≤ a。
2. **連續**：在門檻 a = λ/w 處由 0 連續升起；σ* 對 a 為 2-Lipschitz、對 √λ 為 2√2-Lipschitz。
   判別式恆 ≥ w²/4，導數不會發散。
3. **為何要改寬度**：w 固定為 ε 時，λ > ε² 即失去凸性。駐點在 λ_c = (a+ε)²/4 消失，解由
   (a−ε)/2 **跳**到 0，導數 −1/√((a+ε)²−4λ) → −∞；而且跳變之前它已不是全域極小。
   安全餘裕或 softplus 只是避開該點，讓寬度隨 λ 調整則使臨界點不存在。

測試以格點搜尋核對全域極小，並在舊臨界點附近量 Lipschitz 常數。

### 30e.2 定理 T-ntf-2（等變補全）

群 O(m)×O(n) 以 K ↦ AKBᵀ 作用。

**不可能定理**：任何等變映射 Φ 必有 P_L⊥Φ(K) = 0 = Φ(K)P_R⊥。
*證*：取 A 在觀測左空間上為 1、在補空間上為 −1，則 AK = K，故 AΦ(K) = Φ(AK) = Φ(K)，
即 P_L⊥Φ(K) = −P_L⊥Φ(K) = 0；右側同理。∎

所以**沒有**非零的等變確定性補全。以標準基作 Gram–Schmidt 補方向不行；α(I − UUᵀ) 也不行，
它只對同時共軛 K ↦ AKAᵀ 等變。能補的是二階矩：未觀測能量 E 記為補空間區塊上的各向同性變異數

```
Var⟨x, Δy⟩ = E/((m−r)(n−r)) · ‖P_L⊥x‖² ‖P_R⊥y‖²
```

期望張量不動、E‖K̂ + Δ‖² = ‖K̂‖² + E，整個分佈等變。能量存在 `NtfLayer::slack`；
`TCore` 以 ‖x‖² − Σ⟨u_t,x⟩² 一類的投影殘餘直接求值（T-ntf-tcore-6），從不產生補方向。
左右張成空間相同時另提供 α(I − UUᵀ) 的二次型 `tcore_residual`。

> **工程註記**：譜分解用單側 Jacobi，σ 直接由欄範數得到而非 √(特徵值)，近零模態不受 √ 放大；
> 零模態的方向沒有定義，故不給。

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

- **範疇2 `NtfLens`**（`optics/ntf_lens.mbt`）：融合層即貝氏透鏡
  get : K ↦ K·Qᵀ、put : C ↦ C·Q；T-ntf-lens-1 put∘get = id（r ≥ rank K）；
  T-ntf-lens-2 自由能收縮律 ρ ≤ 1。
- **範疇3 `NtfFree`**（`fep/ntf_free.mbt`）：對偶空間自由能步（T-ntf-6 之
  FEP 版本），委派範疇2 之 `@optics.ntf_dual_step`（單一真實來源）。
- **範疇4 `NtfSection`**（`sheaf/ntf_section.mbt`）：部分張量是「觀測站點之
  截面」。黏合的結果是（期望張量, 變異數預算），因為補空間上任何單一延拓都依賴座標（T-ntf-2）；
  T-ntf-sec-1 λ = 0 時期望張量 = s、T-ntf-sec-2 期望能量 = ‖s‖² + 預算、
  T-ntf-sec-3 層只含 r_obs 個模態，其餘只計入預算。
- **底層 `NtfSched`**（`edsl_low/fma.mbt`）：T-ntf-9 之排程面
  （等值、lane 覆蓋率、工作集上界）。

### 30e.9 內部整頓（去重 · 清死碼 · 除錯）

- **去重**：對偶步（`fep/ntf_free.mbt` → `@optics.ntf_dual_step`）、
  自由能收縮儲存（`optics/ntf_lens.mbt` → `ntf_fe_store`，同套件）、
  分塊投影（`@edsl_low.ntf_block_project`）皆委派單一實作；
- **除錯（術語）**：coalgebra 誤譯「煤炭數」→「餘代數」、`linalg.mbt`
  「Colesky–Jordan」→「Gauss–Jordan」、「駻留／學取」→「駐留／存取」；
- **數值缺陷修正**：奇異值改以 ‖Kᵀu‖ 量測（見 §30e.2 工程註記）。

## 30f. 第七輪擴充：幾何尾巴 · tcore 不物化 · 快慢奴役（+3 eDSL → 103）

### 30f.0 定位：三個缺口，三個模組（仍不另開範疇）

第六輪的 NTF 層把「自由能學習 → 正交投影 → 張量網絡儲存」打通，留下三個缺口：

1. **被截掉的尾巴沒有數學身分**。δ-截斷在 r 處切一刀，`Σ_{i>r} σ_i²` 的能量憑空消失，
   「容量守恆」無從談起——這正是使用者所說「自由能容量不足」的第二個來源。
   第七輪改以**幾何尾巴** `σ̂_{r+j} = c·σ_r·ρ^j` 補齊（`ntf_tail.mbt`）。它只是能量的
   譜包絡，不指派方向（T-ntf-2）。
2. **投影路徑仍會物化 rows×cols 的 K̂**。融合投影 `Qᵀ(σ̂ ⊙ (Uᵀ x))` 的兩次收縮若能全程
   只讀打包因式，則從頭到尾不存在 dense 張量——省下的是**搬運**而非僅是乘法
   （`edsl_low/tcore.mbt`）。
3. **「自由能快、儲存慢」只是口號**。融合層有兩個時間尺度：自由能最小化（快變量，
   速率 α_f）與張量網絡儲存（慢變量，僅序參數，速率 α_s）。第六輪只有一個更新率，
   等於假設 α_f = α_s；第七輪把兩者分離（`ntf_slave.mbt`）。

三支各配一條定理鏈，並依「定理 → 正交／對偶／商三空間」慣例登記到既有五範疇：
`NtfTail`（範疇2 高階）、`NtfTcore`（範疇2 底層）、`Slave`（範疇3 高階）。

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

**T-ntf-tail-3（數值下溢截斷）**。只計 `σ̂_{r+j} ≥ uf` 的項：`J = ⌊ln(uf/a)/ln ρ⌋`。
尾巴不佔用方向，故 J 不受可用方向數限制；恆有 `aρ^{J+1} < uf`，餘項
`R = (aρ^{J+1})²/(1−ρ²) < uf²/(1−ρ²)`。舊版把尾巴掛在補方向上，J 被方向數截住時此界不成立。

**T-ntf-tail-4（能量守恆）**。λ = 0 且不補全時 `E‖K̂ + Δ‖² = ‖K̂_core‖² + E_tail = ‖K‖²`，
對任意形狀與截斷點成立。

**T-ntf-tail-5（端到端）**。`NtfTail` 回報公比、項數（`Int64`）與守恆殘差。

### 30f.2 tcore：打包、雙緩衝、不物化 FMA（T-ntf-tcore-1..6）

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

### 30f.3 快學慢存：兩時間尺度學習（T-ntf-2ts-1..5）

a_i 為資料譜，f_i 為自由能端的快變量，s_i 為張量網絡儲存的慢變量，只存前 r 個模態（序參數）：

```
i < r :  ḟ_i = α_f (a_i − f_i) − γ (f_i − s_i),   ṡ_i = α_s (f_i − s_i)
i ≥ r :  ḟ_i = α_f (a_i − f_i),                   s_i ≡ 0
```

資料只經由 f 進入 s：f 先學會，s 看到的是低通後的訊號；s 以彈性 γ ≥ 0 充當 f 的先驗。
（舊式讓 s 直接追 a、f 追 s，於是 f 也被 α_s 拖慢，與「快學慢存」相反。）

記 A = α_f + γ、g = γ/A ∈ [0,1)、e_f = f − a、e_s = s − a。每個序參數模態是
ė = M e，M = [[−A, γ], [α_s, −α_s]]，特徵值 −λ₁、−λ₂ 皆負實數，
λ₂ = ½(A + α_s + √((A−α_s)² + 4γα_s))，λ₁ = α_fα_s/λ₂。

- **T-ntf-2ts-1（精確流）**：一步 = e^{Mh}（Cayley–Hamilton 閉式），走兩次 h/2 等於走一次 h；
  係數皆非負，冷啟動時 f、s 單調逼近 a、不過衝。
- **T-ntf-2ts-2（快學慢存）**：冷啟動且 a_i ≠ 0 時 |f_i − a_i| < |s_i − a_i| 恆成立；
  γ = 0 時 f − a = e^{−α_f t}(f₀ − a)。瞬時脈衝對儲存的影響受 α_s·τ·|脈衝| 控制。
- **T-ntf-2ts-3（全域 Lyapunov）**：V = [α_s‖e_f‖² + A‖e_s‖²]/(2(A+α_s)) 滿足
  V̇ = −α_sA/(A+α_s)·Σ[e_f² − (1+g)e_fe_s + e_s²] − …。方括號最小特徵值 (1−g)/2 > 0，
  而 V ≤ A‖e‖²/(2(A+α_s))，故 `V(t) ≤ V(0)e^{−ct}`、c = α_sα_f/(α_f+γ)。
  V 為二次且徑向無界，(f, s) = (a, Πa) 全域指數穩定。精確流使此界對任意步長成立；
  顯式歐拉須 h < 2/λ₂。
- **T-ntf-2ts-4（序參數歸屬）**：未進儲存的能量佔比 = `bond_tail_ratio(σ, r)`；
  ≤ δ ⟺ r ≥ `bond_choose(σ, δ)`，即序參數個數恰為 bond 維度。
- **T-ntf-2ts-5（不變流形）**：e_f = κe_s、κ = γ/(A − λ₁) 是**精確**的慢流形，不是 O(ε) 近似；
  偏離量以 e^{−λ₂t} 衰減。

### 30f.4 定理 → 三種演算法 → eDSL 落點

| 空間 | 演算法 | 幾何尾巴／tcore／奴役之對應 | eDSL |
|---|---|---|---|
| 正交 | A1 正交投影儲存 | 補空間只留各向同性變異數（T-ntf-2）；tcore 不物化等值（T-ntf-tcore-1） | `NtfTail`、`NtfTcore` |
| 對偶 | A2 對偶空間自由能步 | 快變量 = 對資料的自由能梯度流；慢變量 = 只從快變量吸收的儲存 | `Slave` |
| 商 | A3 商空間壓縮 | 幾何尾巴 = 商掉被截子空間後的**解析殘項**（不再丟棄能量） | `NtfTail`（`share`/`J`） |

三者共用 `ntf_spectrum_prime` 這一個譜前處理（觀測判定＋自由能收縮＋未觀測能量），
不另立第二條真實來源。

### 30f.5 本輪審核（摘要；全文見 [archive/AUDIT-第七輪.md](archive/AUDIT-第七輪.md)）

- **修正 1、2** 與尾巴補方向有關；補方向已整個取消（T-ntf-2），兩項不再適用。
- **修正 3**：`fe_stationary_residual` 原在「有正駐點但被夾到 0」時回報 0（把 KKT 缺口
  藏起來），現只在真正湮滅（`disc ≤ 0`）時回 0。
- **修正 4**：`dot_v128` 與 `dot_range_v128` 是同一 FMA 核的兩份實作 → 前者改為委派。
- **修正 5**：`slave_from_layer` 原寫死 `r = n`（恆無役使），現顯式接收 `r`。
- **去重**：tcore staging 的複製迴圈抽成單一實作。
- **死碼**：新增三檔之 `pub fn` 全部有呼叫端（測試/定理報告）或為 eDSL 匯出。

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

---

## 編碼約定（第四代：三保留 + 三新增，`edsl_low/encoding.mbt`；全域位元遮罩已廢除）

第三輪編碼重構（`encoding.mbt` 檔頭有完整規格）：
**已廢除全域位元遮罩**（洞位恒 0 的 2^{maxbit+1} 編碼）——原 `mask_size(m)=2^{最高位+1}`
與「洞位恒 0」語意已全面替換為**緊密 rank 打包**；presheaf/blanket/causal/sheaf 之
所有邊緣表皆為 2^{|m|} 緊密表（`mask_size(m) = 2^{|m|}`）。

保留三套：
1. **主序乘積編碼**（kproduct 的 marginal/indep/kl）：`col = x·|Y| + y`（TAG_PROD）。
2. **緊密 rank 打包**（bn_joint CPD、ci_glue 的 K_B/K_C、`collect_marg/restrict/glue2`；
   變數多於 31 個時改用 `Potential` 的編號陣列）：`mask_size(m) = 2^{|m|}`、
   `rank = Σ 2^{遮罩內位序}`；跨界經 `rank_of(key, mask)`/`expand_key(t, mask)` 互轉
   （白箱測試固定 `rank_of(5,5)=3`、`rank_of(4,6)=2`；T-enc-1 證互逆）（TAG_RANK）。
3. **函式層/點世界**（`sheaf/` 之 site/descent/stalk/sheafify/geom/behaviour）：
   截面 = 長 n 向量（`fn_restrict` 外點清零）、開集 = 遮罩、
   恆等檢查 `fn_eq`；與分佈世界（緊密 rank 表、`collect_marg` 投影）分檔不混用。

新增三套 + 標籤：
4. **雙生序列節點序**（TwinSeq，TAG_TWIN）：二部孿生圖之 2n 位元序列節點排序，
   事實副本在前（0..n−1）、反事實副本在後（n..2n−1）；`causal.twin_joint` 的
   col 編碼即此序，與 `twinseq_col(fact, cf)` 一致（T-enc-5 見證）。
5. **CSR 競技場**（Arena，TAG_ARENA）：一次性配置的共享池，切片視圖零拷貝；
   `Kernel::view` 由其切出（T-enc-3：physical_equal 且與獨立建構同值）。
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

- **黑盒** `*_test.mbt`：只走公開 API；輔助函式為 `check_close`/`check_kernel`（範疇1）、
  `check_close2`/`check_kernel2`（範疇2）、`close3`（範疇3）、`close4`（範疇4）、
  `close5`（範疇5）；
- **白盒** `*_wbtest.mbt`：只測內部不變量（遮罩工具、normalize、重寫輔助、空類處理）；
- **定理報告**：`cmd/main` 以獨立實例重算各族定理，有失敗即非零退出；
- **閘門**：`moon check --deny-warn`、`moon fmt`（CI diff 檢查）、
  `moon test --target all` 與 `--release`、`moon run cmd/main`、`cmd/catalog` 比對。現行計數見 [catalog.md](catalog.md) §3、§4；
- 數值：比較一律手寫容差（分級見 [notation.md](notation.md) §5），避免 `Double ==`；
  殘差取大用 `max_err`、判定寫 `!(誤差 <= eps)`，使 NaN 落在失敗那一邊。
