# THEORY — 馬可夫範疇的數學結構與可執行定理

本文對應專案中的每一個模組、每一條定理及其可執行驗證。所有定理 ID 與
`*_test.mbt`、`cmd/main` 定理報告一一對應；數值殘差統一以 eps = 1e-9 比較。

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

確定性態射 = 列為 δ 的核（每列恰一 1）。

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
  （與 `ae_eq` 衔接——約定差異不影響推前分佈）。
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
- `garbling_det`：確定映射窮舉 `|Y₁|^{|Y₂|} ≤ 10000`（對確定 g 完備）；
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

## 7. 隨機煤炭數與多項式動力系統（`coalgebra.mbt`）

隨機煤炭數 c : X → X×Y（狀態 + 觀測）。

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
R4 `Δ;(f⊗g) → ⟨f,g⟩`、R5 `(!⊗!)∘Δ → !`、R6 原子折疊）：

- **T-rw-1/2**：`eval(optimize(e)) = eval(e)`（保義）且節點數不增、
  單位冗餘樣本嚴格下降至單一原子；
- **T-rw-4**：複製推送與餘單位重寫命中正確範疇形態且保義。

**zero-copy**：

- **T-zc-1**：列視圖與底層 Array 別名（視圖寫入立即可見於原核）；
- **T-zc-2**：`compose_into` 回傳同一緩衝（零分配）且 ≡ `compose`；
- **T-zc-3**：`mk_flat` 與 `zrow` 共享底層緩衝。

## 12. eDSL 14 種語法（`edsl.mbt`）

見 README 表。12 種高階邏輯（dagger/dis/ae/glue/query/order/indep/lift/
fiberwise/lens/evolve/det）+ 2 種底層加速（rewrite 圖重寫、view zero-copy 視圖）。
驗證：`edsl_test.mbt`（三組冒煙，全數可用）與定理報告 T-dsl-1/2。

---

## 編碼約定（三套，跨界必須轉換）

1. **全域位元遮罩**（joint/cond_mi/restrict/glue/blanket）：
   `col = Σ_v a_v·2^v`、`mask_size(m)` 緩衝、洞位恒 0、`restrict = col & n`。
2. **主序乘積編碼**（kproduct 的 marginal/indep/kl）：`col = x·|Y| + y`。
3. **rank 打包**（bn_joint CPD、ci_glue 的 K_B/K_C）：遮罩內依序打包
   `rank = Σ 2^{rank_in_mask}`；跨界經 `rank_of(key, mask)` 轉換
   （白箱測試固定 `rank_of(5,5)=3`、`rank_of(4,6)=2`）。

測試常用位元位：`j3 = (y·2+y′)·2+p`（Y=bit2, Y′=bit1, P=bit0）；
CI 點黏合 A=bit0, B=bit1, C=bit2。

## 驗證策略（邏輯閉環自洽）

- **黑盒**：16 個 `*_test.mbt`，只走公開 API；`check_close`/`check_kernel`
  共用於 `markov_test.mbt`；
- **白盒**：`markov_wbtest.mbt`（遮罩工具、normalize、重寫輔助）；
- **定理報告**：`cmd/main` 53 項條目與測試 ID 對應，獨立實例重算，
  `moon run cmd/main` 一鍵復核；
- 數值：所有比較以 `|a−b| < eps`（eps = 1e-9）手動進行，避免 `Double ==`
  的 IEEE 語義（NaN ≠ NaN）。
