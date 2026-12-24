# notation.md — 記號、容差與命名約定

> 本文彙整全庫統一的數學記號、數值容差、編碼與命名慣例；新增定理／測試前先對照本檔。
> 理論正文見 [theory.md](theory.md)；查表見 [catalog.md](catalog.md)；
> eDSL 設計規格見 [edsl.md](edsl.md)；開發與文檔規則見 [AGENTS.md](../AGENTS.md)。

## 1. 範疇論記號

物件是有限集，以大小 `Int32` 表示；態射 `f : X → Y` 是列隨機矩陣 `Kernel`（|X| 列、|Y| 欄）。

| 記號 | 含義 | 程式對應 |
|---|---|---|
| `g ∘ f` | 合成（**f 先行**） | `compose(g, f)`；引數順序與紙上記法相同 |
| `f ⊗ g` | 張量（主序乘積，左因子主導） | `tensor(f, g)` |
| `⟨f, g⟩` | 配對（共輸入 fork） | `pair(f, g)` |
| `id_X`、`σ` | 恆等、交換 | `idn(n)`、`swap(x, y)` |
| `Δ_X` | 複製 | `copy(n)` |
| `!_X` | 捨棄（到終對象的唯一態射） | `discard(n)` |
| `π₁, π₂` | 投影 | `fst(x, y)`、`snd(x, y)` |
| `f†` | 貝氏反演（依先驗 μ） | `bayes(f, mu)`；隨機同構時 `dagger_iso(f)` |
| `Fᵀ` | 線性伴隨 | `dual_adjoint(f)`、`TypedOp::adjoint` |
| `f_*μ` | 推前分佈 | `pushforward(mu, f)` |

描述值的運算子（`g * f`、`f & g`、`f ^ g` 等）見 [edsl.md](edsl.md) §2.4：
它們只組出描述（建構即預計算），不呼叫 `run`。

## 2. 機率與資訊論

對數一律取自然對數（單位：奈特）。

| 記號 | 含義 | 程式對應 |
|---|---|---|
| `μ : 1 → X` | 分佈＝單列的 `Kernel` | `Law(k)` 為已驗證的分佈 |
| `H(p)` | 熵 | `entropy(p)` |
| `KL(p‖q)` | KL 散度；`0·log 0 = 0`，`p > 0` 而 `q = 0` 時為 +∞ | `kl(p, q)` |
| `I(X;Y)` | 互資訊 | `mutual_info(j, x_size)` |
| `I(A;B\|C)` | 條件互資訊（三個遮罩互斥） | `cond_mi(j, a, b, c)` |
| `f =_μ g` | 幾乎處處相等 | `AlmostSure(f, g, under=mu)` |
| `e₁ ⪯ e₂` | 布萊克威爾序：e₁ 是 e₂ 的粗化 | `blackwell(e1, e2)`、`Order(e1, below=e2)` |

## 3. 三空間特化（正交／對偶／商）

沿 `linalg.mbt` 第一同構定理的三種特化：

| 空間 | 數學內容 | 殘差形式 |
|---|---|---|
| **正交** | 投影、極小、自伴 | `‖P²−P‖`、`‖Pᵀ−P‖`、`‖v−Pv‖` |
| **對偶** | 配對、反序、伴隨 | `‖⟨f,v⟩−⟨v,f†v⟩‖`、`(gf)† = f†g†` |
| **商** | 商映射、纖維、不變量 | `π(x)=π(x′) ⇒ …`、因子唯一性 |

對偶族的最優性以單側不等式給出；商族以相等或纖維分離給出。

## 4. 層論記號（`sheaf/`）

| 記號 | 含義 | 實作 |
|---|---|---|
| `s\|_U` | 截面限制（外點清零） | `fn_restrict` |
| `α, β, γ` | 胞腔層的限制係數 | `CellSheaf(alpha~, beta~, gamma~)` |
| `δ⁰, δ¹` | 上邊界 | 胞腔 `cell_delta0`、`cell_delta1`；切赫 `cech_delta0`、`cech_delta1` |
| `L⁰, L¹` | 層拉普拉斯 | `sheaf_lap0`、`sheaf_lap1` |
| `Ȟ⁰, Ȟ¹` | 切赫上同調維數 | `cech_h0_dim`、`cech_h1_dim` |
| `i*, i₊` | 拉回、前推 | `pullback`、`pushforward` |

| `Γ_e` | 連結的對角精度（可信度） | `Link(..., prec~)` |
| `E(x)` | 層能量 ½‖δx − b‖²_Γ | `GraphSheaf::energy` |
| `ω` | 障礙憑證 Γ(δx* − b)，δᵀω = 0 | `GraphSheaf::obstruction` |

函式層是鬆弛層：任何覆蓋都有 `dim Ȟ⁰ = |X|`、`Ȟ¹ = 0`。
要偵測局部截面互相矛盾，請用 `fn_eq`、`fn_glue`，或量層能量 E*（T4-dif-4），不要用 `Ȟ¹`。

## 5. 數值容差

| 場景 | 門檻 | 說明 |
|---|---|---|
| 代數恆等式（短運算鏈） | `1.0e-12` | 預設 |
| 迭代或長運算鏈、資訊量不等式 | `1.0e-9` | 描述值的 `Verdict::within` 也用這一級 |
| 迭代逼近、查表誤差 | `1.0e-6`～`1.0e-3` | 須在測試內寫明理由 |
| 嚴格正的反例見證 | `> 1.0e-6` | 確保反例不是捨入誤差 |
| 完全相等 | `assert_eq` 或 `(a - b).abs() <= 0.0` | 只用於可精確表示的值與逐位律（零拷貝、雙緩衝） |

- **禁 `Double ==`**（NaN ≠ NaN，且會掩蓋意圖）；容差一律在測試內明寫。
- 殘差函式須傳播 NaN：取大用 `@markov.max_err`，門檻判定寫 `!(誤差 <= eps)`；
  寫成 `誤差 > eps` 時 NaN 為假，會被當成通過。
- 跨後端（wasm／wasm-gc／js／native）只宣稱容差內等值，不宣稱逐位相同。

## 6. 編碼與資料慣例

| 慣例 | 說明 |
|---|---|
| 主序乘積 | `col = x·\|Y\| + y`；`prod_encode(x, y, y_size~)`、`prod_decode(col, y_size~)` |
| 緊密 rank 打包 | 變數集以遮罩表示；`mask_size(m) = 2^(1 的個數)`；`rank_of(key, mask)` 與 `expand_key(t, mask)` 互逆 |
| 變數集型別 | 公開語法收 `Vars([0, 2])`，不收裸遮罩；因式化推論用編號陣列 `Potential.vars`，沒有 32 個的上限 |
| 編碼標籤 | `TAG_PROD`、`TAG_RANK`、`TAG_STRIDED`、`TAG_TWIN`、`TAG_ARENA`；`recode_zero_copy` 換標籤不搬資料 |
| 視圖 | `Kernel` 自帶 `off`、`rs`、`cs`；越界即中止，不自動夾取 |
| 類別編號 | `equiv_classes` 依首次出現連續編號；任意標籤先經 `Partition::of_labels` 壓緊 |

## 7. 命名慣例

| 對象 | 規則 | 例 |
|---|---|---|
| 定理 id | `T-<域>-<序號>` | `T-kp-5`、`T4-cech-1` |
| 定理測試 | 標題以定理 id 開頭 | `test "T-kp-5 …"` |
| 定理報告 | 定理編號或族名（如 `T-kp-1`、`T3-ness`）；`id: "——"` 為分區標題，**不計入定理數** | `cmd/main/main.mbt` |
| eDSL 描述值 | 大駝峰型別，建構子與型別同名，`run` 執行 | `Dagger(f, prior=mu)` |
| eDSL 名稱 | `Sign` 內的小寫短名，全庫唯一 | `dagger`、`ntf_tcore` |
| 殘差函式 | `*_residual`：0 成立，> 0 為反例 | `garbling_residual` |
| 見證函式 | `*_witness`、`*_check`：回傳 `Bool` | `zshare_witness`、`odsys_orth_check` |
| 就地函式 | `*_into`：寫進呼叫端緩衝 | `compose_into` |

## 8. MoonBit 程式慣例（本庫）

- `///|` 區塊註解與 `moon fmt`；整數一律 `Int32`。
- 領域型別違約 `abort`；精化型別與描述值 `raise IllFormed`（附語法名與被違反的規則）。
- 描述值建構時檢查、快照並預計算；`run` 只做查表與動態計算；可變緩衝只從 `run` 的參數進來。
- 熱迴圈直接呼叫執行層，不為每一步重建描述值。
- 測試檔：黑盒 `*_test.mbt`、白盒 `*_wbtest.mbt`。
- 硬上限：`Zdd` n ≤ 4096（`zdd_count` n ≤ 62、以遮罩表示集合的函式 n ≤ 31、`SetFam` n ≤ 16）、
  單張 `Potential` ≤ 28 個變數、`twin_joint` n ≤ 6。因式化推論的限制是寬度，不是變數個數。

## 9. 中英對照（核心詞）

| 中文 | English |
|---|---|
| 可執行定理 | executable theorem |
| 對稱么半 | symmetric monoidal |
| 餘單位／餘交換 | counit / cocommutativity |
| 自然性 | naturality |
| 描述值／執行層 | description value / execution layer |
| 精化型別 | refined type |
| 主張／裁決 | claim / verdict |
| 族／參數化態射 | family / parametric morphism |
| 三空間（正交／對偶／商） | three spaces (orthogonal / dual / quotient) |
| 殘差 | residual |
| 纖維 | fiber |
| 商映射 | quotient map |
| 定理報告 | theorem report |
