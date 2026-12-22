# notation.md — 記號、容差與命名約定

> 本文彙整全庫統一的數學記號、數值容差、編碼與命名慣例；新增定理／測試前先對照本檔。
> 理論正文見 [theory.md](theory.md)；查表見 [catalog.md](catalog.md)；
> 開發與文檔規則見 [AGENTS.md](../AGENTS.md)。

## 1. 範疇論記號

| 記號 | 含義 | 程式對應 |
|---|---|---|
| `f : X → Y` | 物件間態射 | `type F = Int -> Float`（物件＝`Int` 遮罩） |
| `g ∘ f` | 合成（**f 先行**） | `g(compose(f,g))` 與 `compose(g,f)` 相等——`compose(g,f)` 之引數序為 `(先行,後行)` |
| `⊗` | 張量（直積） | `tensor(g,f)`、`tensor_n(...)`（n 元） |
| `Δ_X` | 複製（comonoid） | `dup()`、`dup_n(n)` |
| `!_X` | 唯一到終對象 | `bang()` |
| `f†` | 轉置／對偶 | `transpose()`、`transposed(f)` |
| `1, ⊤, ⊥` | 單位與真假物件 | `true(), false()` |
| `f*`、`Δ*` | 拉回／共變 | `pullback()`、`pushforward(g,f)` |

## 2. 機率與資訊論

| 記號 | 含義 |
|---|---|
| `μ, ν, p` | 機率核／分布（`type Kernel`、`type Dist`——**注意 `Dist` 是 `Kernel` 的別名底層型，無 `.tab` 館方法**） |
| `cond(f,x)` | 條件化（參數 `x`）；`cond2`、`cond` 族 |
| `I(X;Y)`、`I(X;Y|Z)` | 互資訊（`mutual_info`、`cond_mi(j,a,b,c)`——引數序 **j; a; b; c＝I(a;b|c)**） |
| `H(p)` | 熵 |
| `kl(μ‖ν)` | KL 散度（逐位重加權公式；μ 不重加權） |
| `DPI` | 単調性（data processing inequality）：確定態射不增散度 |
| `ε_δ` | 負對數指標：δ∈(0,1]、μ∈[0,1]、ε≥0 |
| `P(X=x\|Y)`、`p(y\|x)` | 條件機率（`joint`, `pair`, `bcat`） |

## 3. 三空間特化（正交／對偶／商）

沿 `linalg.mbt` 第一同構定理模板（2026-12-22 批次，14 族 ×3）：

| 空間 | 數學內容 | 執行殘差形式 | 優值 |
|---|---|---|---|
| **正交** | 投影、極小、單位球、自伴 | `‖P²−P‖`、`‖Pᵀ−P‖`、`‖v−Pv‖`、`‖P₁+P₂−I‖` | **最小**（0 最優） |
| **對偶** | 配對、反序、伴隨 | `‖⟨f,v⟩−⟨v,f†v⟩‖`、`Δ(fg)=fΔg`、`D(fx,gy)≥D(x,y)` | **最大**（最優） |
| **商** | 商映射、纖維、不變量 | `‖π∘π−π‖`、`π(x)=π(x')⇒…`、`ker/Im/rank` | 相等／包含 |

- 條件句一律 `if A { … }`，**`else` 留空不寫**。
- 對偶族的「最優」以單側不等式（≥ 或 ≤）給出；商族以相等或纖維分離給出。
- 型別約束：非退化核、對稱核、秩 r、連通分量 2——寫進 doc 與斷言。

## 4. 層論記號（`sheaf/`）

| 記號 | 含義 | 實作 |
|---|---|---|
| `α, β, γ` | 範疇態射 | `morph` |
| `δ⁰, δ¹` | 1-細胞邊映射 | `d1` |
| `L⁰, L¹` | 胞腔層／邊層 | `L0`, `L1` |
| `ker, Im, rank` | 核、像、秩 | `ker_*`、`im_*`、`rank_*` |
| `rank–nullity` | `dim ker = n − rank` | `nul_*` |
| `⊕` 直和 | `L⁰⊕L¹` | `direct_sum_*` |
| `⊠` 範疇積 | 積物件 | `cprod_*` |
| `X ≅ Y` | 同構 | `iso_*` |

## 5. 數值容差（嚴格分級）

| 場景 | 門檻 | 說明 |
|---|---|---|
| 基線／相等律 | **`1.0e-12`** | 專案統一 epsilon；`assert_close`、`check_close*` |
| CI 型不等式（KL≥0、DPI、單調） | `1.0e-9` | 三值不等式 `check_close3(a,b,c,d,eps=1.0e-9)`——`a≤b≤c` 與 `d` 比較 |
| 嚴格正見證（> 0 的殘差／資訊） | `1.0e-6` | 如 `I>1e-6`、`res≤1e-6`、`p≥1e-9` |
| 零平方／精確等式 | `1.0e-18` | 如 `‖v‖² ≤ 1e-18`、`0≤…≤1e-18` |
| 容差一律**手動**比較 | — | **禁 `Double ==`**（IEEE：NaN≠NaN）；禁以 epsilon 掩飾應為恆等式之式子 |

- 跨後端（wasm/wasm-gc/js/native）只宣稱**容差內等值**，不宣稱逐位相同。
- 大位移遮罩（rank packed）先 `1<<n` 再使用；`Int` shift 右側型別為 `Int`。

## 6. 編碼與資料慣例

| 慣例 | 說明 |
|---|---|
| `mask_size = 2^popcount` | 子物件枚舉上界＝遮罩內 1 的個數之 2 冪（**非** `size()`；本庫禁 `size()` 語法） |
| `expand_key(a,b)` | 合成鍵；`rank_of(t)`＝位序；rank-packed 線性化 |
| 主序乘積 | `prod_index_*`／`unrank_*`：多因子索引之字典序 |
| TwinSeq / Arena / Strided | 第三輪起的三種編碼容器；**廢除全域位元遮罩** |
| 編碼標籤 | 定理級「碼長/無歧義/可解碼」證據（`*_codec_*`） |
| `bpe_special_id` | 特殊 token id **一律動態查**（禁硬編號） |
| `get_view` | 嚴格切片：越界即錯，不做自動夾取 |

## 7. 命名慣例

| 對象 | 規則 | 例 |
|---|---|---|
| 定理 id | `T-<域>-<序號>`（域＝族縮寫） | `T-kp-6`、`T-ntf-8`、`T-lkri-3` |
| cmd Thm | `id`＝定理 id（與測試同 id）；`name`＝繁中描述 | `Thm::{{ id: "T-bl-7", name: "…", ok: … }}` |
| 分隔節 | `Thm::{{ id: "——", name: "…", ok: true }}`——**不計入定理數** | 現有 14 個分隔 |
| 測試 | `test "<同 id>" {`——**測試 id ＝ 定理 id** | `test "T-kp-6"` |
| eDSL 高階 | `e_<域>_<動作>`；高階包 `markov.<域>.*` | `e_lnse_foldr`、`markov.optics.fam` |
| 內部定理輔助 | `pub fn <域>_*_check`（三空間批次） | `jp_orth_check` |
| 模組 | 小寫＋底線；根包名 `markov`；`root` 套件只 import `core` | `markov.mbt`、`sheaf/junction.mbt` |
| 專案禁則 | 禁 `typealias`、禁 `size()`、禁手動 `Show`；id 不得重複 | 見 AGENTS |

## 8. MoonBit 程式慣例（本庫）

- `///|` 區塊註解與 `moon fmt`；整數一律顯式 `Int32`（shift 右側為 `Int`）。
- 字串插值用 `\{x}`；整數後綴 `U`（`1U << n`）；`to_int()` 結構化型別方法。
- `mut struct` 欄位需 `mut`；`assert_true(cond, msg: "…")` 為全域斷言入口。
- 測試內以 `@pkg.symbol` 指名（避免遮蔽）；跨包只動 `pub` API。
- 測試檔：黑盒 `*_test.mbt`、白盒 `*_wbtest.mbt`、暫停閘 `pause_test.mbt`。
- `#warnings("-alert_experimental")`、`options("allow-experimental-packages": [...])`
  局部抑制；採用前先核查官方語法（見 README「工具鏈與語法基線」）。
- 硬上限：`zdd` n≤16、`ipfp` n≤10、`has_join_tree` m≤6、Blackwell 編碼 >10000 拒絕。

## 9. 中英對照（核心詞）

| 中文 | English |
|---|---|
| 可執行定理 | executable theorem |
| 對稱單oidal | symmetric monoidal |
| 餘單位／餘交換 | counit / cocommutativity |
| 自然性 | naturality |
| 負對數指標 | negative log indicator |
| 單調性 | monotonicity |
| 轉移閉包 | transition closure |
| 族／參數化態射 | family / parametric morphism |
| 三空間（正交／對偶／商） | three spaces (orthogonal / dual / quotient) |
| 殘差 | residual |
| 纖維 | fiber |
| 商映射 | quotient map |
| 定理報告 | theorem report |
| 暫停閘 | pause gate |
