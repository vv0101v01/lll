# eDSL 設計規格（v2）

> 本檔先於實作寫成，是 133 種語法的**唯一設計依據**。查表（名稱／模組／定理／記號）
> 請看 `moon run cmd/catalog` 的輸出；數學正文見 [theory.md](theory.md)。
> 語法基準：MoonBit `v1.0.0-rc3+59b6157b9`。

## 1. 兩條基本手法

**一、領域不變量編進型別。** 拿得到值，就代表不變量成立。

| 層 | 型別 | 建構失敗時 |
|---|---|---|
| 領域型別 | `Kernel`、`Dag`、`Lens`、`TypedOp`、`Partition`…（`pub struct`：可讀、套件外不可偽造） | `abort`：呼叫端違約，屬程式錯誤 |
| 精化型別 | `Stoch`（列隨機核）、`Law`（1→X 機率分佈）、`Vars`（變數集）、`FreeEnergy`（λ,ε,τ,δ 的合法域） | `raise IllFormed` |
| 描述值 | 每種語法一個型別（抽象 `struct`：連欄位都不外露） | `raise IllFormed`，附 `by`（語法名）與 `rule`（被違反的規則） |

能由資料推得的尺寸一律不再當參數（`Lens(get~, put~)` 自行推出 s、a），
「尺寸與資料不一致」因此寫不出來。

**二、零成本分期：能算的盡早算。**

描述值的生命週期分三層；能算的東西放在最早那一層。每層的邊界由 MoonBit 編譯器的
實際能力決定（`moonc v1.0.0-rc3` 實測，2026-12）：

| 層 | 時機 | 放什麼 | MoonBit 對應 |
|---|---|---|---|
| 編譯時 | 編譯期 | 字面常數、字面表 | `const` 只收字面運算（`1 + 1`、字串串接；函式呼叫一律 E4142，沒有 `const fn`／`comptime`）；release 模式折疊函式內字面運算、並把 `#inline` 小型純函式在呼叫端完全折疊（`f(21)` → `43`，js 與 native 實測；debug 不折疊）；字面 `ReadOnlyArray` 在 C／LLVM／Wasm-linear 後端保證靜態初始化；泛型在連結期單態化 |
| 建構時 | `T(...)` | 不變量檢查、快照、**一切可由建構參數導出的預計算**（`bayes`、`vfe`、表、形狀、最佳化結果…），存進描述值 | 建構子直接呼叫執行層函式；字面可定的資料寫成 `const`／字面表 |
| 執行時 | `run` | **查表**（回傳描述值內的預計算結果）與**動態運算**（只依賴 `run` 才傳入的資源與參數） | `run(self)` 只存取欄位；`run(self, 資源)` 只驗證資源，用預計算骨架處理動態輸入 |

- `run` 仍是唯一的執行入口；數值核心（`bayes`、`vfe`、`sum_product`…）是執行層，不認識描述值，
  由建構子的預計算段與 `run` 的動態段呼叫。
- 可變資源（緩衝、暫存、輸出面）**永遠不進描述值**，只在 `run(資源)` 時傳入。
- 熱迴圈直接呼叫執行層，不為每一步重建描述值。

## 2. 每個語法動筆前要定的四件事

### 2.1 參數：位置／標籤／可選

- **主詞**（被作用的那個東西）用位置參數，才能接管道；其餘一律標籤。
- 同型別的參數出現兩個以上，一律標籤（`rows~`、`cols~`；`prior~`、`likelihood~`）。
- 只有「存在公認預設值」時才給可選參數，並把預設寫進型別檔頭。
- 布林旗標改成列舉（`Edit::Add` / `Edit::Cut`）；遮罩整數改成 `Vars`。

### 2.2 不可變描述值

- 抽象 `struct`，欄位不外露；陣列與核在建構時快照，來源之後被改寫也不影響描述。
- 建構子在檢查與快照之後完成**預計算**（§1 分期的建構層），結果存進描述值；描述值建成後不可變。須整表表格化且規模不可行者（`cfactor`、`coglue`：小規模預計算，大規模維持可建構、`run` 時動態計算），或建構時計算會拒絕退化輸入者（`blex`／`fb`：含 NaN 似然的模型須可建構，見 T2-fb 回歸，`run` 時動態計算），或 `run` 產出動態資源者（`db`：每次 `run` 給出獨立緩衝）例外。
- 例外是零拷貝語法（`View`、`Migrate`、`Reinterpret`、`ZSlice`）：描述的是**窗口形狀**，
  緩衝在 `run(k)` 時才出現，別名語意留在執行端。

### 2.3 trait object

```moonbit
pub(open) trait Notation { fn notate(Self, Sheet) -> Unit }
pub(open) trait Syntax : Notation {
  fn sign(Self) -> Sign        // 靜態簽名：名稱、範疇、層級、模組、定理
  fn judge(Self) -> Verdict    // 執行描述所主張的命題
}
```

- `Array[&Syntax]` 是異質語法的共同貨幣：`gallery()`、`audit()`、`cmd/catalog` 都靠它。
- 語法種數由 `gallery().length()` 數出來，不再有手寫常數。
- `run` 的結果型別因語法而異（trait 沒有關聯型別），所以它是各型別的固有方法，不進 trait。
- `judge` 的語意固定為「**這個描述所主張的命題是否成立**」。`Query` 主張 d-分離、`Order` 主張
  可粗化、`Dagger` 主張貝氏恆等式；主張不成立時必須得到 `ok = false`，不得恆真。

### 2.4 運算子／管道／模板

| 手段 | 規則 |
|---|---|
| 運算子 | **只組描述，不呼叫 `run`**（組出的描述已含建構層預計算）；且只用在「任兩值都能合法組合」處（重載簽名不能 `raise`） |
| `then` 方法 | 組合可能不合法時改用會 `raise` 的方法（如 `Optic::then`） |
| 管道 | 主詞在第一位：`f |> Dagger(prior=mu) |> Dagger::run` |
| 模板 | `sheet <+ "\{f}† \| \{prior}"`：字面照抄，插值一律走 `Notation`，不走 `Show` |

運算子總表：

| 型別 | 運算子 | 意義 |
|---|---|---|
| `Expr`、`Circuit` | `g * f` | 合成 g∘f |
| | `f & g` | 張量 f⊗g |
| | `f ^ g`（僅 `Expr`） | 配對 ⟨f,g⟩ |
| `Vars` | `\|` `&` `-` `v[i]` | 聯集、交集、差集、成員 |
| `SetFam` | `\|` `&` `-` | 集合族的聯、交、差 |
| `Verdict` | `a & b` | 合取，保留較差的缺口 |

`Expr`／`Circuit` 的運算子先組出**未檢查**的語法樹，再由 `Rewrite(e)`／`Plan(c)` 在建構時做型別推導與最佳化；
推導成功才有值可以 `run`。這是「描述 → 精化 → 執行」三段。

## 3. 逐語法決策表

記法：`*` 表零拷貝或帶資源的底層語法，全部住在 `edsl_low/`；「主張」即 `judge` 驗證的命題。
分期見 §1：所有描述在建構時完成預計算，`run` 只做查表與依賴 `run` 參數的動態段。

### 範疇1（`markov/`，19）

| 語法 | 建構 | `run` | 主張 |
|---|---|---|---|
| dagger | `Dagger(f, prior~)` | `Kernel` | μ(x)f(x,y) = ν(y)f†(y,x) |
| dis | `Dis(f, tail~)` | `Disintegration` | 重建 = f |
| ae | `AlmostSure(f, g, under~)` | `Bool` | f =_μ g |
| glue | `Glue(apex~, left~, right~, a~, b~, c~)` | `Kernel` | 列隨機且 A 邊緣復原 |
| query | `Query(dag, v~, w~, given?)` | `Bool` | v ⫫ w ∣ S |
| order | `Order(e, below~)` | `Kernel?` | 存在粗化核（完整判定） |
| indep | `Indep(mu, nu)` | `Kernel` | I(X;Y) = 0 |
| lift | `Lift(f, params~)` | `Kernel` | 強制子與推前交換 |
| fiberwise | `Fiberwise(f, after~)` | `FiberMap` | 逐纖維單位律 |
| lens | `Lens(get~, put~)` | `Double` | 透鏡三律 |
| evolve | `Evolve(c, out~, steps?=1)` | `Kernel` | 冪展開 = 路徑和 |
| det | `Det(table, cod~)` | `Kernel` | 保 copy |
| reblanket | `Reblanket(dag, at~, edge~, edit?=Add)` | `Vars` | 毯 = 改圖後重算 |
| migrate | `Migrate(at?=(0,0), size~)` | `run(k) → Kernel` | 共享緩衝且元素對位 |
| twin | `Twin(dag, cpds~, pin~, to~)` | `Kernel` | 列隨機且一致性 |
| counter | `Counter(dag, cpds~, y~, pin?, given?, width?=20)` | `Interval` | 區間精確，且介入值與事實相同時等於條件機率 |
| zdd | `SetFam(n~, masks)` ＋ `\| & -`，n ≤ 16 | `(Zdd, Int32)` | 計數 = 逐集合清點 |
| rules | `Rules([Clause(body, head)], prior~)` | `Array[Double]` | 決策圖後驗 = 變數消去；規則矛盾即拒絕建構，並列出最小衝突核與最省修復 |
| cfactor | `SmModel(dag, cpds~, observed~)` | `Double` | c-分解鏈式律 |

### 範疇2（`optics/`，18，含神經張量 4）

| 語法 | 建構 | `run` | 主張 |
|---|---|---|---|
| action | `Action(f, source~, target~)` | `Double` | f∘σ = τ∘f |
| pdouble | `PDouble(cell~, from~, to~)` | `Double` | 2-cell 方塊交換 |
| repar2 | `Repar2(u, state~)` | `Param1` | 結果仍為置換 |
| optic | `Optic(l)` ＋ `then` | `Lens` | 合成後三律 |
| coend | `CoendData(n~, pts~, edges?)` | `Int32` | 類在關係上恆定 |
| residual | `Residual(f, prior~)` | `Double` | 全機率復原 |
| tambara | `Tambara(g, along~, base~)` | `Double` | 自然性 |
| six | `FiberLens(ls)` | `Double` | 逐纖維律 |
| groth | `Groth(fl)` | `Lens` | 總空間三律 |
| blex | `ExactBayes(prior~, likelihood~)` | `Double` | GetPut |
| bvar | `Elbo(prior~, likelihood~, obs~, guess~)` | `Double` | 缺口 = KL(q‖post) |
| popt | `ParamLens(p~, get~, put~)` | `Double` | 三律 |
| fb | `FeedbackLoop(d, guess~)` | `Double` | 橋恆等式 |
| dyn | `Dyn(l, against~, depth?=1)` | `Double` | 軌跡不變量相符 |
| ntf_lens | `NtfLens(k, read~, fe?)` | `(Double, Double)` | 收縮律 |
| ntf_fill | `NtfFill(k, fe?)` | `NtfLayer` | 基底正交、能量守恆、對座標置換等變 |
| ntf_project | `NtfProject(k, rank~)` | `Kernel` | 投影殘差正交 |
| ntf_tail | `NtfTail(k, fe?, scale?=1, underflow?=1e-30)` | `(Double, Int64, Double)` | 能量守恆 |

### 範疇3（`fep/`，15）

| 語法 | 建構 | `run` | 主張 |
|---|---|---|---|
| vfe | `Vfe(v, guess~, obs~)` | `Double` | F = KL(q‖post) − ln ν |
| surprise | `Surprise(p, at~)` | `Double` | I(x) ≥ 0 |
| complex | `Complexity(v, guess~)` | `Double` | F = 複雜度 − 準確度 |
| gfe | `Gfe(b, act~)` | `Double` | G 的分解恆等式 |
| value | `Value(b, act~)` | `Double` | 資訊增益恆等式且 ≥ 0 |
| precision | `Precision(gamma, err~)` | `Double` | 二次型 ≥ 0 |
| fisher | `Fisher(grad, variance~)` | `Array[Double]` | 重參數化不變 |
| ness | `Ness(chain, at~)` | `Double` | EPR ≥ 0 |
| fp | `FokkerPlanck(rho, step~, drift?=1, diffusion?=1, tol?=1e-3)` | `Double` | 平穩殘差 ≤ tol |
| gencoord | `GenCoord(coeffs, t~)` | `Double` | 座標重構 |
| sync | `Sync(p, onto~)` | `Array[Int32]?` | 存在置換共軛 |
| pc | `PredCoding(p, y~, steps?=2000, rate?=0.15)` | `Double` | 收斂到閉式後驗 |
| bethe | `BetheChain(u0~, u1~, u2~, p01~, p12~)` | `Double` | F_Bethe = −ln Z |
| ntf_free | `NtfFree(k, store~, onto~)` | `(Kernel, Double, Double)` | 誤差不增 |
| ntf_slave | `Slave(a, rank~, fast?, slow?, prior?=0, dt?, steps?)` | `(Double, Double, Double)` | 時程內學會、存妥，且 V 依速率 c 衰減 |

### 範疇4（`sheaf/`，21）

| 語法 | 建構 | `run` | 主張 |
|---|---|---|---|
| restrict | `Restrict(v, from~, to~)` | `Array[Double]` | 限制的函子性 |
| site | `Site(poset, covers)` | `Bool` | J1 ∧ J2 ∧ J3 |
| descent | `Descent(left~, u~, right~, v~)` | `(Array[Double], Bool)` | 唯一黏合 |
| germ | `Germ(v, from~, to~)` | `Double` | 限制保芽 |
| sheafify | `Sheafify(c, from~, to~, n~)` | `Double` | 單位自然性 |
| pullback | `Pullback(s, along~, from~, to~)` | `Double` | 自然性 |
| pushforward | `Pushforward(s, along~, from~, to~)` | `Double` | 單位自然性 |
| cellular | `CellSheaf(alpha~, beta~, gamma~)` | `Double` | δ¹δ⁰ = 0 |
| laplacian | `Laplacian(cell, x)` | `(Double, Double)` | ⟨x,Lx⟩ = ‖δx‖² |
| cech | `Cech(cover, n~)` | `Int32` | dim H⁰ = \|X\| 且 H¹ = 0（函式層鬆弛） |
| vorobev | `Vorobev(contexts)` | `Bool` | 有連結樹 |
| diffuse | `Diffuse(dims, links~, from~)` | `Array[Double]` | 極限處梯度為零且能量收支平衡 |
| contexts | `Contexts(margs, over~)` | `Array[Int32]?` | 聯合分佈存在；`Some` 為極小的矛盾語境 |
| ci | `CiGlue(margs, over~, n~, sweeps?=50)` | `Gibbs` | 邊緣復原 |
| maxent | `MaxEnt(star, rival~, over~)` | `Bool` | p* 熵最大 |
| behaviour | `Behaviour(n)` | `Double` | 限制函子性 |
| chord | `Chord(g)` | `Graph` | 弦性且只增邊 |
| jtree | `JTree(g)` | `(Array[Int32], Array[Int32])` | running intersection |
| hyper | `Hypergraph(n~, edges)` | `Bool` | α-非循環且對偶對合 |
| coglue | `Cosheaf(h, pots)` | `Kernel` | 黏合 = 分割函數 |
| ntf_section | `NtfSection(s, rank~, fe?)` | `(Double, Double)` | 限制—黏合律（λ=0） |

### 範疇5（`ops/`，14）

| 語法 | 建構 | `run` | 主張 |
|---|---|---|---|
| typed | `Interchange(f~, g~, f2~, g2~)` | `Double` | 交換律 |
| circuit | `Plan(c)`（`Circuit` 運算子） | `TypedOp` | 最佳化保義 |
| opalg | `OpClosure(ops)` | `Double` | 馬可夫算子複合封閉 |
| trace | `Yank(x)` | `Double` | 拉直律 |
| poly | `Poly(arity)` | `Bool` | 合成單位律 |
| dynorg | `Transport(s, f~, via~, g~, into~)` | `Double` | 輸送函子性 |
| odsys | `Series3(s1, s2, s3)` | `Double` | 串聯結合律 |
| flow | `Flow(m, s~, t~)` | `Double` | 流半群律 |
| dyncat | `DynCat(s1~, s2~, t1~, t2~)` | `Double` | 交換律 |
| bisim | `Bisim(f, obs~)` | `Array[Int32]`（類） | 等價關係 |
| sds | `Sds(p, s~, t~)` | `Double` | Chapman–Kolmogorov |
| behav | `Behav(inputs)` | `Double` | 恆等行為 |
| coarsen | `Coarsen(k, by~, tol?=1e-9)` | `Double` | 缺陷 ≤ tol |
| colgen | `ColGen(lp, basis~, max_iter?=64)` | `CgResult` | 最優且對偶間隙 0 |

### 跨範疇黏合（`glue/`，26）

五範疇在馬可夫範疇的共同隨機通道上黏合：每個範疇的原生物件經由 §4 的中立載荷
`Envelope` 投影為一對 `(overlap : Law, fiber : Stoch)`——`overlap` 是覆蓋交集
A 上的限制，`fiber : A ⇝ B_c` 是局部翼——並由各範疇原生定理算出 `native_gap`。
對任一個子集 S ⊆ {1,2,3,4,5}、|S| ≥ 2（C(5,2)+C(5,3)+C(5,4)+C(5,5) = 26），
`Glue::strict` 建構 k 翼黏合聯合
`P(a, (b_c)) = μ(a) · ∏_{c∈S} f_c(a, b_c)`（|A|·∏|B_c| ≤ 4096）。

| 語法 | 建構 | `run` | 主張 |
|---|---|---|---|
| `glue[i,…]`（26 種，2 ≤ k ≤ 5） | `Glue::strict([Component, …])`／`glue_1_2`…`glue_1_2_3_4_5` | `Kernel`（黏合聯合，1×(|A|·∏\|B_c\|)） | Čech 交集一致、各範疇原生不變量、列隨機、逐補丁限制復原、預計算一致性 |

- 題名 `Sign.name = "glue[1,2,…]"`、`Sign.cat = Markov`（共同基底）、
  `Sign.home = "glue"`、`Sign.theorems = "T-glue-k"`；記號 `⟨1 ⊞ 2 ⊞ …⟩`。
- `Glue::patch(c)` 由 joint 邊緣化還原補丁 A×B_c；`Glue::project(T)` 邊緣化到子覆蓋 T，
  協調律 `G(S)|_T = G(T)` 由 `coherence_residual` 對所有子覆蓋逐格裁決。
- 五個原生投影：範疇1 `Stoch`、範疇2 `MonoOptic` → `Envelope` → `Ctx`（全概率＋貝氏）、
  範疇3 `VarFree`（`VarFree::prior` 對齊共同邊界 + 精確後驗 VFE 下界等式）、
  範疇4 `ZView` → `Envelope`（補丁 4 格遮罩 `0b1111`）→ `glue_marginals`／
  `bell_violation`／`ipfp_marginal_residual`、範疇5 `TypedOp` → `Envelope` →
  `op_to_markov` + 非單位函子性 + `iface_roundtrip_residual`。
- 可證偽性：交集或原生不變量不一致時 `Glue::Glue(...).judge().ok = false` 且
  `Glue::strict` 以 `IllFormed(by="glue")` 拒絕；`glue_test.mbt` 以交集不一致、
  `cmd/main` 以 FEP 先驗偏離為**互異**負見證；`ops/iface.mbt` 補齊第五個端口，
  五範疇零拷貝往返全綠。

### 底層（`edsl_low/`，20）

| 語法 | 建構 | `run` | 主張 |
|---|---|---|---|
| rewrite* | `Rewrite(e)` | `Expr` | 保義且節點不增 |
| view* | `View(row~)` | `run(k) → ZView` | 寫入即可見 |
| reinterpret* | `Reinterpret(rows~, cols~)` | `run(k) → Kernel` | 共享緩衝且順序不變 |
| zshare* | `Envelope`（領域型別） | `Bool` | 往返全程同緩衝 |
| cl* | `CacheLine(trace, lines~, window?=1)` | `(Double, Double)` | 命中＋未命中 = 1 |
| dma* | `Dma(off?=0, len~, stage~)` | `run(src, staging~)` | 分段搬運 = 直接複製 |
| db* | `DoubleBuffer(n)` | `DblBuf` | 交換只換指標 |
| ntf_pack* | `NtfPack(k, onto~, tile?=4)` | `Double` | 分塊 = 樸素 |
| ntf_tcore* | `NtfTcore(core, x~, y~)`（`TCore`） | `(Double, Double)` | 不物化 = 物化 |
| scratch* | `Scratch(a)` | `run(x, into~)` | 就地 = 參考 |
| logtab* | `LogTab(lo~, hi~, n~)` | `run(x)` | 實測誤差 ≤ 理論界 |
| sypack* | `SyPack(packed)` | `run(x)` | 半存儲 = 稠密 |
| bsr* | `Bsr(full, n~, block~)` | `run(x)` | 稀疏 = 稠密 |
| dirty* | `Dirty(dag, weight~, bias~, value~, set~)` | `Array[Double]` | 增量 = 全量 |
| zview* | `ZSlice(at~, len~)` | `run(v) → ZView` | 切片與複合對位 |
| sram* | `Sram(seq, addrs~, cap~)` | `Int32` | 節省量 = 前 cap 高頻次之和（最優） |
| fuse* | `Fuse(f, after~, probe?)` | `run(x)` | 融合 = 兩趟（函式須純） |
| tile* | `Tile(block)` | `run(a, b, n~)` | 分塊 = 樸素 |
| pim* | `Pim(banks)` | `run(x)` | 部分和歸約 = 全和 |
| ntf_sched* | `NtfSched(k, onto~, tile?=4)` | `(Double, Double)` | 排程 = 樸素 |

## 4. 載荷與端口（`edsl_low/envelope.mbt`）

- 端口由字串改為型別：`Cat`（五範疇）與 `Port = In(Cat) | External`。未知端口不可能存在；
  外部字串只在邊界經 `Port::parse` 進來。
- 封包佈局由 `marks : Array[Int32]` 改為 `Layout = Dense(a, b) | Stepped(rows, cols, rs, cs)`。
- 各範疇以 `iface_glue`／`iface_release` 在原生型別與 `Envelope` 之間互轉，共享同一緩衝
  （`ops/iface.mbt` 的 `Dense(inn, out)` 補齊第五個端口 `In(Ops)`）。

## 5. 新增一種語法的步驟

1. 在本檔第 3 節加一列，填滿四欄；填不出「主張」就不是一種語法。
2. 建抽象 `struct` 與 `T::T(...) raise IllFormed`；建構子依 §1 分期：`require` → 快照 → 預計算（結果存進描述值；須整表表格化且不可行者除外，見 §2.2）。
3. 寫 `run`、`impl Notation`、`impl Syntax`。
4. 把一個主張成立的樣本加進該套件的 `gallery()`（零拷貝或硬體導向的語法一律進 `edsl_low/`）。
5. 測試至少三條：正例、主張不成立的反例、建構被拒的反例。
