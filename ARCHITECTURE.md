# 專案串聯建議 — 架構規劃、層級黏合、雙向管線

> 範圍：markov 專案 cat1–5 五大結構域（公理基底、光學、自由能、層論、操作元/動力系統）
> 之整合藍圖。本文件為**建議**（roadmap），非現行約定；現行約定見 `AGENTS.md` 與 `THEORY.md`。

---

## 一、架構規劃（分層與依賴方向）

```
L4 閘門層   CI stable_check.yml：deny-warn 0 / fmt / 4 target × debug+release
L3 驗證層   44 個 *_test.mbt（177 tests）＋ cmd/main 定理報告（119 Thm）
L2 eDSL 層  edsl / edsl2 / edsl3 / edsl4 / edsl5 — 80 種薄包裝 + *_export() 計數
L1 結構層   optics（範疇2）· fep（範疇3）· sheaf（範疇4）· ops（範疇5）
L0 公理層   markov/ root：Kernel/Dist、張量、copy/discard、law_*（局部可執行公理套件）
```

**鐵律**：依賴嚴格向下（L(n) 只可依賴 L(n−1) 與更低層）；同層結構互不 import，
跨層黏合一律經由建議中之 `bridge/` 套件（見第二節），避免循環依賴。

**新增結構的標準管線**（cat1–5 已驗證）：
`L0 公理 → L1 結構（殘差定理）→ L2 eDSL（薄包裝+export）→ L3 測試+cmd 分節 → L4 全閘門 → 文檔同步`。

---

## 二、層級黏合（跨結構橋接建議）

同層四結構目前彼此獨立；以下六座橋把它們串成一張網。每座橋 = 一個轉換函子
＋一組交換殘差（`*_bridge_residual ≈ 0`），落地於建議之 `bridge/` 套件
（只依賴兩側，兩側互不依賴）。

| # | 橋 | 兩端 | 交換律（殘差定理） | 價值 |
|---|----|------|--------------------|------|
| B1 | **透鏡 ↔ 開放系統** | `optics/dynamic.mbt` ↔ `ops/odsys.mbt` | `lens_to_open ∘ open_to_lens ≅ id`（get/put ↔ A,B,C,D 往返） | §24 與 §30 已暗示同構；顯式化後動態透鏡定理可直接移植到開放系統 |
| B2 | **行為層 ↔ 行為函子** | `sheaf/behaviour.mbt` ↔ `ops/behavior.mbt` | `behavior(restrict f) = restrict(behavior f)`（函式層世界 ↔ 態射世界） | 層黏合原理與行為函子共用「行為=路徑」語意，統一 test data |
| B3 | **餘端 ↔ 跡** | `optics/coend.mbt` → `ops/traced.mbt` | dinaturality 驗證器抽共用（`f: A⊗X→B⊗Y` 指標映射） | 兩處各自實作過同一 dinaturality 模式；共用可消重複 |
| B4 | **冪迭代 ↔ 分佈迭代** | `coalgebra.mbt`（root）↔ `ops/sds.mbt` | 不動點求解統一：`fixed_pt(f,x₀)` 對 πP=π 與行為冪級數同源 | 消除兩套迭代器；遍歷收斂定理可同時覆蓋煤炭數 |
| B5 | **線路圖 ↔ 層截面** | `ops/circuit.mbt` ↔ `sheaf/`（site/descent） | fuse/idewire 重寫 = descent 粘合的線路圖特例 | 範疇4 的黏合公理直接賦予線路圖重寫正確性 |
| B6 | **離散 ↔ 連續遍歷** | `ops/sds.mbt` ↔ `fep/ness.mbt` | 離散 CK 收斂 ↔ Fokker–Planck 不動分佈（離散化一致性） | 自由能非平衡穩態獲得可執行的離散見證 |

**優先序**：B1（同構最明確、兩側 API 都齊）→ B3（消重複最直接）→ B2 → B4 → B5 → B6。

---

## 三、雙向管線

### 3.1 正向管線（抽象 → 計算 → 定理）
```
公理宣告(L0) → 結構實作(L1) → 殘差定理 → eDSL 薄包裝(L2)
   → 可執行測試(L3) → cmd 分節報告 → CI 閘門(L4) → THEORY/README 同步
```
- 每一環的**對賬數**互相鉗制：80 eDSL ↔ 119 Thm ↔ 177 tests ↔ 44 test 檔，
  任一數字變動必須四處同步（文檔已列公式）。
- `edsl*_export()` 計數是正向管線的**清單見證**；cmd 報告是其**逐條復核**。

### 3.2 反向管線（定理 → 反例 → 精化）
```
殘差 > 0 的證據 → 反例構造 → 收緊公理/修正實作 → THEORY 更新 → 回灌測試
```
- 範例：(A5) 不公設 copy 自然性——`preserves_copy` 殘差即反例發生器。
- **恆真永綠審查輪**（本輪已實行）是反向管線的守門員：
  ① 斷言必須由獨立路徑計算；② 必須可證偽（補負見證）；
  ③ 刪除由構造永真的比較式與恆等函式。

### 3.3 程式層雙向往返（get/put 型）
- cat2 透鏡已具 `put∘get ≈ id` 往返律；建議 B1 落地後把同一往返律
  提升為開放系統的**界面往返**（`run∘mk ≅ id`），成為跨結構的統一雙向協定。
- eDSL 正向編譯（語法→殘差）與 cmd 反向審計（報告→測試 ID）構成
  開發期的雙向管線：寫新語法必產新 Thm，新 Thm 必對應新測試檔。

### 3.4 管線健康度指標（建議納入 CI 附加檢查）
| 指標 | 現值 | 鉗制 |
|------|------|------|
| eDSL 總數（Σ export） | 80 | README 標題 + THEORY |
| 定理報告 Thm | 119 | cmd 輸出尾行 |
| 測試 | 177 × 4 target × 2 profile | moon test |
| 恆真審查 | 每結構至少 1 負見證或實測量測 | review 輪 checklist |

---

## 四、落地順序建議

1. **bridge/ 套件骨架**（`moon.pkg` 只 import 兩側）＋ B1 透鏡↔開放系統（最小可行）。
2. B3 dinaturality 驗證器抽共用（純去重，無新數學）。
3. B2/B4 依次；B5/B6 涉及新定理，各自獨立 cat6/cat7 範疇。
4. 每座橋落地即走第三節正向管線全鏈（測試、cmd +N、文檔、閘門）。
