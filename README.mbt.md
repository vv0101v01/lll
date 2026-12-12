# markov — 馬可夫範疇 · 14 種 eDSL 語法 · MoonBit

以專業、簡潔的 MoonBit 實作馬可夫範疇（Markov category）全域/局部公理、14 種 eDSL
語法（12 種高階邏輯 + 2 種底層加速：圖重寫、zero-copy），並從可執行計算中推論出
定理與算法——所有定理皆有測試與定理報告支撐（`moon check` 0 警告、`moon test` 62/62、
`moon run cmd/main` 53/53 全綠）。

## 快速開始

```bash
moon check    # 靜態檢查（0 errors / 0 warnings）
moon test     # 62 項定理測試（黑盒 + 白盒）
moon run cmd/main   # 定理報告：53 項可執行定理逐條 PASS/FAIL
moon fmt      # 格式化（v0.10.x 規範：Int → Int32 等）
```

## 公理宣告（謹慎且正確）

馬可夫範疇作為**局部可執行公理套件**宣告（非假設為全域）：

- (A1) 對稱單oidal：單位與結合、交換、重括號、張量函子性與單位；
- (A2) 每物件交換餘單oid：Δ 結合/餘交換/餘單位；
- (A3) ⊗ 相容（自然性）；
- (A4) 單位為終對象：X→1 態射唯一（皆 = `!`）；
- (A5) **不公設 copy 自然性**：FinStoch 中 f 保持 Δ ⇔ f 確定；
      隨機核（如 coin）為反例——殘差 > 0 是可計算證據。

公理總檢：`axiom_report()` 逐條 PASS（13 條），見 `standard.mbt` 與定理報告 A1–A5。

## 14 種 eDSL 語法（`edsl.mbt`，檔頭有語法→模組→定理對照表）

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
| 11 | `evolve` 行為函式（煤炭數） | coalgebra | T-co-1..3 |
| 12 | `det` 確定性核 | det | T-det-1..3 |
| 13 | `rewrite` **圖重寫**（底層） | rewrite | T-rw-1/2/4 |
| 14 | `view` **zero-copy 視圖**（底層） | zerocopy | T-zc-1..3 |

## 檔案地圖

| 檔案 | 內容 |
|------|------|
| `markov.mbt` | 公理層：Kernel/Dist、張量/交換/重括號、copy/discard、全套 `law_*`、`preserves_copy` |
| `det.mbt` | 確定性態射：封閉性、特徵定理（保 copy ⟺ 確定） |
| `conditional.mbt` / `bayes.mbt` / `ae.mbt` | 解體重建與後驗、貝氏恆等式與匕首、a.e. 相等 |
| `kproduct.mbt` | 乘積/邊緣/KL/互信息/條件互信息（遮罩編碼） |
| `blackwell.mbt` | 布萊克威爾序：garbling 搜尋（push/const/det）+ 證偽證書（R-pin/R-rows） |
| `param.mbt` | 參數族 Family、Kleisli 單位律、強制子、共享參數定理 |
| `indexed.mbt` | 狀態索引範疇（FiberMap 函子性）與貝氏透鏡三律 |
| `coalgebra.mbt` | 隨機煤炭數：行為=路徑和、冪迭代平穩、多項式動力系統與熵率 |
| `presheaf.mbt` | 邊緣預層：限制、CI 黏合、不相容證書 |
| `blanket.mbt` | 因果馬可夫毯、d-分離（Bayes-ball）、BN 聯合 |
| `standard.mbt` | FinStoch 公理總檢、線路圖求值（確定封閉） |
| `rewrite.mbt` / `zerocopy.mbt` / `edsl.mbt` | 圖重寫優化、zero-copy 緩衝、14 語法薄包裝 |
| `cmd/main/main.mbt` | **定理報告**（53 項，與測試 ID 一一對應） |
| `THEORY.md` | 數學結構、定理清單與編碼約定 |

## 測試與驗證策略

- **黑盒** `*_test.mbt`：只走公開 API，共享 `check_close`/`check_kernel` 輔助；
- **白盒** `markov_wbtest.mbt`：內部不變量（遮罩編碼、normalize、重寫輔助）；
- **定理報告** `cmd/main`：同一定理的獨立實例，逐條可執行 Bool；
- 數值律一律手動 eps 比較（避免 `Double ==` 的 IEEE 語義，NaN ≠ NaN）。
