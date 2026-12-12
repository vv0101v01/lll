# markov — 馬可夫範疇 · 14+17 種 eDSL 語法 · MoonBit

以專業、簡潔的 MoonBit 實作馬可夫範疇（Markov category）公理基底（範疇1）與
參數化態射、雙向光學、貝氏透鏡引擎（範疇2），共 **31 種 eDSL 語法**
（範疇1：12 高階 + 2 底層；範疇2：14 高階 + 3 底層——Cache Line、DMA、雙緩衝），
並從可執行計算中推論出定理與算法——所有定理皆有測試與定理報告支撐
（`moon check --deny-warn` 0 警告、`moon test --target all` 94/94（debug+release）、
`moon run cmd/main` 70/70 全綠）。

## 快速開始

```bash
moon check --deny-warn   # 靜態檢查（0 errors / 0 warnings）
moon test --target all   # 94 項定理測試（黑盒 + 白盒 × 4 目標）
moon run cmd/main   # 定理報告：70 項可執行定理逐條 PASS/FAIL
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

## 範疇2 · 17 種 eDSL 語法（`optics/edsl2.mbt`，檔頭有對照表）

| # | 語法 | 模組 | 定理 | | # | 語法 | 模組 | 定理 |
|---|------|------|------|-|---|------|------|------|
| 1 | `e_action` 等變檢驗 | action | T2-ac-1..2 | | 10 | `e_blex` 精確貝氏透鏡 | blex | T2-ex-1..2 |
| 2 | `e_pdouble` 重參數化封閉 | pdouble | T2-pd-1..3 | | 11 | `e_bvar` ELBO 恆等式 | bvar | T2-vb-1..2 |
| 3 | `e_repar2` 重參數化 2-態射 | pdouble | T2-pd-2 | | 12 | `e_popt` 參數化光學三律 | popt | T2-po-1..2 |
| 4 | `e_optic` 光學合成封閉 | optic | T2-op-1..3 | | 13 | `e_fb` 散度反饋橋恆等式 | fb | T2-fb-1..3 |
| 5 | `e_coend` 餘端 π₀ | coend | T2-co-1..2 | | 14 | `e_dyn` 動態軌跡不變量 | dynamic | T2-dy-1..4 |
| 6 | `e_residual` 上下文記憶 | residual | T2-rs-1..2 | | 15 | `e_cl` Cache Line 命中率（底層） | perf | T2-pf-1 |
| 7 | `e_tambara` 坦巴拉自然性 | tambara | T2-tm-1..2 | | 16 | `e_dma` DMA 分段預取（底層） | perf | T2-pf-2 |
| 8 | `e_six` 纖維族律 | six | T2-sx-1..2 | | 17 | `e_db` 雙緩衝 zero-copy（底層） | perf | T2-pf-3 |
| 9 | `e_groth` 格羅滕迪克總空間 | groth | T2-gr-1..3 | | | | | |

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
| `optics/action.mbt` / `pdouble.mbt` / `optic.mbt` | 範疇2：作用範疇、參數化雙範疇、雙向光學合成 |
| `optics/coend.mbt` / `residual.mbt` / `tambara.mbt` / `six.mbt` | 餘端與雙自然性、上下文記憶、坦巴拉模組、纖維光學族 |
| `optics/groth.mbt` / `blex.mbt` / `bvar.mbt` / `popt.mbt` | 格羅滕迪克構造、精確/變分貝氏透鏡、參數化光學 |
| `optics/fb.mbt` / `dynamic.mbt` / `perf.mbt` | 散度反饋、動態透鏡、Cache/DMA/雙緩衝三件套 |
| `optics/edsl2.mbt` | 範疇2 eDSL 17 語法薄包裝（檔頭對照表） |
| `cmd/main/main.mbt` | **定理報告**（70 項，與測試 ID 一一對應） |
| `THEORY.md` | 數學結構、定理清單與編碼約定 |

## 測試與驗證策略

- **黑盒** `*_test.mbt`：只走公開 API，共享 `check_close`/`check_kernel`（範疇1）與
  `check_close2`/`check_kernel2`（範疇2）輔助；
- **白盒** `markov_wbtest.mbt`：內部不變量（遮罩編碼、normalize、重寫輔助）；
- **定理報告** `cmd/main`：同一定理的獨立實例，逐條可執行 Bool；
- 數值律一律手動 eps 比較（避免 `Double ==` 的 IEEE 語義，NaN ≠ NaN）。
