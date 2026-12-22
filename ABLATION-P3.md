# P3 消融報告（三開關實測）

> 口徑：三開關對應 `T-lkri-6`（`lm/hctx.mbt` `t_lkri_6_check`，同名測試
> `lm/hctx_test.mbt`）；量測由 `moon run lm/audit --release --target native --
> ablation` 產出（2026-12-22，本機 release/native）。機制承重另有
> `T-lkri-1`（w_loss）、`T-lkri-2`（白名單）同名測試為證。

## ① 去 w_loss（遮罩段隔離，T-lkri-1 機制）

固定 fixture（真實狀態遞推 8 步、遮罩段 = 第 2–3 步）：

| 量 | w_loss **ON**（遮罩生效） | w_loss **OFF**（全 1） |
|---|---|---|
| loss（`online_nll_w`） | **8.03914206739285** | **10.828652740862655** |
| ‖dw‖²（`online_adapt_w` 2 步） | **1.8724947863997197** | **2.036628153783945** |

解讀：ON 時遮罩段（2 步）不進 loss（差值 2.7895…即該段貢獻）、不進梯度
（‖dw‖² 較低 7.9%）。全遮時 loss/梯度精確 0（`T-lkri-1` 測試斷言）。

## ② 去 ZDD（ModelActionMask 結構＋文法閘，T-lkri-6 機制）

固定 logits（6 候選；idx3 為非法、分數最高）：

| 量 | mask **OFF** | mask **ON** |
|---|---|---|
| argmax | **3（非法，0.9）** | **2（合法，0.2）** |

解讀：去 ZDD → 非法動作直接勝出；ON → `-1e300` 罰後合法次優（0.2）接管。
結構靜態閘（unk/pad/bos/sep/system/注入開）＋ ZDD 13 態文法第二道閘
疊於 decode（`decoder_enable_action_mask`，P1 已接線）。

## ③ 去白名單（引用過濾，T-lkri-2 機制）

固定候選 `w=[0.4,0.3,0.2,0.05,0.05]`、`W_t=[_,99,_,ok,ok]`（idx1=外來引用 99）：

| 量 | 白名單 **ON** | 白名單 **OFF** |
|---|---|---|
| p(外來 99) | **0.75**（W_t 內歸一） | **0.3**（原樣存活） |
| p(非 W_t idx0) | **0** | **0.4** |
| Σ p | **1** | 1（未過濾） |

解讀：去白名單 → 外來引用直接存活；ON → 非 W_t 罰 0、W_t 內歸一
（退化 → 白名單均勻；空名單 → 全 0，契約見 `whitelist_filter`）。

## ④ P3 鎖定上下文（非開關，供稽核）

- `T_train = 14,273,348`、`E = 2`（鎖定）、`P = T×E = 28,546,696`
- `B_cap = 0.5×P = 14,273,348`、`C_cap = 0.15×P = 4,282,004`、`audit = true`
- 審批門：`pretrain_paused = true`、`training_gate_open(true) = false`
  （簽核亦不放行，P3 獨立審批未下）；`E=4 預授權 = false`

## 對照測試

| 開關 | 機制測試 | 承重消融測試 |
|---|---|---|
| w_loss | `T-lkri-1 w_loss 梯度隔離`（lm/online_test） | 本檔 ① ＋ `lm/p2_test` CE 層 |
| ZDD/ModelActionMask | `T-lkri-6 機制消融承重`（lm/hctx_test） | 本檔 ② ＋ `T-lkri-2` mask 疊層 |
| 白名單 | `T-lkri-2 引用白名單硬過濾`（lm/decode_test） | 本檔 ③ |
