///|
/// ================================================================
/// 預訓練暫停閘（第四輪內部整頓）
/// ---------------------------------------------------------------
/// 決定：**暫停預訓練軌道**，算力改投「神經張量融合層」路線。
/// 理由（可稽核）：
///   1. 預訓練（lm/train，77MB 語料 → 2M tokens，native release ≈ 382s）
///      之邊際效益已見瓶頸：級聯/回饋未改善 held-out NLL（見 README
///      「失敗與權衡」：leaky 3.5161 / stride-1 3.4747 vs gate-only 3.5107）。
///   2. 新路線以「自由能快速學習 + 正交投影儲存」取代長時預訓練：
///      學習成本由譜維度（r）而非語料長度決定（範疇1 ntf.mbt，T-ntf-1..10）。
///   3. 已訓練狀態（lm/state.mbt 之存檔語意）保持凍結可用，解碼／示範
///      （lm/demo、lm/demo5、lm/decode）不受影響。
/// 效果：
///   - `moon run lm/train` 立即以 @@PAUSED 訊息退出，不再消耗算力；
///   - 既有預訓練函式（lm_pretrain / lm5_pretrain）**保留且行為不變**，
///     測試照常運行（可重現性不受影響）；
///   - 重啟方式：把 `pretrain_paused()` 改回 false（單一開關）。

///|
/// 預訓練是否暫停（單一開關；true = 暫停）。
pub fn pretrain_paused() -> Bool {
  true
}

///|
/// 暫停理由（供 runner 與文件引用；改為未暫停時回傳空字串）。
pub fn pretrain_pause_reason() -> String {
  if pretrain_paused() {
    "算力改投神經張量融合層（NTF）：自由能學習 + 正交投影儲存；" +
    "既有預訓練函式與已訓練狀態保留，解碼/示範不受影響。"
  } else {
    ""
  }
}

///|
/// runner 閘：是否應放行完整預訓練（= 未暫停）。
pub fn pretrain_should_start() -> Bool {
  !pretrain_paused()
}

///|
/// 暫停時建議之替代入口（文件與 runner 共用，避免訊息漂移）。
pub fn pretrain_alternative_entry() -> String {
  "moon test -p markov          # T-ntf-1..10（融合層定理）\n" +
  "moon run cmd/main            # 定理報告（154 項，含 T-ntf-*）\n" +
  "moon run lm/demo5 --release  # 已凍結狀態之解碼示範"
}

///|
/// 解暫停審批門（§11 P3）：開訓 = 未暫停 ∧ 獨立審批簽核。
/// `pretrain_paused()` 保持 `true`（P2/P3 代碼變更不自動放行）→
/// 本門恆關；把 paused 改 `false` 必須另走獨立審批（簽核位元
/// `approval_signed` 由審計入口持有，不隨功能提交附帶）。
pub fn training_gate_open(approval_signed : Bool) -> Bool {
  !pretrain_paused() && approval_signed
}

///|
/// E 增次政策（§11 P3）：E=2 鎖定（`t_train_lock_e2` 口徑）；E>2
/// 逐次增次須逐筆審批（`approvals` = 已核可增次數），**不預授權 E=4**
/// （E=4 需 approvals ≥ 2）。E<2 非法（不允許縮次）。
pub fn e_increment_authorized(e : Int32, approvals : Int32) -> Bool {
  if e == 2 {
    true
  } else if e > 2 {
    approvals >= e - 2
  } else {
    false
  }
}

///|
/// 工具/環境池授權門（§12.1、§11 P4）：Pool A **無工具/環境標籤**——
/// `text` 池（Pool A 合成語料）不需本門；`tool`/`env` 真實池訓練數據
/// **預設拒**，須另立授權（`approval_signed` 由獨立審批流程持有，
/// 不隨功能提交附帶）。在授權前，工具/環境面只可宣稱「合成標籤單測
/// ＋ 推理期引擎驗證」（T-lkri-2/6 口徑）。
pub fn tool_env_pool_authorized(
  pool_kind : String,
  approval_signed : Bool,
) -> Bool {
  if pool_kind == "tool" || pool_kind == "env" {
    approval_signed
  } else {
    true // text（Pool A）等非工具/環境池不受本門限制
  }
}
