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
