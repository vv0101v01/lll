#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""三張互不混淆的帳本（systemlll / Brain-1 規劃用）。

(a) 現行 lm5_pretrain：16k（n_merges=16097, vsz=16385）與預設 Brain-2
    （n_merges=32481, vsz=32769, n_ctx=512）在明確程式點的 Double 數組
    「下界」——只計必然存活的 dense Double；不雙計共享引用（gate 包裝
    gate_rows、emb.tab 是 arena 池內視圖、s1/s2 經 mk_opensys 零拷貝、
    ssm_start 與 ssm 共享矩陣/BSR、likes_d 與 likes 同 row）；
    tokens（Int32）、HashMap、BSR 索引（row_ptr/col_idx Int32）、
    Array header 一律另列不計入。
(b) Brain-1 可微主幹 nnz 形狀表：驗算 <= 3,350,000（BSR 按 vals.length()）。
(c) 推理 RAM 與訓練 RAM 雙帳：可學權重、凍結表、派生快取 E_cache/logits、
    slice 緩衝；訓練期梯度、Adam m,v=2*nnz、暫時計數與批次緩衝分列。
"""

MB = 1024.0 * 1024.0

# =====================================================================
# 帳 (a)：現行 lm5_pretrain 程式點 Double 下界
# =====================================================================

# 組態
CFG = {
    "16k": dict(vsz=16385, n_merges=16097, csz=512, n_ctx=512, nt=14273348),
    "brain2": dict(vsz=32769, n_merges=32481, csz=512, n_ctx=512, nt=2000000),
}
HSZ = 256      # n_states
D = 128        # 投影維
L = 2          # n_layers（lm5_config_default）
NSLOT = 16     # n_slots
TTEMP = 5      # temps = [0.9,0.95,1.0,1.1,1.25]
ARENA = 1 << 22  # train/main arena_new(1<<22)
LOGBINS = 4096   # mk_logtab(1e-6, 1.0, 4096)
BPE_STR = 31     # special_tokens().length()
DECWIN = 8       # decoder_window()


def dcount(vsz, csz, hsz=HSZ, d=D, l=L, k=NSLOT, tt=ARENA):
    """Return dict of named dense-Double array sizes for one config."""
    A = {}
    # --- 語料/編碼 ---
    A["toks"] = ("Int32[nt]", "tokens")          # 另列，不計入 Double
    # --- 3) unigram ---
    A["freq"] = vsz
    A["p1"] = vsz
    # --- 4) ctx order（Int32 另列） ---
    # --- 5) 共現 ---
    A["vc"] = vsz * csz
    A["nv"] = vsz
    A["nc"] = csz
    # --- 6) PPMI ---
    A["ppmi"] = vsz * csz
    # --- 7) 投影 ---
    A["om"] = csz * d
    A["raw"] = vsz * d
    A["arena_pool"] = tt           # emb.tab 視圖在此池內，不另計
    # --- 8) k-means ---
    A["cent"] = hsz * d
    A["bestsim"] = vsz             # row_ok Bool / assign Int32 另列
    # --- 9) gate ---
    A["gate_rows"] = vsz * hsz     # gate=mk_flat 包裝，零新配
    # --- 10) tt ---
    A["tf"] = hsz * hsz
    A["xf"] = hsz
    A["tt"] = hsz * hsz
    A["tmp"] = hsz
    # --- 11) 教師 StateDyn + cnt1 ---
    # state_dyn_new: a1,b1,a2,b2,c2,d2 = 6h^2（s1/s2 零拷貝引用）
    #                series a,b,c,d      = 9h^2（opsys_series 新配）
    #                xf,xs               = 2h；tt 傳入共享
    A["sdyn_dense"] = 15 * hsz * hsz + 2 * hsz
    A["sdyn_bsr_vals_ub"] = (2 * hsz) * (2 * hsz)  # dense 上界（數據依賴）
    A["cnt1"] = hsz * vsz
    # --- head_new2：常駐 Head + 暫時 ---
    A["head_w"] = hsz * d
    A["head_likes"] = hsz * vsz    # likes_d 與 likes 同 row，不雙計
    A["head_likes_proj"] = hsz * vsz
    A["head_log_p1"] = vsz
    A["head_logtab"] = LOGBINS
    A["h2_transient"] = (          # e2/wmat/w/z/p/gvec/fpack/g/mass/d^2...
        vsz * d + hsz * d + hsz * d + vsz + vsz + vsz
        + d + d * (d + 1) // 2 + d + hsz + hsz + d * d + d * d
    )
    # head_new2 建構期第二份（外部 cnt 與內部 likes/likes_proj 並存）
    A["h2_build"] = (A["head_likes"] + A["head_likes_proj"]
                     + A["head_log_p1"] + A["head_logtab"] + A["h2_transient"])
    # --- 12) bank ---
    A["bank_tk"] = hsz * hsz       # slot_bank_from_tt 暫時
    A["bank_gbar"] = k * k         # coarsen_kernel 新配 k×k
    A["bank_inv_mass"] = 2 * k
    # --- 13) Ssm5 + cnt2 ---
    A["ssm_layers_dense"] = l * (15 * hsz * hsz + 2 * hsz)
    A["ssm_layers_bsr_ub"] = l * (2 * hsz) * (2 * hsz)
    A["ssm_bufs"] = 3 * hsz
    A["cnt2"] = hsz * vsz
    A["mu0_prev"] = 2 * hsz
    A["one1"] = 1
    # ssm_start = ssm5_clone：狀態獨立、矩陣/BSR 共享 → 只加狀態
    A["ssm_start_state"] = l * 2 * hsz + 3 * hsz + k
    # --- Decoder（decoder_new_dyn） ---
    A["dec_pref"] = vsz
    A["dec_likes_temp"] = TTEMP * hsz * vsz   # 每溫度獨立 hs×vs buf
    A["dec_stdyn_dense"] = 15 * hsz * hsz + 2 * hsz
    A["dec_stdyn_bsr_ub"] = (2 * hsz) * (2 * hsz)
    A["dec_ssm_state"] = l * 2 * hsz + 3 * hsz + k
    A["dec_misc"] = hsz             # mu_cur（ring Int32 另列）
    return A


# 程式點：(alloc 集合, last 集合) 以數組名列舉
# 說明：MoonBit let 綁定保守活到函式尾；此處用「最後使用點」做精確下界。
POINTS = [
    ("P_uni",   ["freq", "p1"]),
    ("P_ppmi",  ["freq", "p1", "vc", "nv", "nc", "ppmi"]),
    ("P_proj",  ["p1", "ppmi", "om", "raw"]),
    ("P_embed", ["p1", "arena_pool"]),
    ("P_kmeans", ["p1", "arena_pool", "cent", "bestsim"]),
    ("P_gate",  ["p1", "arena_pool", "gate_rows", "tf", "xf", "tt", "tmp"]),
    ("P_sdyn",  ["p1", "arena_pool", "gate_rows", "tt",
                 "sdyn_dense", "sdyn_bsr_vals_ub", "cnt1"]),
    ("P_head1", ["p1", "arena_pool", "gate_rows", "tt", "sdyn_dense",
                 "sdyn_bsr_vals_ub", "cnt1",
                 "head_w", "head_likes", "head_likes_proj", "head_log_p1",
                 "head_logtab", "h2_transient"]),
    ("P_bank",  ["p1", "arena_pool", "gate_rows", "tt", "sdyn_dense",
                 "sdyn_bsr_vals_ub",
                 "head_w", "head_likes", "head_likes_proj", "head_log_p1",
                 "head_logtab",
                 "bank_tk", "bank_gbar", "bank_inv_mass"]),
    ("P_ssm",   ["p1", "arena_pool", "gate_rows", "tt", "sdyn_dense",
                 "sdyn_bsr_vals_ub",
                 "head_w", "head_likes", "head_likes_proj", "head_log_p1",
                 "head_logtab", "bank_gbar", "bank_inv_mass",
                 "ssm_layers_dense", "ssm_layers_bsr_ub", "ssm_bufs",
                 "cnt2", "mu0_prev", "one1",
                 "ssm_start_state"]),
    ("P_head2", ["p1", "arena_pool", "gate_rows", "tt", "sdyn_dense",
                 "sdyn_bsr_vals_ub",
                 "head_w", "head_likes", "head_likes_proj", "head_log_p1",
                 "head_logtab",
                 "bank_gbar", "bank_inv_mass",
                 "ssm_layers_dense", "ssm_layers_bsr_ub", "ssm_bufs",
                 "cnt2", "mu0_prev", "ssm_start_state",
                 "h2_build"]),
    ("P_ret",   ["p1", "arena_pool", "gate_rows", "tt", "sdyn_dense",
                 "sdyn_bsr_vals_ub",
                 "head_w", "head_likes", "head_likes_proj", "head_log_p1",
                 "head_logtab",
                 "bank_gbar", "bank_inv_mass",
                 "ssm_layers_dense", "ssm_layers_bsr_ub", "ssm_bufs",
                 "mu0_prev", "ssm_start_state"]),
    # train/main 解碼（dc 與 dct last-use 不重疊：dc 止於 @@GEN5，dct 起於 thinker）
    ("P_dec_dc", ["p1", "arena_pool", "gate_rows", "tt", "sdyn_dense",
                  "sdyn_bsr_vals_ub",
                  "head_w", "head_likes", "head_likes_proj", "head_log_p1",
                  "head_logtab",
                  "bank_gbar", "bank_inv_mass",
                  "ssm_layers_dense", "ssm_layers_bsr_ub", "ssm_bufs",
                  "mu0_prev", "ssm_start_state",
                  "dec_pref", "dec_likes_temp", "dec_stdyn_dense",
                  "dec_stdyn_bsr_ub", "dec_ssm_state", "dec_misc"]),
    ("P_dec_dct", ["p1", "arena_pool", "gate_rows", "tt", "sdyn_dense",
                   "sdyn_bsr_vals_ub",
                   "head_w", "head_likes", "head_likes_proj", "head_log_p1",
                   "head_logtab",
                   "bank_gbar", "bank_inv_mass",
                   "ssm_layers_dense", "ssm_layers_bsr_ub", "ssm_bufs",
                   "mu0_prev", "ssm_start_state",
                   "dec_pref", "dec_likes_temp", "dec_stdyn_dense",
                   "dec_stdyn_bsr_ub", "dec_ssm_state", "dec_misc"]),
]

# 另列（不計入 Double 下界）
EXTRA = {
    "16k": [
        ("tokens Int32[T_train]", "14,273,348 × 4 B = 54.44 MiB"),
        ("ctx_idx HashMap", "csz=512 鍵（Int32→Int32），桶陣列另計"),
        ("tsup_sel Array[Array[Int32]]", "vsz 條、總 nnz 數據依賴"),
        ("bsr row_ptr/col_idx", "Int32；row_ptr=(n/bs+1)、col_idx=nnz_blocks"),
        ("Array header", "每陣列 ~48 B × 數組個數，未計"),
        ("BpeModel merges", "16,097 條 piece 字串 + Int32 頻次"),
    ],
    "brain2": [
        ("tokens Int32[n_tokens cap]", "2,000,000 × 4 B = 7.63 MiB（n_tokens 上限）"),
        ("ctx_idx HashMap", "csz=512 鍵，桶陣列另計"),
        ("tsup_sel Array[Array[Int32]]", "vsz 條、總 nnz 數據依賴"),
        ("bsr row_ptr/col_idx", "Int32；同 16k"),
        ("Array header", "每陣列 ~48 B × 數組個數，未計"),
        ("BpeModel merges", "32,481 條 piece 字串 + Int32 頻次"),
    ],
}


def run_a():
    print("=" * 78)
    print("帳 (a)  現行 lm5_pretrain 明確程式點 Double 數組下界（MiB）")
    print("        dense Double 下界；共享引用已去重；bsr vals 為 dense 上界")
    print("=" * 78)
    for tag in ("16k", "brain2"):
        c = CFG[tag]
        A = dcount(c["vsz"], c["csz"], tt=ARENA)
        print("\n### 配置 %s：vsz=%d, n_merges=%d, csz=%d" %
              (tag, c["vsz"], c["n_merges"], c["csz"]))
        hdr = "%-12s" % "程式點" + "".join("%12s" % p[0] for p in POINTS)
        print(hdr)
        # 每個程式點的總和
        sums = []
        for pname, names in POINTS:
            s = sum(A[n] for n in names)
            sums.append(s)
        print("%-12s" % "Double MiB" +
              "".join("%12.2f" % (s / MB) for s in sums))
        peak = max(sums)
        pk = POINTS[sums.index(peak)][0]
        print("%-12s  峰值 = %.2f MiB @ %s（dense 下界 + bsr 上界）" %
              ("", peak / MB, pk))
        # dc/dct 同時存活變體（RC 未提前釋放 dc 時）
        d_only = (A["dec_pref"] + A["dec_likes_temp"] + A["dec_stdyn_dense"]
                  + A["dec_stdyn_bsr_ub"] + A["dec_ssm_state"] + A["dec_misc"])
        print("%-12s  （若 dc/dct 同時存活：再加一個 Decoder %.2f MiB"
              " → %.2f MiB）" % ("", d_only / MB, (peak + d_only) / MB))
        # 明細：峰值點
        pnames = dict(POINTS)[pk]
        print("  明細 @ %s：" % pk)
        rows = sorted(((A[n], n) for n in pnames), reverse=True)
        for sz, n in rows:
            note = ""
            if n.endswith("_ub"):
                note = "  <- dense 上界（數據依賴）"
            if n == "arena_pool":
                note = "  <- emb.tab 視圖所在池（內含 vsz*d，不另計）"
            print("    %-24s %12.2f MiB%s" % (n, sz / MB, note))
        # Brain-2 arena 稽核
        need = c["vsz"] * D
        if need > ARENA:
            print("  !! arena 稽核：embed 需 vsz*d = %d Double > 池 %d"
                  "（差 %d）→ arena_alloc abort" % (need, ARENA, need - ARENA))
        else:
            print("  ok arena 稽核：vsz*d = %d <= 池 %d（餘 %d Double）"
                  % (need, ARENA, ARENA - need))
        print("  另列（不計入）：")
        for k, v in EXTRA[tag]:
            print("    - %-30s %s" % (k, v))


# =====================================================================
# 帳 (b)：Brain-1 可微主幹 nnz 形狀表
# =====================================================================

def run_b():
    print("\n" + "=" * 78)
    print("帳 (b)  Brain-1 可微主幹 nnz 形狀表（非零可學權重口徑）")
    print("=" * 78)
    # 超參
    Lb = 8            # 同構塊數
    d_model = 128
    h_state = 256     # SSM 狀態
    kx = 16           # W_x 每列非零（H×D）
    ky = 32           # W_y 每列非零（D×H）
    bs = 4            # M 的 BSR 塊邊長
    Nb = 1216         # M 保留塊數（(H/bs)^2 = 4096；1,248 修正後超上限 3,600 → 取最接近 16 倍數解）
    dff = 816         # SwiGLU 中間維
    V_out = 16384     # 256 byte + 16097 merges + 31 special
    leaf = 288        # 256 + 31 + 1 unk
    win = 128
    heads = 2
    d_head = 64

    # 口徑修正（2026-12-22）：舊版 E_emb = leaf*d + 3*d（把有序融合 A/B 錯當
    # 3 個 d 維向量），漏計 3,840；設計表為 A,B 各每列 16 非零（2*d*16）
    # ＋ γ_emb（d），故 E_emb = leaf*d + 2*d*16 + d = 41,088。
    E_emb = leaf * d_model + 2 * (d_model * 16) + d_model  # leaf + A,B(16/列) + γ_emb
    H_head = d_model + d_model * d_model + V_out  # gamma_out + W_q + b_vocab

    att = d_model + 4 * d_model * d_model         # gamma_a + W_QKVO
    ssm = (d_model + h_state + h_state + h_state
           + h_state * kx + d_model * ky + bs * bs * Nb)
    mlp = 3 * d_model * dff + 2 * dff + d_model + d_model  # Wg,W1,W2,bg,b1,b2,gamma_f
    # 386*dff + 256 與上式等價（384*dff + 2*dff + 256）
    assert mlp == 386 * dff + 256, (mlp, 386 * dff + 256)
    blk = att + ssm + mlp
    total = Lb * blk + E_emb + H_head

    rows = [
        ("leaf 表", "%d x %d" % (leaf, d_model), leaf * d_model),
        ("有序融合 A, B（各 16/列）+ γ_emb",
         "2x(%dx16) + %d" % (d_model, d_model), 2 * d_model * 16 + d_model),
        ("（E_emb 小計）", "", E_emb),
        ("gamma_out", "%d" % d_model, d_model),
        ("W_q（tied 讀出 query）", "%d x %d" % (d_model, d_model),
         d_model * d_model),
        ("b_vocab", "%d" % V_out, V_out),
        ("（H_head 小計）", "", H_head),
        ("gamma_a + W_QKVO", "%d + 4x(%dx%d)" % (d_model, d_model, d_model),
         att),
        ("gamma_s + b_in + a_log + w_surp", "%d + 3x%d" % (d_model, h_state),
         d_model + 3 * h_state),
        ("W_x（每列 %d 非零）" % kx, "%dx%d" % (h_state, d_model),
         h_state * kx),
        ("M BSR vals（bs=%d, %d 塊）" % (bs, Nb), "%dx%d" % (h_state, h_state),
         bs * bs * Nb),
        ("W_y（每列 %d 非零）" % ky, "%dx%d" % (d_model, h_state),
         d_model * ky),
        ("（ssm 小計）", "", ssm),
        ("SwiGLU Wg,W1,W2,bg,b1,b2,gamma_f",
         "3x(%dx%d) + 2x%d + 2x%d" % (d_model, dff, dff, d_model),
         mlp),
        ("（mlp 小計）", "", mlp),
        ("每塊小計", "", blk),
        ("x %d 塊" % Lb, "", Lb * blk),
        ("總計 nnz", "", total),
    ]
    for name, shape, v in rows:
        mark = ""
        if name in ("（E_emb 小計）", "（H_head 小計）", "（ssm 小計）",
                    "（mlp 小計）", "每塊小計", "總計 nnz"):
            mark = " *"
        print("  %-40s %-28s %10d%s" % (name, shape, v, mark))
    print()
    print("  校驗：nnz = %d  <=  3,350,000 ? %s（餘 %d）"
          % (total, total <= 3350000, 3350000 - total))
    print("  口徑修正記錄：舊報 3,349,760 漏計 E_emb 的 A/B 融合 3,840，"
          "實和 3,353,600 超上限 3,600；")
    print("    Nb 1,248→1,216（16 倍數最接近解）後 = %d ≤ 3,350,000。" % total)
    print("  無可學稠密 V×d：V_out*d = %d 未計入（E_cache 為派生快取）"
          % (V_out * d_model))
    print("  無可學稠密 hsz×V：H_head=%d 只含 %d(d)+%d(W_q)+%d(b_vocab)"
          % (H_head, d_model, d_model * d_model, V_out))
    print("  W_x/W_y/M 皆稀疏：vals = %d + %d + %d = %d"
          % (h_state * kx, d_model * ky, bs * bs * Nb,
             h_state * kx + d_model * ky + bs * bs * Nb))
    assert total <= 3350000
    assert total == Lb * blk + E_emb + H_head
    return total


# =====================================================================
# 帳 (c)：推理 RAM 與訓練 RAM 雙帳（Brain-1）
# =====================================================================

def run_c(nnz):
    print("\n" + "=" * 78)
    print("帳 (c)  Brain-1 推理 RAM 與訓練 RAM 雙帳")
    print("=" * 78)
    Lb = 8
    d_model = 128
    h_state = 256
    win = 128
    heads = 2
    d_head = 64
    V_log = 16385          # logits/E_cache 用 vsz=16385（含 <unk> 列）
    V_out = 16384
    leaf = 288
    dff = 816
    K_heap = 256           # O(V log K) top-K heap
    B = 8                  # 訓練批次（設計初值）
    Tw = 128               # 訓練窗寬（設計初值）

    def mib(n):
        return n / MB

    print("\n--- 共同：可學權重 ---")
    w_bytes = nnz * 8
    print("  可學權重 nnz=%d Double = %.2f MiB（f64；f32 則 %.2f MiB）"
          % (nnz, mib(w_bytes), mib(nnz * 4)))

    print("\n--- 推理帳（常駐） ---")
    e_cache = V_log * d_model
    logits = V_log
    kv = Lb * win * 2 * heads * d_head
    ssm_state = Lb * h_state
    heap = K_heap
    slice_buf = heads * K_heap + K_heap   # slice 行分數 + heap 索引
    infer_rows = [
        ("可學權重（f64）", nnz),
        ("派生快取 E_cache（vsz=%d x %d）" % (V_log, d_model), e_cache),
        ("logits 緩衝（vsz=%d）" % V_log, logits),
        ("window KV（L=%d, win=%d, %dx%d）" % (Lb, win, heads, d_head), kv),
        ("SSM 狀態（L=%d x %d）" % (Lb, h_state), ssm_state),
        ("top-K heap + slice 緩衝（K=%d）" % K_heap, heap + slice_buf),
    ]
    tot_i = 0
    for n, v in infer_rows:
        tot_i += v
        print("  %-44s %10d Double = %8.2f MiB" % (n, v, mib(v * 8)))
    print("  %-44s %10s       = %8.2f MiB" % ("推理合計（f64）", "", mib(tot_i * 8)))
    print("  凍結表（另列，非 Double 主帳）：BPE merges %d 條(Int32)、"
          "special %d、ZDD 表、grammar 13 態 mask(Int32)" % (16097, 31))

    print("\n--- 訓練帳（增量於推理常駐之上） ---")
    grad = nnz
    adam_mv = 2 * nnz
    # 批次激活（粗估）：每 token 每塊存輸入到各子層（3 份 d）+ SSM 態 + FFN 中間
    act_per_tok = Lb * (3 * d_model + h_state + 2 * dff)
    batch_act = B * Tw * act_per_tok
    # 暫時計數：可微 CE 不建 cnt1/cnt2（lm5 非梯度路徑才有）
    cnt_tmp = HSZ * CFG["16k"]["vsz"]   # 參考：lm5 路徑 cnt（hsz*vsz）
    train_rows = [
        ("可學權重（f64）", nnz),
        ("梯度 grad", grad),
        ("Adam m,v（2 x nnz）", adam_mv),
        ("派生快取 E_cache（更新後刷新）", e_cache),
        ("批次激活（B=%d, Tw=%d, 粗估）" % (B, Tw), batch_act),
        ("（參考）lm5 路徑 cnt1/cnt2 各 hsz*vsz——可微路徑不建", 2 * cnt_tmp),
    ]
    tot_t = 0
    for n, v in train_rows:
        tot_t += v
        print("  %-52s %10d Double = %8.2f MiB" % (n, v, mib(v * 8)))
    print("  %-52s %10s       = %8.2f MiB" % ("訓練合計（f64，含參考項）",
                                             "", mib(tot_t * 8)))
    print("  Adam m,v = 2*nnz Double = %d B = %.2f MiB"
          % (adam_mv * 8, mib(adam_mv * 8)))
    print("  （任務口徑 2*nnz*8 B；nnz=3,350,000 上限時 = %.2f MiB）"
          % mib(2 * 3350000 * 8))
    print("  tokens（Int32，另列）：T_train=14,273,348 -> 54.44 MiB")
    print("  暫時計數/batch 暫存與常駐權重分列，不混入 nnz 口徑")


def main():
    run_a()
    nnz = run_b()
    run_c(nnz)
    print("\n[ok] 三帳完成")


if __name__ == "__main__":
    main()
