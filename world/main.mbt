///|
/// 主迴圈：模型世界 × 四個機制（在動態任務上運行並記錄）。
/// 逐 tick：
///  1) Arena θ 緩衝（跨 tick 持久）→ pipe 反向路徑（optics→ops→sheaf→markov）
///     零拷貝核驗 → tangent 連鎖微商 → Fisher → @fep.solve_linear →
///     zc_linc_into 原地更新 θ（θ ← θ − η·F⁻¹∇VFE）。
///  2) sheaf 障礙（@sheaf.ipfp 黏合殘差）持續 > τ → 呼叫 twin（@markov.twin_joint /
///     cf_query 反事實 ACE）+ 全域似然歸因 → 接受則 @markov.reblanket 重劃馬可夫毯。
///  3) 變數膨脹（t=300，n=4→8）→ @ops.e_coarsen 有界損失商圖壓縮 + @sheaf.e_jtree
///     團樹（running intersection / 消去=邊緣化審計）。
///  4) 既有策略列無法壓低 EFE → @ops.e_colgen / cg_solve 對偶定價生成新極射線列。

///|
fn has_mask(arr : Array[Int32], m : Int32) -> Bool {
  let mut f = false
  for x in arr {
    if x == m {
      f = true
    }
  }
  f
}

///|
fn popcount_small(m : Int32) -> Int32 {
  let mut c = 0
  for b in 0..<16 {
    c = c + ((m >> b) & 1)
  }
  c
}

///|
fn r6(x : Double) -> Double {
  @math.floor(x * 1000000.0 + 0.5) / 1000000.0
}

///|
fn main {
  let seed = 42
  let (samp, _reg) = gen_world(seed)
  // ── Arena：跨 tick 持久化的連續參數緩衝 θ（1×17 視圖）
  let arena = @markov.arena_new(DIM)
  let theta = @markov.arena_alloc(arena, 1, DIM)
  let arena_ok = physical_equal(theta.buf, arena.pool) &&
    @markov.arena_used(arena) == DIM
  let esrc = Array::make(KMAX, -1)
  let emode = Array::make(KMAX, 0)
  let mut online = 4
  let ring = Array::makei(WIN_TICKS, fn(_) { Array::make(256, 0.0) })
  let mut streak = 0
  let mut cooldown = 0
  let mut active_cols : Array[Int32] = [15]
  // 世界 DAG（節點 0=R，節點 k+1=S_k）＋結構邊清單（供 reblanket）
  let mut dag_edges : Array[(Int32, Int32)] = [
    (0, 1),
    (0, 2),
    (0, 3),
    (0, 4),
    (0, 5),
    (0, 6),
    (0, 7),
    (0, 8),
  ]
  // 統計
  let mut n_accept = 0
  let mut n_abstain = 0
  let mut n_colgen_ticks = 0
  let mut n_colgen_cols = 0
  let mut n_pipe_ok = 0
  let mut n_ticks_logged = 0
  println(
    "@@HEADER arena_ok=\{arena_ok} theta_off=\{theta.off} pool_len=\{arena.pool.length()} edsl=\{@markov.edsl_export()}",
  )
  for t in 0..<T_TICKS {
    if t == T_GROW {
      online = 8
      for w in 0..<WIN_TICKS {
        ring[w] = Array::make(256, 0.0)
      }
      streak = 0
      active_cols = [255]
    }
    let n = online
    // ── 感測器入流：tick t 的 pattern 直方圖
    let c = Array::make(256, 0.0)
    for s in 0..<B_SAMPLES {
      let base = (t * B_SAMPLES + s) * 8
      let mut p = 0
      for k in 0..<n {
        if samp[base + k] == 1 {
          p = p | (1 << k)
        }
      }
      c[p] = c[p] + 1.0
    }
    ring[t % WIN_TICKS] = c
    // ── 聚合窗口（滑動 6 ticks），mask 到 n 位元
    let size = 1 << n
    let mask_n = size - 1
    let cnt = Array::make(size, 0.0)
    for w in 0..<WIN_TICKS {
      for p in 0..<256 {
        if ring[w][p] > 0.0 {
          cnt[p & mask_n] = cnt[p & mask_n] + ring[w][p]
        }
      }
    }
    let mut n_total = 0.0
    for y in 0..<size {
      n_total = n_total + cnt[y]
    }
    // ── ① pipe 反向路徑（θ 封套：optics→ops→sheaf→markov，零拷貝）
    let env0 = @markov.iface_release(theta)
    let e1 = @pipe.pull(env0, "optics@cat2")
    let e2 = @pipe.pull(e1, "ops@cat5")
    let e3 = @pipe.pull(e2, "sheaf@cat4")
    let e4 = @pipe.pull(e3, "markov@cat1")
    let back = @markov.iface_glue(e4)
    let pipe_ok = physical_equal(back.buf, arena.pool) && back.off == theta.off
    if pipe_ok {
      n_pipe_ok = n_pipe_ok + 1
    }
    // ── ① θ 讀取、tangent、Fisher、自然梯度
    let th = theta_read(theta)
    let (gtab, py, _post1, _l0, _l1) = tangent_table(th, esrc, emode, n)
    let (d, vfe) = natural_grad_step(gtab, py, cnt, n_total)
    // step = −η·d，並封頂 max|step| ≤ 0.5
    let step = Array::make(DIM, 0.0)
    let mut smax = 0.0
    for i in 0..<DIM {
      step[i] = -ETA * d[i]
      if step[i].abs() > smax {
        smax = step[i].abs()
      }
    }
    if smax > 0.5 {
      let sc = 0.5 / smax
      for i in 0..<DIM {
        step[i] = step[i] * sc
      }
    }
    let mut ng_norm = 0.0
    for i in 0..<DIM {
      if step[i].abs() > ng_norm {
        ng_norm = step[i].abs()
      }
    }
    // 原地更新：θ ← θ − η·d（zc_linc_into，共享 Arena 池）
    let stepk = @markov.mk_flat(1, DIM, step)
    let upd = @markov.zc_linc_into(arena.pool, 1.0, theta, 1.0, stepk)
    let _ = upd
    // clip θ ∈ [−9, 9]
    for i in 0..<DIM {
      let v = arena.pool[theta.off + i]
      if v > 9.0 {
        arena.pool[theta.off + i] = 9.0
      } else if v < -9.0 {
        arena.pool[theta.off + i] = -9.0
      }
    }
    // ── ② sheaf 障礙 → twin 歸因 → reblanket
    let mut rs = 0.0
    if t >= WARM {
      rs = sheaf_residual(py, cnt, n_total, n)
    }
    let mut gate = 0
    let mut margin_l = 0.0
    let mut ace_l = 0.0
    let mut did = 0
    if t >= WARM {
      if rs > TAU_SHEAF {
        streak = streak + 1
      } else {
        streak = 0
      }
    }
    if t >= WARM && streak >= C_PERSIST && cooldown == 0 && ng_norm < NG_SETTLE {
      gate = 1
      let (margin, ii, jj, mode) = attribution(th, esrc, emode, cnt, n, py)
      cooldown = COOLDOWN
      margin_l = margin
      if mode == 0 {
        if margin > TAU_ATTR_REM {
          // 移除結構邊（故障結束）
          esrc[jj] = -1
          emode[jj] = 0
          did = 2
          n_accept = n_accept + 1
          // 更新 DAG 邊清單 ＋ reblanket（刪邊）
          let u = ii + 1
          let w = jj + 1
          let ne : Array[(Int32, Int32)] = []
          for e in dag_edges {
            if !(e.0 == u && e.1 == w) {
              ne.push(e)
            }
          }
          dag_edges = ne
          let dag_pre = @markov.mk_dag(9, dag_edges)
          let mb = @markov.reblanket(dag_pre, false, u, w, w)
          println(
            "@@EVENT t=\{t} kind=remove src=\{ii} vic=\{jj} mode=0 margin=\{r6(margin)} ace=0 mb=\{mb} rs=\{r6(rs)} n=\{n}",
          )
        } else {
          did = 0
          n_abstain = n_abstain + 1
          println(
            "@@EVENT t=\{t} kind=abstain-remove src=\{ii} vic=\{jj} mode=0 margin=\{r6(margin)} ace=0 mb=-1 rs=\{r6(rs)} n=\{n}",
          )
        }
      } else {
        // 取 (ii,jj) 的經驗模態 (uo,vo) 作事實證據，算反事實 ACE
        let ptab = Array::make(4, 0.0)
        for y in 0..<size {
          let idx = ((y >> ii) & 1) + 2 * ((y >> jj) & 1)
          ptab[idx] = ptab[idx] + cnt[y] / n_total
        }
        let mut best_i = 0
        let mut bestv = -1.0
        for k in 0..<4 {
          if ptab[k] > bestv {
            bestv = ptab[k]
            best_i = k
          }
        }
        let uo = best_i % 2
        let vo = best_i / 2
        let ace = twin_ace(th, ii, jj, mode, uo, vo)
        ace_l = ace
        if margin > TAU_ATTR_ADD && ace.abs() > TAU_ACE {
          // 覆蓋前先移除 jj 的舊入邊（保持 DAG 無環）
          let old_src = esrc[jj]
          if old_src >= 0 && old_src < n {
            let ne0 : Array[(Int32, Int32)] = []
            for e in dag_edges {
              if !(e.1 == jj + 1) {
                ne0.push(e)
              }
            }
            dag_edges = ne0
          }
          esrc[jj] = ii
          emode[jj] = mode
          did = 1
          n_accept = n_accept + 1
          // reblanket（增邊）：對「增邊前」的 DAG 呼叫，內部加邊後重算受害者毯
          let u = ii + 1
          let w = jj + 1
          let dag_pre = @markov.mk_dag(9, dag_edges)
          let mb = @markov.reblanket(dag_pre, true, u, w, w)
          let mut dup = false
          for e in dag_edges {
            if e.0 == u && e.1 == w {
              dup = true
            }
          }
          if !dup {
            dag_edges.push((u, w))
          }
          let dag_now = @markov.mk_dag(9, dag_edges)
          // 毯封閉：w ⊥ 其餘非 MB 節點 | MB(w)
          let mut sep_ok = true
          for k in 1..<=8 {
            if k != w && ((mb >> k) & 1) == 0 {
              if !@markov.d_separate(dag_now, w, k, mb) {
                sep_ok = false
              }
            }
          }
          println(
            "@@EVENT t=\{t} kind=add src=\{ii} vic=\{jj} mode=\{mode} margin=\{r6(margin)} ace=\{r6(ace)} mb=\{mb} sep=\{sep_ok} rs=\{r6(rs)} n=\{n}",
          )
        } else {
          did = 0
          n_abstain = n_abstain + 1
          println(
            "@@EVENT t=\{t} kind=abstain-add src=\{ii} vic=\{jj} mode=\{mode} margin=\{r6(margin)} ace=\{r6(ace)} mb=-1 rs=\{r6(rs)} n=\{n}",
          )
        }
      }
    }
    if cooldown > 0 {
      cooldown = cooldown - 1
    }
    // ── ④ EFE / 列生成（對偶定價）
    let mut efe0 = 0.0
    let mut efe1 = 0.0
    let mut nadd = 0
    let mut minrc = 0.0
    let mut y1 = 0.0
    let mut ncol = 0
    if t >= WARM {
      let (umasks, ugs) = efe_universe(th, esrc, emode, cnt, n)
      // act = active_cols ∩ universe（維持成本 ≤ KCOSTMAX），並確保 keep-all 在列
      let act : Array[Int32] = []
      for m in active_cols {
        if has_mask(umasks, m) && !has_mask(act, m) {
          act.push(m)
        }
      }
      let full = size - 1
      if !has_mask(act, full) {
        act.push(full)
      }
      let (obj0, yy0, yy1, _opt0, _gap0) = solve_rmp(act, ugs, umasks, n)
      efe0 = obj0
      let mut y0c = yy0
      let mut y1c = yy1
      let mut objc = obj0
      for _it in 0..<6 {
        let mut best_rc = 0.0
        let mut bsk = -1
        for u in 0..<umasks.length() {
          let mk = umasks[u]
          if !has_mask(act, mk) {
            let cost = (n - popcount_small(mk)).to_double()
            let rc = ugs[u] - (y0c + y1c * cost)
            if rc < best_rc - 1.0e-12 {
              best_rc = rc
              bsk = mk
            }
          }
        }
        if best_rc < minrc {
          minrc = best_rc
        }
        if bsk < 0 || best_rc >= -EPS_COLGEN {
          break
        }
        act.push(bsk)
        active_cols.push(bsk)
        nadd = nadd + 1
        let (o2, y0b, y1b, _optb, _gapb) = solve_rmp(act, ugs, umasks, n)
        objc = o2
        y0c = y0b
        y1c = y1b
      }
      efe1 = objc
      y1 = y1c
      ncol = act.length()
      if nadd > 0 {
        n_colgen_ticks = n_colgen_ticks + 1
        n_colgen_cols = n_colgen_cols + nadd
      }
    }
    // ── 逐 tick 記錄
    n_ticks_logged = n_ticks_logged + 1
    println(
      "@@TICK t=\{t} n=\{n} vfe=\{r6(vfe)} ng=\{r6(ng_norm)} rs=\{r6(rs)} streak=\{streak} gate=\{gate} margin=\{r6(margin_l)} ace=\{r6(ace_l)} did=\{did} pipe=\{if pipe_ok { 1 } else { 0 }} efe0=\{r6(efe0)} efe1=\{r6(efe1)} nadd=\{nadd} minrc=\{r6(minrc)} y1=\{r6(y1)} ncol=\{ncol} esrc=\{esrc[0]},\{esrc[2]},\{esrc[3]},\{esrc[6]} emode=\{emode[0]},\{emode[2]},\{emode[3]},\{emode[6]} th0=\{r6(th[0])}",
    )
    // ── θ 向量快照（每 10 ticks，供與 Python 原型比對）
    if t % 10 == 0 {
      println(
        "@@TH t=\{t} v=\{th[0]},\{th[1]},\{th[2]},\{th[3]},\{th[4]},\{th[5]},\{th[6]},\{th[7]},\{th[8]},\{th[9]},\{th[10]},\{th[11]},\{th[12]},\{th[13]},\{th[14]},\{th[15]},\{th[16]}",
      )
    }
    // ── ③ 審計（每 10 ticks）：粗粒化 / 團樹 / 馬可夫毯
    if t >= WARM && t % 10 == 0 {
      let (kchain, post1b) = micro_chain(th, esrc, emode, n)
      let (r2, r4, r8, l1ok) = coarsen_audit(kchain, post1b)
      let (rj, re, ncl) = jtree_audit(cnt, n_total, n, 0.02)
      let (b0, b1, b2, sep) = blanket_audit()
      println(
        "@@AUDIT t=\{t} n=\{n} r2=\{r6(r2)} r4=\{r6(r4)} r8=\{r6(r8)} l1ok=\{if l1ok { 1 } else { 0 }} jtree=\{r6(rj)} elim=\{r6(re)} ncl=\{ncl} b0=\{b0} b1=\{b1} b2=\{b2} sep=\{if sep { 1 } else { 0 }}",
      )
    }
  }
  // ── 自我測試見證（一次性）：@markov.certify_inconsistent 硬矛盾證書
  let mu_ab = @markov.mk_kernel(1, 4, fn(_, c) {
    if c == 0 || c == 3 {
      0.5
    } else {
      0.0
    }
  })
  let mu_ac = @markov.mk_kernel(1, 4, fn(_, c) {
    if c == 0 || c == 3 {
      0.5
    } else {
      0.0
    }
  })
  let mu_bc = @markov.mk_kernel(1, 4, fn(_, c) {
    // B=g(A)、C=h(A) 但 (g,h) 的聯合與 μ_BC 支援不交（矛盾）
    if c == 1 || c == 2 {
      0.5
    } else {
      0.0
    }
  })
  let cert = @markov.certify_inconsistent(
    mu_ab, 0b011, mu_ac, 0b101, mu_bc, 0b110,
  )
  println("@@SELFTEST cert_inconsistent=\{cert}")
  println(
    "@@SUMMARY ticks=\{n_ticks_logged} accept=\{n_accept} abstain=\{n_abstain} colgen_ticks=\{n_colgen_ticks} colgen_cols=\{n_colgen_cols} pipe_ok=\{n_pipe_ok}",
  )
}
