///|
/// ---------------- 五範疇雙向管線（pipe） ----------------
/// 內部流通：載荷依接口 glue/release 重鑄表示，環流五範疇；
/// 外部交流：external_in / external_out 出入港；
/// 握手：mesh_handshake 全網核驗。

///|
/// 五接口名錄。
pub fn roster() -> Array[String] {
  ["markov@cat1", "optics@cat2", "fep@cat3", "sheaf@cat4", "ops@cat5"]
}

///|
/// 依目標接口重鑄載荷（正向：glue 入 → release 出，tag 改掛目標）。
fn recast(env : @markov.Envelope, target : String) -> @markov.Envelope {
  if target == "markov@cat1" {
    let k = @markov.iface_glue(env)
    @markov.iface_release(k)
  } else if target == "optics@cat2" {
    let o = @optics.iface_glue(env)
    @optics.iface_release(o)
  } else if target == "fep@cat3" {
    let v = @fep.iface_glue(env)
    @fep.iface_release(v)
  } else if target == "sheaf@cat4" {
    let sec = @sheaf.iface_glue(env)
    @sheaf.iface_release(sec.0, sec.1)
  } else if target == "ops@cat5" {
    let t = @ops.iface_glue(env)
    @ops.iface_release(t)
  } else {
    abort("pipe: unknown interface \{target}")
  }
}

///|
/// 正向管線：外部/源載荷推入目標接口（經其原生表示往返）。
pub fn push(env : @markov.Envelope, target : String) -> @markov.Envelope {
  if target != "external" && !@markov.iface_handshake(target) {
    abort("pipe.push: handshake refused by markov roster")
  }
  recast(env, target)
}

///|
/// 逆向管線：把現持載荷拉回源接口（源表示重鑄，與 push 構成雙向）。
pub fn pull(env : @markov.Envelope, source : String) -> @markov.Envelope {
  if source != "external" && !@markov.iface_handshake(source) {
    abort("pipe.pull: handshake refused by markov roster")
  }
  recast(env, source)
}

///|
/// 內部環流：依序穿過 hops 各接口（每跳表示重鑄，流通內部分子）。
pub fn circulate(
  env : @markov.Envelope,
  hops : Array[String],
) -> @markov.Envelope {
  let mut cur = env
  for h in hops {
    cur = recast(cur, h)
  }
  cur
}

///|
/// 內部全環流：markov → optics → fep → sheaf → ops 一週。
pub fn circulate_full(env : @markov.Envelope) -> @markov.Envelope {
  circulate(env, roster())
}

///|
/// 往返管線：env --b--> --a--> 回 a 表示（雙向一完整來回）。
pub fn roundtrip(
  env : @markov.Envelope,
  a : String,
  b : String,
) -> @markov.Envelope {
  recast(recast(env, b), a)
}

///|
/// 外部交流（入港）：驗證端口握手後，外部載荷入管線。
pub fn external_in(
  port : String,
  values : Array[Double],
  marks : Array[Int32],
) -> @markov.Envelope {
  if port != "external" && !@markov.iface_handshake(port) {
    abort("external_in: handshake refused")
  }
  @markov.Envelope::{ tag: "external", values, marks, off: 0, }
}

///|
/// 外部交流（出港）：驗證持有接口後，把值交還外部。
pub fn external_out(env : @markov.Envelope) -> (Array[Double], Array[Int32]) {
  if env.tag != "external" && !@markov.iface_handshake(env.tag) {
    abort("external_out: unknown holder \{env.tag}")
  }
  (env.values, env.marks)
}

///|
/// 握手全網：五接口 × 六端口兩兩核驗。
pub fn mesh_handshake() -> Bool {
  let peers = [
    "markov@cat1", "optics@cat2", "fep@cat3", "sheaf@cat4", "ops@cat5", "external",
  ]
  let mut ok = true
  for p in peers {
    if !@markov.iface_handshake(p) {
      ok = false
    }
    if !@optics.iface_handshake(p) {
      ok = false
    }
    if !@fep.iface_handshake(p) {
      ok = false
    }
    if !@sheaf.iface_handshake(p) {
      ok = false
    }
    if !@ops.iface_handshake(p) {
      ok = false
    }
  }
  ok
}
