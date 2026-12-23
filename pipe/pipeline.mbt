///|
/// 五範疇雙向管線。
///
/// `Route` 是路徑的描述值：`Route([Ops]) + Route([Markov])` 只串接停靠站；
/// `run(env)` 才逐站把載荷轉成該範疇的原生表示再放回（零拷貝）。
/// 「推／拉／往返／環流」都是同一件事的不同路徑，因此只有這一個型別。

///|
/// 途經的範疇序列；空路徑為單位元。
#derive(Eq, Debug)
pub struct Route {
  stops : Array[@markov.Cat]
}

///|
pub fn Route::Route(stops : Array[@markov.Cat]) -> Route {
  { stops: stops.copy(), }
}

///|
/// 全環流：依名錄順序穿過五範疇一週。
pub fn Route::full() -> Route {
  Route(@markov.Cat::all())
}

///|
/// 路徑串接。
pub impl Add for Route with fn add(a, b) {
  { stops: [..a.stops, ..b.stops], }
}

///|
/// 執行：依序重鑄。
pub fn Route::run(self : Route, env : @markov.Envelope) -> @markov.Envelope {
  self.stops.fold(init=env, recast)
}

///|
/// 單站重鑄：glue 入該範疇的原生表示，再 release 出來，端口改掛該範疇。
fn recast(env : @markov.Envelope, to : @markov.Cat) -> @markov.Envelope {
  match to {
    Markov => @markov.iface_release(@markov.iface_glue(env))
    Optics => @optics.iface_release(@optics.iface_glue(env))
    Fep => @fep.iface_release(@fep.iface_glue(env))
    Sheaf => {
      let (sec, mask) = @sheaf.iface_glue(env)
      @sheaf.iface_release(sec, mask)
    }
    Ops => @ops.iface_release(@ops.iface_glue(env))
  }
}
