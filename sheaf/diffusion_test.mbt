// 精度加權層擴散：隱式步恆等式、極限、高斯融合、障礙憑證

///|
fn one() -> @markov.Kernel {
  @markov.idn(1)
}

///|
/// 純量常值層的連結：x_u − x_v = want。
fn differ(u : Int32, v : Int32, want~ : Double, prec~ : Double) -> @sheaf.Link {
  @sheaf.Link(u, one(), v, one(), prec=[prec], want=[want])
}

///|
fn rotation(angle : Double) -> @markov.Kernel {
  let (c, s) = (@math.cos(angle), @math.sin(angle))
  @markov.Kernel::flat(rows=2, cols=2, [c, -s, s, c])
}

///|
fn norm(x : Array[Double]) -> Double {
  x.fold(init=0.0, (s, a) => s + a * a).sqrt()
}

///|
/// 12 頂點、莖維數 1..3、30 條隨機連結、精度跨 6 個數量級。
fn tangled() -> (@sheaf.GraphSheaf, Array[Double]) {
  let draw = @markov.random_kernel(40, 24, 4242)
  let dims = Array::makei(12, v => 1 + v % 3)
  let map = (row : Int32, rows : Int32, cols : Int32) => {
    @markov.Kernel(rows~, cols~, (i, j) => {
      (@markov.at(draw, row, i * cols + j) * 24.0 - 1.0) * 2.0
    })
  }
  let links = Array::makei(30, k => {
    let (u, v) = (k % 12, (k * 7 + 3 + k / 12) % 12)
    let v = if v == u { (v + 1) % 12 } else { v }
    let e = 1 + k % 2
    @sheaf.Link(
      u,
      map(k, e, dims[u]),
      v,
      map(k + 5, e, dims[v]),
      prec=Array::makei(e, i => @math.pow(10.0, ((k + i) % 7 - 3).to_double())),
      want=Array::makei(e, i => @markov.at(draw, k, 20 + i) * 10.0),
    )
  })
  let x = Array::makei(24, i => (i * 5 % 7).to_double() - 3.0)
  (@sheaf.GraphSheaf(dims, links), x)
}

///|
test "T4-dif-1 能量收支恆等式：步長跨 12 個數量級皆成立" {
  let (g, x) = tangled()
  let before = g.energy(x)
  for h in [1.0e-6, 1.0e-3, 1.0, 1.0e3, 1.0e6] {
    assert_true(
      g.dissipation_residual(x, h) <= 1.0e-9 * before,
      msg="h=\{h} 殘差 \{g.dissipation_residual(x, h)} / \{before}",
    )
    assert_true(g.energy(g.step(x, h)) < before, msg="h=\{h}")
  }
}

///|
test "T4-dif-1 解析解：路徑上的第 k 模態每步縮小為 1/(1+hλ_k)" {
  let n = 40
  let g = @sheaf.GraphSheaf(
    Array::make(n, 1),
    Array::makei(n - 1, v => differ(v, v + 1, want=0.0, prec=2.5)),
  )
  for k in [1, 7, 39] {
    let angle = k.to_double() * @math.PI / n.to_double()
    let rate = 2.5 * (2.0 - 2.0 * @math.cos(angle))
    let x = Array::makei(n, i => @math.cos(angle * (i.to_double() + 0.5)))
    // 顯式步在 h·λ > 2 時發散；此處 h = 10
    let y = g.step(x, 10.0)
    for i in 0..<n {
      close4(y[i], x[i] / (1.0 + 10.0 * rate), 1.0e-12)
    }
  }
}

///|
test "T4-dif-2 極限 = 最近的極小點；連續隱式步收斂到同一點" {
  // 常值層：整體截面守恆，極限為平均
  let n = 30
  let g = @sheaf.GraphSheaf(
    Array::make(n, 1),
    Array::makei(n - 1, v => {
      differ(v, v + 1, want=0.0, prec=if v % 2 == 0 { 0.01 } else { 50.0 })
    }),
  )
  let x = Array::makei(n, i => (i * i % 11).to_double())
  let mean = x.fold(init=0.0, (s, a) => s + a) / n.to_double()
  for a in g.settle(x) {
    close4(a, mean, 1.0e-10)
  }
  let mut y = x
  for _ in 0..<6 {
    y = g.step(y, 1.0e6)
  }
  for a in y {
    close4(a, mean, 1.0e-9)
  }
}

///|
test "T4-dif-2 隨機層：極限處梯度為零，任何擾動都不更優" {
  let (g, x) = tangled()
  let y = g.settle(x)
  assert_true(norm(g.gradient(y)) <= 1.0e-10 * norm(g.gradient(x)))
  let least = g.energy(y)
  for i in 0..<y.length() {
    for d in [-1.0e-2, 1.0e-2] {
      assert_true(
        g.energy(y.mapi((j, a) => if i == j { a + d } else { a })) > least,
      )
    }
  }
  // 極小點與初值無關（此層沒有非零整體截面）
  let other = g.settle(x.map(a => 5.0 - a * a))
  for i, a in other {
    close4(a, y[i], 1.0e-8)
  }
}

///|
test "T4-dif-2 旋轉層：和樂平凡時保留平行截面，不平凡時流到 0" {
  // 五邊形，每邊轉 72°：繞一圈為恆等；再多轉 30° 則無非零整體截面
  let turn = 2.0 * @math.PI / 5.0
  let ring = (extra : Double) => {
    @sheaf.GraphSheaf(
      Array::make(5, 2),
      Array::makei(5, v => {
        let angle = if v == 4 { turn + extra } else { turn }
        @sheaf.Link(v, rotation(angle), (v + 1) % 5, @markov.idn(2), prec=[
          1.0, 1.0,
        ])
      }),
    )
  }
  let x = Array::makei(10, i => if i == 0 { 1.0 } else { 0.0 })
  let flat = ring(0.0)
  let y = flat.settle(x)
  close4(flat.energy(y), 0.0, 1.0e-24)
  // 單位初值投影到 2 維截面空間：每個莖得到 1/5 的長度
  for v in 0..<5 {
    close4(norm(flat.stalk(y, v)), 0.2, 1.0e-12)
  }
  close4(norm(ring(@math.PI / 6.0).settle(x)), 0.0, 1.0e-9)
}

///|
test "T4-dif-3 高斯融合：單頂點 x* = ΣΓb/ΣΓ，零精度的證據不起作用" {
  let (at, prec) = ([1.0, 4.0, -2.0, 100.0], [0.5, 3.0, 1.5, 0.0])
  let g = @sheaf.GraphSheaf(
    [1],
    at.mapi((k, b) => @sheaf.Link::pin(0, [b], prec=[prec[k]])),
  )
  close4(g.settle([7.0])[0], (0.5 + 12.0 - 3.0) / 5.0, 1.0e-12)
}

///|
test "T4-dif-3 串聯電阻：精度跨 8 個數量級，殘差恰按 1/Γ 分配" {
  // 0—1—…—99，兩端高精度證據 0 與 1：各段 ω 相等 = 1/Σ(1/Γ)
  let n = 100
  let prec = Array::makei(n - 1, v => @math.pow(10.0, (v % 9 - 4).to_double()))
  let links = Array::makei(n - 1, v => differ(v, v + 1, want=0.0, prec=prec[v]))
  links.push(@sheaf.Link::pin(0, [0.0], prec=[1.0e4]))
  links.push(@sheaf.Link::pin(n - 1, [1.0], prec=[1.0e4]))
  let g = @sheaf.GraphSheaf(Array::make(n, 1), links)
  let x = g.settle(Array::make(n, 0.5))
  let resist = prec.fold(init=2.0e-4, (s, p) => s + 1.0 / p)
  for v in 0..<(n - 1) {
    let flow = prec[v] * (x[v + 1] - x[v])
    close4(flow * resist, 1.0, 1.0e-6)
  }
}

///|
test "T4-dif-4 無矛盾 ⟺ E* = 0；有矛盾時 ω 是可驗算的憑證" {
  // 100 個頂點的位置約束：鏈加跨距 5 的弦，目標取自真實位置
  let n = 100
  let place = Array::makei(n, v => (v * 37 % 23).to_double() * 0.5)
  let links = []
  for v in 0..<(n - 1) {
    links.push(differ(v, v + 1, want=place[v] - place[v + 1], prec=2.0))
  }
  for v in 0..<(n - 5) {
    if v % 5 == 0 {
      links.push(differ(v, v + 5, want=place[v] - place[v + 5], prec=0.5))
    }
  }
  let dims = Array::make(n, 1)
  let good = @sheaf.GraphSheaf(dims, links)
  close4(good.obstruction().0, 0.0, 1.0e-18)
  assert_true(good.conflict() is None)
  // 弄錯一條弦：50 → 55 偏差 3
  let wrong = 99 + 10
  links[wrong] = differ(50, 55, want=place[50] - place[55] + 3.0, prec=0.5)
  let bad = @sheaf.GraphSheaf(dims, links)
  let (least, omega) = bad.obstruction()
  // 五段鏈（阻 1/2 各一）與弦（阻 2）成環：E* = ½·9/(5/2 + 2)
  close4(least, 1.0, 1.0e-10)
  for a in bad.adjoint(omega) {
    close4(a, 0.0, 1.0e-9)
  }
  let mut paired = 0.0
  for k, w in omega {
    paired += w[0] * links[k].want[0]
  }
  close4(-paired, 2.0 * least, 1.0e-9)
  // 極小衝突集恰為該環
  guard bad.conflict() is Some(core) else { fail("應有矛盾") }
  core.sort()
  assert_eq(core, [50, 51, 52, 53, 54, wrong])
}

///|
test "三角形 CellSheaf 是 Γ = I 的特例" {
  let (alpha, beta) = ([1.0, -0.5, 2.0], [0.75, 1.5, -1.0])
  let c = @sheaf.CellSheaf(
    alpha~,
    beta~,
    gamma=@sheaf.compatible_gamma(alpha, beta),
  )
  let scale = k => @markov.Kernel::flat(rows=1, cols=1, [k])
  let g = @sheaf.GraphSheaf(
    [1, 1, 1],
    [(0, 1), (1, 2), (0, 2)].mapi((k, e) => {
      @sheaf.Link(e.0, scale(alpha[k]), e.1, scale(-beta[k]), prec=[1.0])
    }),
  )
  let x = [0.5, -1.0, 2.0]
  let l = @sheaf.sheaf_lap0(c)
  for i, a in g.gradient(x) {
    close4(
      a,
      l[3 * i] * x[0] + l[3 * i + 1] * x[1] + l[3 * i + 2] * x[2],
      1.0e-12,
    )
  }
  let edge = norm(@sheaf.cell_delta0(c, x))
  close4(2.0 * g.energy(x), edge * edge, 1.0e-12)
}
