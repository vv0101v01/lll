// 餘端與雙自然性（T2-co-1..2）

///|
test "T2-co-1 泛性質：雙自然 h 分解唯一、非雙自然無因子" {
  // 兩物件：P(0,0) = {0,1}、P(1,1) = {0}；
  // u : 0→1 誘導配對 (0, l_u[0]=1) ~ (1, r_u[0]=0)，再加生成元 (0,0)-(0,1) 使全體連通
  let seed = @optics.CoendData::{ n: 2, pts: [2, 1], edges: [], }
  let d = @optics.CoendData::{
    n: 2,
    pts: [2, 1],
    edges: @optics.dina_pairs(seed, 0, 1, [1], [0]) + [(0, 1)],
  }
  let cls = @optics.coend_classes(d)
  assert_true(@optics.n_classes(cls) == 1, msg="配對後單類")
  // 雙自然 h（同類同值）→ 有唯一因子
  let h_good = [7, 7, 7]
  match @optics.coend_factor(d, cls, h_good) {
    Some(h2) => {
      assert_true(h2.length() == 1 && h2[0] == 7, msg="因子 = 常數值")
      // 唯一性：商映射滿射 ⇒ 任何分解必取此值（重算一致）
      let h2b = @optics.coend_factor(d, cls, h_good)
      match h2b {
        Some(x) => assert_true(x[0] == h2[0], msg="分解唯一")
        None => assert_true(false, msg="unreachable")
      }
    }
    None => assert_true(false, msg="雙自然 h 必有因子")
  }
  // 非雙自然 h（同類異值）→ 無因子
  let h_bad = [7, 8, 7]
  match @optics.coend_factor(d, cls, h_bad) {
    Some(_) => assert_true(false, msg="非雙自然不得有因子")
    None => ()
  }
}

///|
test "T2-co-2 同調實例：連通 zigzag 單類、分離兩類（π₀）" {
  // 連通：三點連成一串
  let d1 = @optics.CoendData::{ n: 1, pts: [3], edges: [(0, 1), (1, 2)], }
  let c1 = @optics.coend_classes(d1)
  assert_true(@optics.n_classes(c1) == 1, msg="連通 → 單類")
  // 分離：兩個連通分量
  let d2 = @optics.CoendData::{ n: 2, pts: [2, 2], edges: [(0, 1), (2, 3)], }
  let c2 = @optics.coend_classes(d2)
  assert_true(@optics.n_classes(c2) == 2, msg="兩分量 → 兩類")
}

// 殘差物件 / 上下文記憶（T2-rs-1..2）

///|
test "T2-rs-1 全概率復原：Σ_y ν(y)·後驗_y = μ" {
  let mu = @markov.mk_dist(3, fn(x) { [0.2, 0.5, 0.3][x] })
  let f = @markov.random_kernel(3, 4, 331)
  let c = @optics.remember(mu, f)
  check_close2(@optics.total_probability_residual(c), 0.0, 1.0e-9)
  assert_true(@markov.is_stochastic(@optics.predict(c)), msg="預測列隨機")
  // update 保留似然（上下文記憶不變）
  let c2 = @optics.update(c, 1)
  check_kernel2(c2.f, f, 1.0e-12)
}

///|
test "T2-rs-2 貝氏恆等式逐點（與範疇1 跨模組閉環）" {
  let mu = @markov.mk_dist(3, fn(x) { [0.4, 0.1, 0.5][x] })
  let f = @markov.random_kernel(3, 3, 332)
  let c = @optics.remember(mu, f)
  check_close2(@optics.bayes_identity_residual(c), 0.0, 1.0e-9)
}

// 坦巴拉模組（T2-tm-1..2）

///|
test "T2-tm-1 同構性：iso∘inv = id、inv∘iso = id" {
  let d = 2
  let x = 3
  let y = 2
  let iso = @optics.tambara_iso(d, x, y)
  let inv = @optics.tambara_inv(d, x, y)
  check_kernel2(@markov.compose(inv, iso), @markov.idn(x * y * d), 1.0e-12)
  check_kernel2(@markov.compose(iso, inv), @markov.idn(x * d * y), 1.0e-12)
}

///|
test "T2-tm-2 自然性：iso 對 g : y→y′ 自然" {
  let d = 2
  let x = 3
  let y = 2
  let g = @markov.random_kernel(2, 3, 341)
  check_close2(@optics.tambara_natural_residual(d, x, y, g), 0.0, 1.0e-9)
}

// 狀態索引光學（T2-sx-1..2）

///|
fn lawful_proj(a : Int32, r : Int32) -> @markov.Lens {
  @markov.projection_lens(a, r)
}

///|
test "T2-sx-1 逐點律：族殘差 = max 纖維殘差；合法族合成合法" {
  let l0 = lawful_proj(2, 3) // s=6,a=2
  let l1 = lawful_proj(3, 2) // s=6,a=3
  let fl = @optics.mk_fiber_lens([6, 6], [2, 3], [l0, l1])
  check_close2(@optics.fiber_lens_residual(fl), 0.0, 1.0e-9)
  // 合成：第二族需 s_i = 第一族 a_i：造 g：纖維 0 : 2→2、纖維1 : 3→3（置換式 put）
  let put_a = @markov.mk_kernel(2 * 2, 2, fn(r, c) {
    if c == r % 2 {
      1.0
    } else {
      0.0
    }
  })
  let g0 = @markov.mk_lens(2, 2, @markov.idn(2), put_a)
  let put_b = @markov.mk_kernel(3 * 3, 3, fn(r, c) {
    if c == r % 3 {
      1.0
    } else {
      0.0
    }
  })
  let g1 = @markov.mk_lens(3, 3, @markov.idn(3), put_b)
  let gl = @optics.mk_fiber_lens([2, 3], [2, 3], [g0, g1])
  let fg = @optics.fiber_lens_comp(fl, gl)
  check_close2(@optics.fiber_lens_residual(fg), 0.0, 1.0e-9)
}

///|
test "T2-co-1 回歸：負值不得被當作「未指派」哨兵" {
  let d = @optics.CoendData::{ n: 1, pts: [2], edges: [(0, 1)], }
  let cls = @optics.coend_classes(d)
  assert_true(@optics.coend_factor(d, cls, [-1, 5]) is None)
  assert_true(@optics.coend_factor(d, cls, [-3, -4]) is None)
  match @optics.coend_factor(d, cls, [-1, -1]) {
    Some(h2) => assert_eq(h2, [-1])
    None => assert_true(false, msg="常數 h 必有因子")
  }
}

///|
test "T2-co-3/4/5 三空間特化：類投影冪等、函子配對、商單射分離" {
  assert_true(@optics.co_orth_check(), msg="co_orth 正交")
  assert_true(@optics.co_dual_check(), msg="co_dual 對偶")
  assert_true(@optics.co_quot_check(), msg="co_quot 商")
}
