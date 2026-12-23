// 因式化推論（T-ve-1..4）與法卡斯／衝突核（T-fk-1..2）

///|
/// 擬隨機勢表族：m 個因式，各取 n 個變數中的至多 3 個。
fn random_factors(
  n : Int32,
  m : Int32,
  seed : Int32,
) -> Array[@markov.Potential] {
  let u = @markov.random_kernel(m, 11, seed)
  Array::makei(m, i => {
    let pick = k => (@markov.at(u, i, k) * 1.0e6).to_int() % n
    @markov.Potential::tabulate([pick(0), pick(1), pick(2)], bit => {
      let mut row = 3
      for k in 0..<3 {
        row = row + (bit(pick(k)) << k)
      }
      @markov.at(u, i, row)
    })
  })
}

///|
/// 對照：展開全部 2^n 個組態。
fn brute(
  fs : Array[@markov.Potential],
  n : Int32,
  keep : Array[Int32],
) -> Array[Double] {
  let out = Array::make(1 << keep.length(), 0.0)
  let index = (vars : Array[Int32], x) => {
    let mut t = 0
    for i, v in vars {
      t = t | (((x >> v) & 1) << i)
    }
    t
  }
  let live = Array::makei(n, v => v).filter(v => {
    keep.contains(v) || fs.any(f => f.vars.contains(v))
  })
  for c in 0..<(1 << live.length()) {
    let mut x = 0
    for i, v in live {
      x = x | (((c >> i) & 1) << v)
    }
    let w = fs.fold(init=1.0, (p, f) => p * f.lo[index(f.vars, x)])
    let k = index(keep, x)
    out[k] = out[k] + w
  }
  out
}

///|
test "T-ve-1/2 消去 = 展開求和；任何寬度的界都夾住真值" {
  let mut split = 0
  for seed in 0..<40 {
    let n = 5 + seed % 5
    let fs = random_factors(n, 8 + seed % 5, seed)
    let keep = [seed % n, (seed * 3 + 1) % n]
    keep.sort()
    keep.dedup()
    let want = brute(fs, n, keep)
    let exact = @markov.sum_product(fs, keep~)
    assert_true(exact.is_exact())
    assert_eq(exact.vars, keep)
    for i, w in want {
      check_close(exact.lo[i] / w, 1.0, 1.0e-12)
    }
    for width in 1..<6 {
      let r = @markov.sum_product(fs, keep~, width~)
      for i, w in want {
        assert_true(r.lo[i] <= w * (1.0 + 1.0e-12))
        assert_true(r.hi[i] >= w * (1.0 - 1.0e-12))
      }
      if !r.is_exact() {
        split += 1
      }
    }
  }
  assert_true(split > 30, msg="拆桶次數 \{split}")
}

///|
test "T-ve-3 條件機率的界：質量必為 0 時無定義" {
  let p = @markov.Potential([4], [0.0, 0.0])
  assert_true(p.posterior() is None)
  let q = @markov.Potential([4], [1.0, 3.0]).posterior().unwrap()
  assert_true(q.lo == q.hi && q.covers(0.75))
}

///|
/// 對照：窮舉所有次序檢查 running intersection。
fn has_order(sets : Array[Array[Int32]]) -> Bool {
  letrec go = (placed : Array[Int32]) => {
    if placed.length() == sets.length() {
      return true
    }
    for c in 0..<sets.length() {
      if !placed.contains(c) {
        let seen = sets[c].filter(v => placed.any(p => sets[p].contains(v)))
        let ok = placed.is_empty() ||
          placed.any(p => seen.all(v => sets[p].contains(v)))
        if ok && go(placed + [c]) {
          return true
        }
      }
    }
    false
  }
  go([])
}

///|
test "T-ve-4 連結樹判定 = 窮舉次序；回傳的次序滿足 running intersection" {
  let mut yes = 0
  let mut no = 0
  // 4 個變數上任取 4 個非空集合
  for a in 1..<16 {
    for b in 1..<16 {
      for c in [3, 6, 12, 7, 11, 14] {
        let sets = [a, b, c, 9].map(@markov.mask_bits)
        match @markov.join_tree(sets) {
          Some(order) => {
            yes += 1
            assert_true(has_order(sets))
            for k, e in order {
              let (i, up) = e
              let old = sets[i].filter(v => {
                order[:k].iter().any(o => sets[o.0].contains(v))
              })
              assert_true(
                old.all(v => up >= 0 && sets[up].contains(v)),
                msg="\{a} \{b} \{c}",
              )
            }
          }
          None => {
            no += 1
            assert_false(has_order(sets), msg="\{a} \{b} \{c}")
          }
        }
      }
    }
  }
  assert_true(yes > 100 && no > 100)
}

///|
test "T-ve-4 團覆蓋：每個範圍含於某團，且團族有連結樹" {
  let ring = Array::makei(60, i => [i, (i + 1) % 60])
  let bags = @markov.clique_cover(ring)
  assert_true(@markov.join_tree(ring) is None)
  assert_true(@markov.join_tree(bags) is Some(_))
  assert_true(bags.all(b => b.length() <= 3), msg="環的樹寬為 2")
  assert_true(ring.all(e => bags.any(b => e.all(v => b.contains(v)))))
}

///|
test "T-fk-1 二擇一：恰有一個憑證，且可獨立驗證" {
  let mut yes = 0
  let mut no = 0
  for seed in 0..<80 {
    let (m, n) = (3 + seed % 3, 4 + seed % 4)
    let raw = @markov.random_kernel(m, n, seed)
    let a = @markov.Kernel(rows=m, cols=n, (i, j) => @markov.at(raw, i, j) - 0.2)
    let rhs = @markov.random_kernel(1, m, 500 + seed)
    let b = Array::makei(m, i => @markov.at(rhs, 0, i) - 0.3)
    match @markov.farkas(a, b) {
      Point(x) => {
        yes += 1
        assert_true(x.all(v => v >= 0.0))
        for i in 0..<m {
          let mut s = 0.0
          for j in 0..<n {
            s = s + @markov.at(a, i, j) * x[j]
          }
          check_close(s, b[i], 1.0e-9)
        }
      }
      Refuted(y) => {
        no += 1
        let mut gain = 0.0
        for i in 0..<m {
          gain = gain + y[i] * b[i]
        }
        assert_true(gain > 1.0e-9)
        for j in 0..<n {
          let mut s = 0.0
          for i in 0..<m {
            s = s + y[i] * @markov.at(a, i, j)
          }
          assert_true(s <= 1.0e-9)
        }
      }
    }
  }
  assert_true(yes > 10 && no > 10, msg="\{yes}/\{no}")
}

///|
test "T-fk-2 衝突核：不相容、極小、判定次數遠少於 2^n" {
  // 100 項之中 {17, 58, 93} 不可並存，{40, 41, 42, 43} 亦然
  let bad = [[17, 58, 93], [40, 41, 42, 43]]
  let mut calls = 0
  let holds = (s : Array[Int32]) => {
    calls += 1
    !bad.any(b => b.all(i => s.contains(i)))
  }
  let all = Array::makei(100, i => i)
  let core = @markov.conflict_core(all, holds).unwrap()
  assert_false(holds(core))
  for i in core {
    assert_true(holds(core.filter(j => j != i)), msg="去掉 \{i} 須相容")
  }
  assert_true(calls < 80, msg="判定 \{calls} 次")
  assert_true(@markov.conflict_core([1, 2, 3], holds) is None)
  assert_eq(@markov.conflict_core([1, 2], _ => false), Some([]))
}
