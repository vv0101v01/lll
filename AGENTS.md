# Project Agents.md Guide

This is a [MoonBit](https://docs.moonbitlang.com) project.

You can browse and install extra skills here:
<https://github.com/moonbitlang/skills>

## Project Structure

- MoonBit packages are organized per directory; each directory contains a
  `moon.pkg` file listing its dependencies. Each package has its files and
  blackbox test files (ending in `_test.mbt`) and whitebox test files (ending in
  `_wbtest.mbt`).

- In the toplevel directory, there is a `moon.mod` file listing module
  metadata.

## Coding convention

- MoonBit code is organized in block style, each block is separated by `///|`,
  the order of each block is irrelevant. In some refactorings, you can process
  block by block independently.

- Try to keep deprecated blocks in file called `deprecated.mbt` in each
  directory.

## Tooling

- `moon fmt` is used to format your code properly.

- `moon ide` provides project navigation helpers like `peek-def`, `outline`, and
  `find-references`. See $moonbit-agent-guide for details.

- `moon info` is used to update the generated interface of the package, each
  package has a generated interface file `.mbti`, it is a brief formal
  description of the package. If nothing in `.mbti` changes, this means your
  change does not bring the visible changes to the external package users, it is
  typically a safe refactoring.

- In the last step, run `moon info && moon fmt` to update the interface and
  format the code. Check the diffs of `.mbti` file to see if the changes are
  expected.

- Run `moon test` to check tests pass. MoonBit supports snapshot testing; when
  changes affect outputs, run `moon test --update` to refresh snapshots.

- Prefer `assert_eq` or `assert_true(pattern is Pattern(...))` for results that
  are stable or very unlikely to change. For snapshot tests that record
  structured debugging output, derive `Debug` and use `debug_inspect`, rather
  than deriving `Show` for debugging. For solid, well-defined results (e.g.
  scientific computations), prefer assertion tests. You can use
  `moon coverage analyze > uncovered.log` to see which parts of your code are
  not covered by tests.

## This repository (`markov`)

- Packages: root (`markov`: Markov category axioms + eDSL), `optics/` (範疇2，含神經張量融合層 `optics/ntf*.mbt`，由範疇1 搬入), `fep/`, `sheaf/`, `ops/`, `pipe/` (40 承重層＋5 注意力層堆疊), `attn/` (注意力五格), `cmd/main/`
  (theorem report, 228 entries), plus three auxiliary packages:
  - `world/` — executable: 460-tick "model world × four mechanisms" simulation
    (`moon run world`; deterministic, seed 42; expected `@@SUMMARY ticks=460 accept=6 abstain=13 colgen_ticks=9 colgen_cols=11 pipe_ok=460`).
  - `probe/` — executable: diagnostic that replays the world RNG stream per phase.
  - `lm/` — library: text front-end + language model layers (normalize, pre-tokenize,
    BPE (§6 targets: 16,097 / 32,481 merges + 31 special), factorized embedding (§5.1), grammar (ZDD), Arena embedding views, output projection, FEP decoder, pretraining;
    round 5: surprise-gated Ssm5 with slot bank + residual stack, <think> loop,
    online natural-gradient fast weights, incremental BPE-8192);
    tests in `lm/*_test.mbt`; demo `moon run lm/demo --release` (v4) and
    `moon run lm/demo5 --release` (v5); design notes in `lm/README.md`.
  - `lm/corpus/` — library: gzip + async fs + utf8 corpus I/O (`load_gzip_text`, `load_text`,
    `read_list`, `filter_split`, `load_texts`, `exists`, `size_of`); pool_a manifests at
    `lm/data/pool_a_manifest.txt` (101 paths) + `pool_a_split.txt` (train 93/val 8);
    supported_targets wasm+native (uses experimental gzip package).
  - `lm/train/` — executable: pretraining runner on `lm/data/pool_a/` train split 93 files
    (paused by `lm/pause.mbt`): `moon run lm/train --release --target native`.
  - `lm/audit/` — executable: corpus audit (tokenizer, token ratio, vocab coverage, probes):
    `moon run lm/audit --release --target native`.
- eDSL inventory (103 syntaxes; five categories, no new category): cat1 26 (20 high-level
  + 6 low-level), cat2 18, cat3 18, cat4 22, cat5 19; `ll_export() = 18` low-level total
  (83 high-level + 20 low-level).
- Neural Tensor Fusion Layer (round 6): `ntf.mbt` (free-energy spectral stationary point,
  singular-value auto-completion, orthogonal-projection storage, TT bond selection,
  algorithms A1 orth / A2 dual / A3 quotient, V128 `f64x2` FMA kernels) plus
  `optics/ntf_lens.mbt`, `fep/ntf_free.mbt`, `sheaf/ntf_section.mbt`, `ops/ntf_sched.mbt`;
  theorems T-ntf-1..10 / -lens / -free / -sec / -sch.
- Round 7 (round-7 additions, still inside the five categories): `ntf_tail.mbt` geometric
  tail `σ̂_{r+j} = c·σ_r·ρ^j` with bisection on `ρ` under an energy-conservation constraint,
  closed-form certificate `ρ* = √(E/(E+a²))`, underflow truncation `J = ⌊ln(uf/a)/ln ρ⌋`
  and the geometric-remainder bound `(aρ^{J+1})²/(1−ρ²)` (T-ntf-tail-1..4, `e_ntf_tail`);
  `ntf_tcore.mbt` packed TT layout `[σ][u][q]`, double buffering, never materialising the
  dense tensor, V128 `f64x2.relaxed_madd` FMA (T-ntf-tcore-1..4, `e_ntf_tcore`, low-level);
  `ntf_slave.mbt` two-timescale slaving (fast free-energy variable `α_f`, slow storage
  variable `α_s`, only order parameters), adiabatic bound `≤ (α_s/α_f)‖s−a‖_∞`, 2TS
  Lyapunov function, slaved energy share `≤ δ ⇔ r = bond`, manifold offset `O(dt)`
  (T-ntf-2ts-1..5, `e_ntf_slave`). Audit report: `AUDIT-第七輪.md`.
  The root package imports the
  experimental `moonbitlang/core/simd` package and acknowledges it in `moon.pkg`
  (`options("allow-experimental-packages": [...])`); SIMD functions carry
  `#warnings("-alert_experimental")` locally — keep `moon check --deny-warn` clean.
- Pretraining is **paused** (single switch `lm/pretrain_paused()` in `lm/pause.mbt`);
  `moon run lm/train` prints `@@PAUSED` and exits. Pretraining functions and trained
  states stay frozen, so tests keep running unchanged.
- Gates used by CI: `moon check --deny-warn`, `moon fmt && git diff --exit-code`,
  `moon test --target all`, `moon test --target all --release` (currently 490 tests on wasm/native,
  where native reports the 12 `panic` tests as unsupported; wasm-gc/js 486 since the 3 corpus
  async-IO tests and 1 corpus whitebox test are wasm+native only).
- Test IDs are theorem IDs (`T-lm-norm-1`, `T-cg-2`, ...); keep the naming when adding tests.
- Comments/docs are written in Traditional Chinese; use `///|` block style and run
  `moon info && moon fmt` last.
