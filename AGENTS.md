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

- Packages: root (`markov`: Markov category axioms + eDSL), `optics/`, `fep/`, `sheaf/`,
  `ops/`, `pipe/`, `cmd/main/` (theorem report, 139 entries), plus three auxiliary packages:
  - `world/` — executable: 460-tick "model world × four mechanisms" simulation
    (`moon run world`; deterministic, seed 42; expected `@@SUMMARY ticks=460 accept=6 abstain=13 colgen_ticks=9 colgen_cols=11 pipe_ok=460`).
  - `probe/` — executable: diagnostic that replays the world RNG stream per phase.
  - `lm/` — library: text front-end + language model layers (normalize, pre-tokenize,
    BPE-2048/8192+char, Arena embedding views, output projection, FEP decoder, pretraining;
    round 5: surprise-gated Ssm5 with slot bank + residual stack, <think> loop,
    online natural-gradient fast weights, incremental BPE-8192);
    tests in `lm/*_test.mbt`; demo `moon run lm/demo --release` (v4) and
    `moon run lm/demo5 --release` (v5); design notes in `lm/README.md`.
  - `lm/corpus/` — library: gzip + async fs + utf8 corpus I/O (`load_gzip_text`, `exists`,
    `size_of`); supported_targets wasm+native (uses experimental gzip package).
  - `lm/train/` — executable: full round-5 pretraining runner on `lm/data/corpus.gz`
    (80 Gutenberg books, ~77MB raw, 28.5MB gz): `moon run lm/train --release --target native`.
- Gates used by CI: `moon check --deny-warn`, `moon fmt && git diff --exit-code`,
  `moon test --target all`, `moon test --target all --release` (currently 310 tests per target; wasm-gc/js 308 since corpus async IO is wasm+native only).
- Test IDs are theorem IDs (`T-lm-norm-1`, `T-cg-2`, ...); keep the naming when adding tests.
- Comments/docs are written in Traditional Chinese; use `///|` block style and run
  `moon info && moon fmt` last.
