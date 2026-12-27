# simcoon — instructions for AI coding agents

This file is tool-agnostic (Codex, Claude Code, Cursor, Gemini CLI, Copilot…).
`CLAUDE.md` only imports it.

## Project

simcoon is a C++ library with a Python interface: constitutive laws (UMATs), a
thermomechanical material-point solver under mixed strain/stress control, finite-strain
kinematics with objective rates, and mean-field homogenization.

- `include/simcoon/`, `src/`: C++ library (Armadillo).
- `simcoon-python-builder/`: pybind11 bindings (`_core`) and Python tests.
- `python-setup/simcoon/`: pure-Python package.
- `test/`: C++ gtests. `docs/`: Sphinx documentation. `examples/`: gallery scripts.

## Skills

Project skills live in `.agents/skills/` (`.claude/skills` is a symlink to it).
Load the matching skill before starting the work:

| Skill | Use it |
|---|---|
| `simcoon-theory` | before planning a new constitutive model or numerical scheme: equations in simcoon conventions, energy split, discrete update, tangent, verification plan |
| `simcoon-code` | before implementing a feature (UMAT/MODUL block, continuum-mechanics function, solver, binding, Python API, micromechanics), or to review a plan/diff against the architecture rules |
| `simcoon-doc` | to review or fix comments and documentation (Doxygen in `.hpp`, Sphinx `.rst`) |

## Build and test

Full recipes and known traps: `.agents/skills/simcoon-code/references/build-and-test.md`.

- Use the conda env `3mah` (conda-forge only). Never install or build in `base`.
- `import simcoon` in `3mah` is a stale install, not this checkout: run tests of new
  work through a shim (`PYTHONPATH` to a `simcoon/` dir of symlinks plus the freshly
  built `_core`, see the build-and-test reference) and check `simcoon.__file__`.
- C++: `cmake -DSIMCOON_BUILD_TESTS=ON` then `make && ctest --output-on-failure`.
- Python: rebuild `_core` after any C++ change, then
  `KMP_DUPLICATE_LIB_OK=TRUE pytest simcoon-python-builder/test/test_core/ -v`.
- A test build writes `testBin/` into the source tree: never `git add -A` after it.

## Documentation conventions

- Interface and theory documentation goes in the `.hpp` as Doxygen, with LaTeX
  (`\f$…\f$`, `\f[…\f]`). The `.cpp` keeps only short implementation comments.
- In `docs/*.rst`, math is written with LaTeX math roles (`:math:\`\alpha\``), never
  Unicode Greek letters, subscripts or superscripts.

## Git

- Never commit without asking. Never push, and never create, comment on, edit, merge or
  close a pull request: the maintainer does it.
- No AI attribution anywhere (no `Co-Authored-By` line for an AI, no "Generated with…").
- `.claude/settings.local.json` and other local agent state are not versioned.
