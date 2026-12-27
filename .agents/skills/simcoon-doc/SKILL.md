---
name: simcoon-doc
description: >-
  Review and enforce simcoon's documentation conventions: every interface/conceptual
  doc lives in the `.hpp` as Doxygen (LaTeX equations via \f$…\f$ / \f[…\f]), the
  paired `.cpp` keeps only short, load-bearing implementation comments, and the Sphinx
  `.rst` sources write all math as LaTeX math roles (\alpha, not the Unicode letter),
  never raw Unicode Greek
  letters, subscripts or superscripts. Use when the user asks to review/clean up/audit
  comments or documentation in headers, sources or docs/*.rst, to check Doxygen
  compliance, or to move docs from .cpp into .hpp. Produces a read-only
  report grouped by action; applies fixes only when explicitly asked (e.g. "--fix").
---

# simcoon-doc — documentation & comment-placement reviewer (C++ headers/sources, Sphinx `.rst`)

Enforce simcoon's house style for code and Sphinx documentation:

- **`.hpp` = the contract.** Conceptual and interface documentation goes here, as
  **Doxygen** with LaTeX for math. This is what `docs/Doxyfile` renders.
- **`.cpp` = the implementation.** Comments are **short, very concise** notes on
  *subtle implementation points only* — never a restatement of the model or the API.

This skill is the automated version of the manual sweep recorded in
`finite_strain_framework/src_comment_audit.md`. Read that file first when it exists — it
is the canonical example of the report format and tone, and it documents known
file-specific gotchas.

Sibling skills: `simcoon-theory` (what the model is: equations, conventions,
thermodynamics, tangent) and `simcoon-code` (where and how it plugs into the code base).
This skill owns the last step: where the explanation lives once the code exists.

## Arguments / scope

The argument (if any) selects what to review. Default to the **uncommitted/branch diff**
when there is one, else ask.

- *(no arg)* → review files changed on the current branch (`git diff --name-only master...HEAD` + working tree). If the tree is clean and no branch diff, ask the user for a scope before scanning all of `src/`.
- `diff` → only changed `.hpp`/`.cpp` files (same as default).
- a path/dir/glob (e.g. `src/Continuum_mechanics/Functions`, `objective_rates`) → restrict to matching files and their header/source partner.
- `all` → full sweep of `src/` + `include/simcoon/` (large; warn it is a big read).
- `docs` → sweep the Sphinx sources under `docs/` for the `.rst` math rule below.
- `--fix` (combinable with any scope) → after reporting, apply only the **safe** edits (buckets A & B below) and the metadata fixes, pausing for confirmation on anything destructive. Never auto-apply bucket E.

Always pair files: review a `.cpp` against its `.hpp` (and vice-versa). A comment is
"redundant in the .cpp" only if the header already documents it — verify, don't assume.

## The convention, precisely

### `.hpp` — Doxygen with LaTeX (target style)

Use `/** … */` blocks immediately above each declaration. Real examples from this repo
(`objective_rates.hpp`, `stats.hpp`, `state_variables.hpp`):

```cpp
/**
 * @brief Naive log_F (convected) logarithmic-strain increment.
 *
 * Same midpoint form as Delta_log_strain, but the frame increment is the non-orthogonal
 * \f$ DF = (I-\tfrac{\Delta t}{2}L)^{-1}(I+\tfrac{\Delta t}{2}L) \f$, so the rotated term is
 * the push-forward \f$ DF\,D\,DF^{-1} \f$ — inverse, NOT transpose (F is not orthogonal).
 *
 * @param[in] D rate of deformation
 * @param[in] L velocity gradient
 * @param[in] DTime time difference \f$ \Delta t \f$
 * @return the naive log_F strain increment
 */
arma::mat Delta_log_strain_F(const arma::mat &D, const arma::mat &L, const double &DTime);
```

Rules for headers:
- `@brief` one-liner; optional `@details`; `@param[in]` / `@param[out]` / `@param`; `@return`.
- **Inline math** `\f$ … \f$`; **display math** `\f[ … \f]` (or `\f{align}{…\f}`).
- Tensors/vectors bold: `\mathbf{F}`, `\boldsymbol{\sigma}`, `\boldsymbol{\varepsilon}`. Match the symbols already used in neighbouring headers (e.g. Kirchhoff `\boldsymbol{\tau}`, 2nd PK `\mathbf{S}`).
- Document units, conventions (Voigt order, "Enu"/"EnuG" strings), and prop/statev layout **here**, not in the `.cpp`.
- A bullet list of cases (`- **2** XBM/logarithmic: …`) is fine and used in this codebase for dispatch functions.
- Every public function/class/struct in a header should have a Doxygen block. `@file` banners must name the *correct* file.

### `.cpp` — minimal implementation comments (target style)

Reference files already at target style: `tangent_assembly.cpp`, `fea_transfer.cpp`,
`umat_L_elastic.cpp`. A `.cpp` comment earns its place **only** if it explains something
the code itself doesn't, e.g.:
- a non-obvious ordering/sign/transpose choice (`// inv NOT transpose — F not orthogonal`);
- a guard/robustness policy (the Fix #1 reconstruction step-cut);
- a load-bearing algebraic identity that isn't visible in the call (`BC_R*DR` accumulator order);
- a citation for a specific formula.

Everything else is noise to remove.

## What to look for (classification buckets)

Group findings by **ACTION**, not by file — that is how they get executed. Mirror the
buckets in `src_comment_audit.md`:

- **A — DELETE dead code.** Commented-out functions/overloads, `//cout` debug blocks,
  abandoned alternatives. Highest value, ~zero risk. **Large deletes (tens to hundreds of
  lines) must be listed explicitly and confirmed before removal**, never silently dropped.
- **B — DELETE redundant doc-banners.** `//This function returns/computes…` one-liners
  and `/*! \brief ctor/dtor */` blocks in `.cpp` that merely duplicate existing `.hpp`
  Doxygen. Low risk — but confirm the header truly covers it first.
- **C — MOVE → .hpp (net-new doc value).** Real explanation that lives only in the `.cpp`
  and belongs in the contract: undocumented headers, functions declared in no header,
  thin `@brief`s whose rationale sits in the `.cpp`. This *adds* documentation; do it
  carefully and keep the LaTeX/Doxygen style above.
- **D — KEEP (judgment).** Load-bearing "why *this* code" rationale. Do **not** strip;
  at most lightly trim the parts that merely restate the header. When unsure, keep.
- **E — BUGS surfaced (DO NOT auto-edit).** Comment work routinely trips over real
  defects: wrong `#include`, `.cpp`↔`.hpp` prop/statev contracts that disagree,
  copy-pasted wrong `@file`/banner/dtor metadata, missing license headers, stale header
  prose describing removed code. **Report these for the user to reconcile against the
  actual code — a comment "move" must never blindly copy either side.**

## Workflow

1. **Resolve scope** (see Arguments). State which files you'll review.
2. **Read-only sweep.** Read each header with its source partner. For headers, also note
   missing/!= Doxygen and broken LaTeX. Do not edit yet.
3. **Report**, grouped A–E, as a concise table/list per bucket with `file:line` refs and a
   one-line "what". Lead with the highest-value, lowest-risk items. Flag any large or
   destructive action explicitly. End with a short **suggested phasing** (mechanical/safe
   first; net-new docs; then the bug reconciliations).
4. **Apply only if asked** (`--fix` or explicit go-ahead):
   - Auto-apply A (after confirming large blocks) and B and the wrong-metadata fixes.
   - Do C with care, preserving the Doxygen+LaTeX style.
   - Never touch E automatically; leave it as a checklist for the user.
   - After edits, suggest building docs / a quick `grep` to confirm no Doxygen broke, and
     remind the user nothing is pushed (per project rule — never push without asking).

### `.rst` — Sphinx docs: math is LaTeX, never Unicode

The same "math is typeset math" rule applies to the Sphinx sources under `docs/`.
**Never** write a Greek letter, a subscript or a superscript as a raw Unicode
character in prose or in a `list-table` cell. Use the `:math:` role (inline) or the
`.. math::` directive (display):

```rst
- :math:`E, \nu, \alpha, \sigma_Y, k, m`
- axis, :math:`E_L, E_T, \nu_{TL}, \nu_{TT}, G_{LT}, \alpha_L, \alpha_T`
- Mechanical tangent ``ddsdde`` (:math:`\partial \boldsymbol{\sigma} / \partial \boldsymbol{\varepsilon}`)
```

Concretely: `α` → `\alpha`, `ν` → `\nu`, `σ` → `\sigma`, `ε` → `\varepsilon`,
`γ` → `\gamma`, `η` → `\eta`, `∂` → `\partial`, `E₁` → `E_1`, `ν₁₂` → `\nu_{12}`,
`Eᵢ` → `E_i`, `R²` → `R^2`, `×` → `\times`.

Prefer **one `:math:` role per symbol run** (a whole comma-separated property list) rather
than one per letter; keep plain words (`axis`, `per branch:`, `criteria`) outside the role.
Symbols already ASCII (`E`, `k`, `m`, `sigma_Y`) join the run so the whole list typesets
consistently.

**Exception: code blocks.** Content inside `.. code-block::` / literal blocks is code, not
prose — leave Unicode in Python comments alone (`# R²`, `# [σ11, σ22, ...]`). Reformatting it
would misrepresent what the user actually types.

Detection sweep:

```bash
grep -rnP '[\x{0370}-\x{03FF}\x{2080}-\x{209C}\x{2070}-\x{207F}\x{00B2}\x{00B3}\x{00B9}\x{2202}\x{00D7}]' --include='*.rst' docs/
```

Report `.rst` findings in the same buckets (they are almost always **B**/mechanical), and
verify with a Sphinx build after applying.

## Notes specific to simcoon

- Doxygen config: `docs/Doxyfile`. LaTeX is rendered, so `\f$…\f$` / `\f[…\f]` must be valid.
- Voigt order is `[11,22,33,12,13,23]`; units are MPa. State these in headers when relevant.
- The deepest pure-theory blocks (corate ladder, log_F=SVK) are better as a design note in
  `finite_strain_framework/` or a `doc/` page than as inline `.cpp` prose — suggest, don't force.
- Behaviour must not change: this is comments/docs only. If a "comment" turns out to encode
  behaviour (a prop count the code relies on), that's bucket E, not a free edit.
