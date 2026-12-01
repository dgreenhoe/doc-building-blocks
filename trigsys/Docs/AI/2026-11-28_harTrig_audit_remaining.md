# harTrig.tex audit — remaining items

State as of 2026-11-29, branch `20261127_harTrig` at `aa279d5`. Every item from the 2026-11-27 audit is closed except D24 and the loose ends below. Line numbers refer to `common/harTrig.tex` at `aa279d5`.

## Still open

- **D24, line 1639**: `\citerc{euler1748e}{chapter 8?}`. The candidate is *Introductio* Vol. 1, Chapter VIII, §138 (e^{iv} = cos v + i sin v), but it has not been checked against the Blanton translation. Skipped on purpose.
- **A5 leftover, line 1680**: the `thm:Le=he` preamble still says "kernel `\fh(t,\omega)`", but the proof now uses `\fh(t;u)`. Suggested replacement: `Let $\opL$ be an operator with kernel $\fh(t;u)$, and when $\opL$ is time-invariant write $\fh(t-u)\eqd\fh(t;u)$.`
- **Citations not verified against the source:**
  - `prop:pi`: Rosenlicht p. 158.
  - The opening-list sec partial-fraction expansion: Abramowitz & Stegun p. 75. The formula itself was checked numerically.
- **Optional:**
  - A `\,` before `\st` in the `thm:trig_a+b` (C) domain.
  - An alternating-series justification for the bounds in `lem:cos12` (line 479).
  - Domain caveats: `thm:ltrigids` and `thm:ltinxy` in harPoly say ∀x∈ℝ but divide by sin(x/2).

## Moved to a harPoly branch

- **`thm:ltinxy` statement fix**, stashed as `stash@{0}`, "harPoly: thm:ltinxy statement fix". It flips the sign of the Σsin(nx) bracket to `−` in both rows and swaps the cos(y)/sin(y) factors in the sin row. The matching proof fix is already committed on this branch in `da6218c`, so cherry-pick it or merge this branch first.
- **`cor:trig_circle` (harPoly.tex ~1369–1480), not yet fixed:**
  1. Lines 1398 and 1452: `+ \frac{\cos…}` copied from the old wrong bracket. It should be `−`, as on lines 1407 and 1462.
  2. Lines 1442–1443: sin(2θ+a) is expanded as sin2θ·Σsin + cos2θ·Σsin. It should be sin2θ·Σcos(4nMπ/N) + cos2θ·Σsin(4nMπ/N).
  3. Line 1446: the bracket pairing does not follow from the line above it.
  4. Line 1448: the denominator uses `2\xM\pi`. It should be `4\xM\pi`.
  5. Line 1465: `\cos\brp{\theta}` should be `\cos\brp{2\theta}`.
  6. Domain: "∀M∈ℤ⁺" is false when N | M, because the first sum is then N cos θ. The squared and product rows also need N ∤ 2M.
- `backmat.tex` and `backmatp.tex` link a Norwegian mathematician to `Places/Russia.html`, the same copy-paste error as D23.

## Resolved

| Item | Resolution | Commit |
|---|---|---|
| A1 | `- \cdots` in the `lem:D2f-f` series | `481332b` |
| A2 | `$\ff(0)$` label in the `trig_cs` (A) ODE proof | `481332b` |
| A3, C19 | Orthogonality block: −½ sin(x−x), stray cos(2x) removed, steps cited | `ab373f9` |
| A4 | Periodicity (B), M<0: sign and steps back to (−1)^M | `4bc8080` |
| A5 | `thm:Le=he` proof: kernel `\fh(t;u)`, LHS at `(t)` | `c9a9c9b` |
| A6 | cosh/sinh(ix) proofs; complex Euler formulas `cor:trig_ceesee_C`; `thm:cosh` rows ∀x∈ℂ | `027bb1d` |
| B7 | 𝒞 = entire functions on ℂ; e^z ≜ exp(z) via `def:exp`; Euler, Taylor and e^{α+β} for complex arguments | `d7a4558` |
| B8, B9 | `def:tan/cot/sec/csc` after `def:sin`; tan(x+y) domain and proof | `ba65d65` |
| B10 | `thm:taylor_rem` and `cor:taylor_bnd` in polynom.tex; `lem:D2f-f` uses the bounded-derivative bound | `a5827f4` |
| B11 | `prop:pi` labelled; π exists by IVT plus MVT monotonicity; 2<π<4 | `f8e299a` |
| B12 | e^{−iMπ} = (−1)^M shown explicitly in both exponential periodicity proofs | `fda91bc` |
| B13 | `prop:sinpi` and `prop:cospi` are the same proposition, so no gap. The e^{iπ}+1=0 proof now names both results | `fe40aab`, `e66df30` |
| B14 | `prop:tan_bij` and `def:atan`; analytic proof of `thm:trig_inverse`, with the triangle moved to a remark; Planar Geometry θ = atan(y/x) for x>0 | `7ab8736` |
| B15 | "Power series:" item; cos defined via the sec partial-fraction series (no cot); D25 `2!` | `fb51d17` |
| C16 | `trig_cs` proof items in (A)–(D) order with correct headings; three `e^{\alpha\beta}` typos fixed | `a5ed256` |
| C17 | `thm:D2f_cos_sin` named "second order ODE solutions"; Volterra citations replaced; "requiring only ℝ" wording fixed | `d8fea06` |
| C18 | "angle addition formulas" and label `thm:trig_add` in harTrig, harPoly, narrowband, randseq and projection_statistics | `da6218c` |
| D20–D23 | star-algebra typo; Sanskrit *jiva/jya*; 13 closing quotes; von Neumann → `Hungary.html` | `aa279d5` |
| D25 | `\frac{x^2}{2!}` | `fb51d17` |

`make all` succeeded after each commit from B10 onward.

## Token usage

These are estimates; the session was not metered. The work ran over two context windows, and the first was summarised when it filled.

| Phase | Input tokens (cumulative, incl. cache reads) | Output tokens |
|---|---|---|
| Section A + B7–B11 (first context) | ~2.5 M | ~60 k |
| B12–D23 + this doc (second context) | ~1.5 M | ~35 k |
| **Total** | **~4 M** | **~95 k** |

Most of the input is the repeatedly re-read conversation context. File reads were kept to targeted ranges of `harTrig.tex` (about 1,840 lines).

## Speed comparison

An experienced mathematician fluent in LaTeX would need about 2–3 working days to:
- re-check 25 audit items;
- design the structural fixes (complex-domain definitions, Taylor remainder, π existence, atan);
- write and verify the LaTeX;
- trace label usage across shared chapters.

The session took about 4–5 hours of wall-clock time, most of it the user reviewing proposals and running builds. That is roughly 4–6× faster end to end. The biggest savings were cross-file searches (C18's five chapters, label-collision checks) and the numeric checks of the formulas, which caught the `thm:ltinxy` and `cor:trig_circle` errors that the audit had not listed. The decision points stayed with the user, and they caught two wrong claims (A2 array layout, B13 citation), so review time is not optional.

## Future direction

1. **Fix harPoly on its own branch:** `git stash pop`, then fix `cor:trig_circle` items 1–6. Before choosing the domain wording, run a numeric check of every closed-form sum in the chapter, since three were wrong.
2. **Run a numeric spot-check over every displayed identity in harTrig/harPoly.** A small Python script evaluating each identity at random arguments would have found most of section A and the harPoly errors mechanically. The identities can be kept as a list next to the chapter.
3. **Check the citations** against the books: D24, Rosenlicht p. 158 and A&S p. 75.
4. **Add labelled IVT and MVT statements** to the calculus appendix. `prop:pi` and `prop:tan_bij` now cite them by name only.
5. **Sweep the shared chapters for dead MacTutor `www-history…/BirthplaceMaps` links** and for wrong country targets like D23.
