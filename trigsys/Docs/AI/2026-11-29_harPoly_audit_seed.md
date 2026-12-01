# harPoly.tex audit — session seed

Paste the prompt below into a new Claude Code session started in `C:\dan\personal\Repos\r`.

---

Start an audit of `common/harPoly.tex` (about 1,700 lines, CRLF) on a new branch.

**1. Set up the branch and recover the stashed fix**

```
git switch master
git pull
git switch -c 20261129_harPoly
git stash list
git stash show -p stash@{0}
git stash pop stash@{0}
```

- `git stash list` should show `stash@{0}: On 20261127_harTrig: harPoly: thm:ltinxy statement fix (sum-sin bracket sign, cos/sin factor swap)`. If the index differs, use the matching one.
- `git stash show -p` previews the change: 4 lines in the `thm:ltinxy` statement, ~line 1332.
- If `git stash pop` reports a conflict, the stash is kept. Resolve the conflict, then run `git stash drop`.

The stash flips the Σsin(nx) bracket to `½cot(x/2) − cos((N−½)x)/(2sin(x/2))` in both rows and puts `sin(y)[cos bracket] + cos(y)[sin bracket]` in the second row. The matching proof fix, the sin(nx+y) expansion, is already on master (merged from `20261127_harTrig`, commit `da6218c`), so after the pop the statement and proof agree. Verify that, then I will commit it as the branch's first commit.

**2. Known errors to fix first: `cor:trig_circle` (~lines 1369–1480)**

1. Lines ~1398 and ~1452: `+ \frac{\cos…}` was copied from the old, wrong bracket. It should be `−`, as on ~1407 and ~1462. `thm:ltrigids` (~line 1205) is correct.
2. Lines ~1442–1443: sin(2θ+a) is expanded as sin2θ·Σsin + cos2θ·Σsin. It should be sin2θ·Σcos(4nMπ/N) + cos2θ·Σsin(4nMπ/N).
3. Line ~1446: the bracket pairing does not follow from the line above it.
4. Line ~1448: the denominator is `\frac{1}{2}\frac{2\xM\pi}{\xN}`. It should be `4\xM\pi`.
5. Line ~1465: `\cos\brp{\theta}` should be `\cos\brp{2\theta}`.
6. Domain: "∀M∈ℤ⁺" is false when N | M, because the first sum is then N cos θ. The squared and product rows also need N ∤ 2M.

Also: `thm:ltrigids` and `thm:ltinxy` say ∀x∈ℝ, but they divide by sin(x/2), so they need x ∉ 2πℤ.

**3. Then audit the rest of the chapter**

- Check every displayed identity numerically with a short Python script at random arguments, before reading the proofs. Three closed-form sums near `thm:ltinxy` were wrong and the earlier harTrig audit had not caught them.
- Then check proof logic, citations (labels, `\xref`/`\ifsxref` targets, theorem names), and LaTeX.
- Sort the findings into A (wrong statements), B (logical gaps), C (naming/labels) and D (typos/LaTeX). Write them to `trigsys/Docs/AI/2026-11-29_harPoly_audit.md` with line numbers.
- harTrig names and labels changed recently. Cite them as they are now:
  - `thm:trig_add` / `thm:trig_a+b`, named "angle addition formulas". `thm:trig_double` no longer exists.
  - `thm:D2f_cos_sin`, named "second order ODE solutions".
  - `def:tan`, `def:atan`, `prop:pi`.
  - `cor:trig_ceesee` for real x, `cor:trig_ceesee_C` for complex z.

**Working pattern**

- Section A: one item at a time. Show the exact LaTeX fix; I apply it or ask you to.
- Sections B and C need structural decisions. Propose options and don't edit until I choose.
- Re-check each item against the file before proposing anything.

**Rules**

- Don't run `make` while another build is running, because books share `common/*.aux`.
- harPoly is included by A290826, abcdsp, abctran, bsplines, games, msdframes, msdwsd and trigsys. Before merging, build trigsys and one other book, such as abcdsp, one at a time.
- Keep CRLF line endings. Edit with the Edit tool or Python in `'rb'`/`'wb'` mode, never `sed -i`.
- `\thmd`, `\structe` and similar macros write `\index` entries, so give them plain text only.
- Use `[ht]` floats.
- I stage and commit. End every reply that changed files with a one-line, subject-only commit message.

---

## Not part of this branch

The `abcstat` build shows undefined references: `lem:polarid`, `thm:pE_linop`, `item:est_mms_cost`, `def:Re`, `thm:mc_xAx`. None of these labels were added, removed or renamed on `20261127_harTrig`, so they predate the merge. They belong on a separate abcstat branch.
