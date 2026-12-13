# harFour.tex audit — session seed

Paste the prompt below into a new Claude Code session started in `C:\dan\personal\Repos\r`.

---

Start an audit of `common/harFour.tex` ("Fourier Transform", 1,268 lines, CRLF) on a new branch.

**1. Set up the branch**

```
git switch master
git pull
git switch -c 20261208_harFour
```

There is no stash or known fix to recover for this chapter. The first commit will be whatever we fix first.

**2. Audit the chapter**

- First check every displayed identity numerically, before reading the proofs. Write a short Python script that uses numerical quadrature (scipy or mpmath) at random arguments. Things to check:
  - the transform definition and its normalization (`def:ft`, `def:opFT`)
  - the inverse (`thm:opFTi`)
  - unitarity/Plancherel (`thm:ft_unitary`, `cor:ft_unitary`, `thm:planform`)
  - shift, conjugation and reflection (`thm:ft_shift`, `thm:ft_conj`, `thm:ft_neg`)
  - convolution (`thm:conv`)
  - real-function symmetry (`thm:FTreal`)
  - the moment and derivative lemmas (`def:Mn_ft`, `lem:har_moment`, `lem:vanish_deriv`, `lem:sfixceq`)
  - each worked example (`ex:ft_pulse`, `ex:ft_triangle`, `ex:ft_cos2`, `ex:eatau`)

  Watch the 2π / √(2π) / ω-versus-f conventions: one wrong factor spreads through every later example. In the harPoly audit, several closed-form sums were wrong and an earlier audit had missed them.
- Check that every hypothesis is stated and sufficient: L¹ versus L², continuity, decay, and which integrals are assumed to converge. Check that each "∀x∈ℝ" holds where the formula divides by something.
- Then check proof logic, citations (labels, `\xref`/`\ifsxref` targets, theorem names) and LaTeX.
- Several labels and blocks are commented out: `fig:ft_pairs`, `fig:sinc_ab`, `fig:sinc_sq`, `prop:ft_cos`, `prop:ft_sin`, `ex:coseatau`, `ex:sineatau`, `ex:cosexp`. Grep the whole repo for `\ref`/`\xref` uses of these labels, and of every live harFour label, that would be undefined in some book.
- Sort the findings into the following categories, and write them with line numbers to `trigsys/Docs/AI/2026-12-08_harFour_audit.md`:
  - A: wrong statements
  - B: logical gaps
  - C: naming/labels
  - D: typos/LaTeX

  Keep a Progress table in that doc (item → commit hash), as the harPoly audit did.
- Cite harTrig and harPoly names as they are now:
  - `thm:trig_add` / `thm:trig_a+b`, named "angle addition formulas". `thm:trig_double` no longer exists.
  - `cor:trig_ceesee` for real x, `cor:trig_ceesee_C` for complex z. `thm:eid` is "Euler's Identity".
  - harPoly: `prop:Dn_int`, `prop:Kn_sin`, and `fig:lat_T0-T3`, `fig:lat_cos0-cos3`, `fig:lat_cos^0-cos^3`.

  For anything else, check the target file before citing it.

**Working pattern**

- Section A: one item at a time. Show the exact LaTeX fix; I apply it or ask you to.
- Sections B and C need structural decisions. Propose options and don't edit until I choose.
- Section D: one batch, after I approve the list.
- Re-check each item against the file before proposing anything, because I may have edited or committed in between.

**Rules**

- Don't run `make` while another build is running, because books share `common/*.aux`.
- harFour is included by 2014punity, 2014td, A290826, abcbodc, abcdc, abcdsp, abcstat, abctran, bsplines, games, msdframes, msdwsd and trigsys. Before merging, build trigsys and abcstat (or abcdsp), one at a time, with `make new`. Check `mainx.log` for `!` errors, undefined references to harFour labels and overfull boxes, and check `*.ilg` for makeindex conflicts.
- Keep CRLF line endings. Edit with the Edit tool or Python in `'rb'`/`'wb'` mode, never `sed -i`. Write Python scripts that contain backslashes to scratchpad `.py` files, not Bash heredocs.
- `\thmd`, `\structe` and similar macros write `\index` entries, so give them plain text only. `\thmd{X}` and a plain `\index{X}` on the same page cause a makeindex "multiple encaps" conflict.
- Use `[ht]` floats.
- After a reformat inside a `\thmbox`, check that the braces balance. An unbalanced `\end{array}}` gave "File ended while scanning use of \thmbox" in harPoly.
- I stage and commit. End every reply that changed files with a one-line, subject-only commit message.

---

## Not part of this branch

Two items are left over from the harPoly audit. Each belongs on its own branch:

- `common/harPoly.tex:1369`: a 36 pt overfull hbox in the `cor:trig_circle` proof `align*`. The likely cause is the inline `\qquad\text{by \thme{angle addition formulas} \xref{thm:trig_a+b}}` added in `695f5b5`.
- `common/sums.tex:857`: `thm:series_geometric` says r∈ℂ∖{0}. It should say r∈ℂ∖{1}.
