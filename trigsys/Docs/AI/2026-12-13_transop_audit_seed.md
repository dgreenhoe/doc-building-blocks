# transop.tex audit — session seed

Paste the prompt below into a new Claude Code session started in `C:\dan\personal\Repos\r`.

---

Start an audit of `common/transop.tex` ("Translation and Dilation", 1,585 lines, CRLF) on a new branch.

**1. Branch**

The branch `20261213_transop_audit` already exists (created from master after the harFour merge `48a60c6`), and its first commit is this seed. Check that it is checked out; don't create another branch.

There is no stash or known fix to recover for this chapter.

**2. Audit the chapter**

- First check every displayed identity numerically, before reading the proofs. Write a short Python script that uses numerical quadrature (scipy or mpmath) at random arguments and random test functions (Gaussians, compactly supported bumps). Check:
  - the operator definitions and their normalizations (`def:opT`, `def:opD`, `def:opTrn`, `def:opDil`, `def:opS`, `def:opDalpha`, `def:opE`, `def:opM`);
  - inverses and commutation relations (`prop:opTi`, `prop:opDi`, `prop:DjTn`, `prop:DjTnfg`, `prop:DTTD`, `prop:opTD_sum`, `prop:opTDi_sum`);
  - unitarity and adjoints (`prop:TD_unitary`, `thm:TD_unitary`, `prop:opTa`, `prop:wavstrct_Ta`, `prop:wavstrct_Da`, `prop:wavstrct_BTD`);
  - the Fourier transform relations (`cor:FTD`, `cor:wavstrct_FTD`, `prop:FTDf`, `prop:Fsum_af`, `prop:vsmra_real_FT`, `prop:vsmra_real_FD`);
  - the Poisson summation formulas (`thm:psf`, `thm:ipsf`, `ilem:psf_h`, `ilem:ipsf_h`);
  - each worked example (`ex:TD_*`, `ex:psf`, `ex:legendre_polynomials`, `ex:bspline_recursion`, `ex:fs`).

  Watch the 2π / √(2π) and ω-versus-f conventions, and the √2 / √a dilation factors. One wrong factor spreads through every later result.
- Check every result against the harFour conventions now on master (merged in `48a60c6`):
  - F f(ω) = (1/√2π)∫f e^{−iωx}dx. `\fscale` = `\fscalei` = `\cft` = 1/√2π. `\Lscale` is empty.
  - Laplace is two-sided, so F f(ω) = (1/√2π)(L f)(iω).
  - `def:conv` has no scale factor.
  - `def:opFT` is defined for f ∈ L¹; any result that evaluates the integral needs f ∈ L¹.
  - `thm:opFTi` (inverse) needs f, F f ∈ L¹; equality holds a.e.
  - Only `thm:opFTa`, `cor:ft_unitary` and `thm:ft_prop` hold on L², via the Plancherel extension. transop:502 cites `cor:ft_unitary`; check that it is used as an L² statement.
  - `lem:sfixceq` (Strang-Fix) is proved from the Fourier coefficients of the periodization P = Σ_k g(x−k), with g ∈ L¹. Check that transop's PSF statements (`thm:psf`) are stated consistently, with hypotheses sufficient for the form used.
- Check that every hypothesis is stated and sufficient: L¹ versus L², continuity, decay, convergence of the sums in the PSF, and which integrals are assumed to converge. Check that each "∀x∈ℝ" holds where the formula divides by something.
- Then check proof logic, citations (labels, `\xref`/`\ifsxref` targets, theorem names) and LaTeX.
- The chapter has 473 commented lines, including a commented `\section{Poisson Summation Formulas}` at line 1008 while `sec:psf` is live. Decide which dead blocks to delete (a C item, as in the harFour audit) and check that the live PSF material sits under the right heading.
- Grep the whole repo for `\ref`/`\xref` uses of every transop label that would be undefined in some book, and for transop's own citations into chapters that a book may not include. Guard them:
  - one flag: `\ifxref{flag}{label}` or `\ifsxref{flag}{label}` (math.sty:121–122);
  - several flags: `\ifthenelse{\boolean{a}\OR\boolean{b}}{\xref{label}}{}`.
- Sort the findings into the following categories, and write them with line numbers to `trigsys/Docs/AI/2026-12-13_transop_audit.md`:
  - A: wrong statements
  - B: logical gaps
  - C: naming/labels
  - D: typos/LaTeX

  Keep a Progress table in that doc (item → commit hash), as the harFour audit did (`trigsys/Docs/AI/2026-12-08_harFour_audit.md`). Fill in each hash once I commit; don't leave rows saying "uncommitted" at merge time.
- For anything you cite from another chapter, check the target file first.

**Working pattern**

- Section A: one item at a time. Show the exact LaTeX fix; I apply it or ask you to.
- Sections B and C need structural decisions. Propose options and don't edit until I choose.
- Section D: one batch, after I approve the list.
- Re-check each item against the file before proposing anything, because I may have edited or committed in between.

**Rules**

- Don't run `make` while another build is running, because books share `common/*.aux`.
- transop is included by 2014plat, 2014punity, 2014td, A290826, abcdc, abcdsp, abctran, bsplines, games, msdframes, msdwsd and trigsys (not abcstat). Before merging, build trigsys and abcdsp, one at a time, with `make new`. Check:
  - `mainx.log` for `!` errors;
  - overfull boxes inside transop's file block in `mainx.log` (from `(../common/transop.tex` to its matching `)`);
  - undefined references and citations on transop's page range;
  - `*.ilg` for rejected entries, and "multiple encaps" conflicts whose page falls in transop's range. Compare these against a master build, because many conflicts are book-wide and pre-existing.
- Keep CRLF line endings. Edit with the Edit tool or Python in `'rb'`/`'wb'` mode, never `sed -i`.
- Write Python scripts to scratchpad `.py` files and run them with `python file.py < /dev/null`. `python - <<EOF` hung or opened the REPL in the harFour session.
- `\thmd`, `\thme`, `\structe` and similar macros write `\index` entries, so give them plain text only. `\thmd{X}` and a plain `\index{X}` on the same page cause a makeindex "multiple encaps" conflict.
- Macro arguments: `\set{x}{cond}` takes two arguments, and `\setn{…}` takes one (a plain list). `\xrefr` takes one argument. Misusing `\set` gave "Missing \right. inserted" in harFour.
- Use `[ht]` floats.
- After a reformat inside a `\thmbox`, check that the braces balance. An unbalanced `\end{array}}` gave "File ended while scanning use of \thmbox" in harPoly.
- When fixing an overfull box, keep the justification. Move a long annotation into a sentence before the `align` instead of deleting it.
- I stage and commit. End every reply that changed files with a one-line, subject-only commit message.

---

## Known noise (not caused by this branch)

- Book-wide makeindex "multiple encaps" conflicts. harFour pages carry some (Fourier Transform, Strang-Fix condition, *n*th moment).
- `def:conv` undefined in abcdsp chapters other than harFour.
- `thm:cs` undefined.
- References to labels in chapters a book does not include (see CLAUDE.md).

## Not part of this branch

- `common/harPoly.tex:1369`: a 36 pt overfull hbox in the `cor:trig_circle` proof `align*`.
- `common/sums.tex:857`: `thm:series_geometric` says r∈ℂ∖{0}. It should say r∈ℂ∖{1}.
- `common/math/graphics/triangleabcft.pdf` must be regenerated by hand after harFour A4.
- Future-direction items in the harFour audit doc (laplace.tex `def:opLT` and `thm:opLT_conv` row 2; `def:conv` for L¹; unguarded `def:conv` elsewhere in abcdsp; book-wide index encaps).
