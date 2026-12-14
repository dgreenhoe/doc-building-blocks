# pwspace.tex audit — session seed

Paste the prompt below into a new Claude Code session started in `C:\dan\personal\Repos\r`.

---

Start an audit of `common/pwspace.tex` ("Cardinal Series and Sampling", 402 lines, CRLF, no BOM).

**1. Branch**

The branch `20261214_pwspace_audit` already exists. It was created from master after the transop merge `9083bc4`, and its first commit is this seed. Check that it is checked out; don't create another branch.

**2. Where the chapter is used**

- trigsys: `\input` directly (`trigsys/main.tex:99`).
- abcdsp and abctran: through `common/sampling.tex:110`.
- abcssp and msdwsd: through `common/interpo.tex:823` (`\ifdochasnot{sampling}{\input{../common/pwspace.tex}}`). abcdsp sets both `interpo` and `sampling`, so it gets pwspace only once, through sampling.
- A290826, msdsams and msdframes have the include commented out. Confirm all of this against each `main.tex` before relying on it. Most `main.tex` files are git-ignored, so `git grep` will not find them.

External uses of pwspace labels (excluding pwspace itself):
- `def:PW`: transop:1131.
- `thm:cardinalSeries`: transop:1134 and 1147.
- `thm:t_sampling`: transop:1136.
- `thm:sampling`: sampling:63. It shares a theorem with `thm:t_sampling` (lines 122–123, two labels).
- `thm:f_sampling`: fourierf:209–210.
- `sec:cardinal`, `sec:sampling` and `fig:f_sampling` have no external uses.

**3. Audit the chapter**

- First check every displayed identity numerically, before reading the proofs. Write a short Python script that uses numerical quadrature (scipy or mpmath) at random arguments with band-limited test functions (sinc, sinc², modulated sinc), plus a non-band-limited control. Check:
  - `def:PW`'s inversion formula (40) and its normalization;
  - the cardinal series (`thm:cardinalSeries`) and the time-domain sampling theorem (`thm:t_sampling`/`thm:sampling`) at, above and below the Nyquist rate;
  - the spectrum of the sampled signal (`thm:f_sampling`, 349–371), including its 2π/τ factor and the sign of the shift;
  - the δ inner-product line (26).

  Watch the 2π and √(2π) factors, and whether σ or W is an angular frequency (rad/s) or a frequency in Hz.
- Check every result against the harFour conventions on master:
  - F f(ω) = (1/√2π)∫f e^{−iωx}dx. `\fscale` = `\fscalei` = `\cft` = 1/√2π. `\Lscale` is empty.
  - `def:opFT` is defined for f ∈ L¹; any result that evaluates the integral needs f ∈ L¹.
  - `thm:opFTi` (inverse) needs f, F f ∈ L¹; equality holds a.e.
  - Only `thm:opFTa`, `cor:ft_unitary` and `thm:ft_prop` hold on L², via the Plancherel extension.

  pwspace writes unnormalized transforms (∫ f e^{−iωt} dt, 362) and mixes x and t in the same integral (154–168, 362–364).
- Leads from the transop audit (`trigsys/Docs/AI/2026-12-13_transop_audit.md`, "Not part of this branch"):
  - `def:PW` (40) integrates ω over [−σ, σ], an angular bandwidth, but `thm:cardinalSeries` uses Hz (1/τ ≥ 2σ). transop's `ex:TD_cardinalseries` now follows the Hz convention: the integer translates of sinc form an orthonormal basis for PW_{1/2}, and (2) holds for σ ≤ ½. Pick one convention and make transop:1131–1147 agree with it.
  - pwspace:370 cites `thm:ipsf`. After the transop B1 rewrite, `thm:ipsf` is the coefficient form. The pointwise form is `cor:ipsf`, which needs f continuous, f, F ∈ L¹ and Σ|f(nτ)| < ∞. `thm:ipsf` is undefined in abcssp and msdsams (it lives in transop); guard the citation.
- Check that every hypothesis is stated and sufficient:
  - The sampled function f_d = Σ f(nτ) δ(x − nτ) (165, 363) is not in L². Line 349 asserts f_d, F_d ∈ L². Decide how to state the sampling results (for example, as a distribution, or through the PSF on the samples).
  - Check whether sums and integrals are exchanged without justification (157–168, 363–368).
  - Check the convergence of the cardinal series (in L² and uniformly) and the band-limit hypotheses.
- Then check proof logic, citations (labels, `\xref`/`\ifsxref` targets, theorem names) and LaTeX. The chapter has 63 commented lines (84–85 and 125–126 are old bandwidth hypotheses), plus three `picture` figures (about 210–300) whose labels carry the sampling-rate claims.
- Grep the whole repo for references to pwspace's labels that would be undefined in some book, and for pwspace's own citations into chapters that a book may not include (`thm:conv`, `thm:opFTi`, `thm:ipsf`, `def:dirac`, `def:fcoef`). Guard them:
  - one flag: `\ifxref{flag}{label}` (no leading space) or `\ifsxref{flag}{label}` (leading space);
  - several flags: `\ifthenelse{\boolean{a}\OR\boolean{b}}{\xref{label}}{}`.
- Sort the findings into the categories below, and write them with line numbers to `trigsys/Docs/AI/2026-12-14_pwspace_audit.md`:
  - A: wrong statements;
  - B: logical gaps;
  - C: naming/labels;
  - D: typos/LaTeX.

  Keep a Progress table in that doc (item → commit hash), as the transop audit did. Fill in each hash once I commit; don't leave rows saying "uncommitted" at merge time.
- For anything you cite from another chapter, check the target file first.

**Working pattern**

- Section A: one item at a time. Show the exact LaTeX fix; I apply it or ask you to.
- Sections B and C need structural decisions. Propose options and don't edit until I choose.
- Section D: one batch, after I approve the list.
- Re-check each item against the file before proposing anything, because I may have edited or committed in between.

**Rules**

- Don't run `make` while another build is running, because books share `common/*.aux`. If a `make`/`xelatex` process is already running, wait; don't stop it.
- Before merging, build trigsys and then abcdsp, one at a time, with `make new`. Check:
  - `mainx.log` for `!` errors;
  - overfull boxes inside pwspace's file block in `mainx.log` (from `(../common/pwspace.tex` to its matching `)`);
  - undefined references and citations on pwspace's page range, and on transop's (because of the transop:1131–1147 changes);
  - `*.ilg` for rejected entries, and for "multiple encaps" conflicts whose page falls in pwspace's range.
  - Baseline from the transop merge: 67 multiple encaps in trigsys and 47 in abcdsp, none on pwspace's pages expected. Map each conflict's `mainx.idx` line to its page to tell whether it is in range.
- Keep CRLF line endings. Edit with the Edit tool or Python in `'rb'`/`'wb'` mode, never `sed -i`. Note that `grep -c $'\r$'` in Git Bash reports 0 for CRLF files, so count `b'\r\n'` in Python instead.
- Write Python scripts to scratchpad `.py` files and run them with `python file.py < /dev/null`. `python - <<EOF` hangs or opens the REPL.
- `\thmd`, `\thme`, `\structe`, `\ope`, `\opd`, `\fncte` and similar macros write `\index` entries, so give them plain text only. Two of them indexing the same term on the same page, or one of them beside a plain `\index{X}`, cause a makeindex "multiple encaps" conflict.
- Macro arguments: `\set{x}{cond}` takes two arguments, and `\setn{…}` takes one (a plain list). `\xrefr` takes one argument.
- Use `[ht]` floats.
- After a reformat inside a `\thmbox`, check that the braces balance.
- In `\brs{…}`, `\brp{…}` and similar delimiter macros, the argument must not span an `align` row break (`\\&`). Use `\left[ … \right.` / `\left. … \right]` across rows instead. This caused "Missing } inserted" in harPoly.
- When fixing an overfull box, keep the justification. Move a long annotation into a sentence before the `align` instead of deleting it.
- I stage and commit. End every reply that changed files with a one-line, subject-only commit message.

---

## Known noise (not caused by this branch)

- Book-wide makeindex "multiple encaps" conflicts. transop pages carry two that were left on purpose: "translation operator" (`\opd` in `def:opT` and `\fncte` in `prop:opT_periodic`) and "sampling operator" (`\opd` in `def:opS` and `\ope` in `cor:psf`).
- References to labels in chapters a book does not include (see CLAUDE.md).

## Not part of this branch

- The PSF/IPSF callers that should cite `cor:psf`/`cor:ipsf` and meet their hypotheses: partuni 91 and 106; wavelets_partuni 137, 163 and 178; wavseq 453–503; isi 382, 1075 and 1716; pwrspec 145; fourierf 359 and 391. pwspace:370 is part of this branch.
- `mra.tex:260`: T^{−n}DʲTᵏ = DʲT^{k−2n} holds only for j = 1. The correct form is k − 2ʲn.
- `fs.tex`: `def:opFS` (71) has domain {0}, and the `thm:opFSi` proof claims convergence everywhere (Carleson gives a.e.).
- `wavelets_partuni.tex:168–171`: continuity of the periodization.
- `pwrspec.tex:336`: apply `prop:Fsum_af` to finitely supported sequences, then extend by density.
