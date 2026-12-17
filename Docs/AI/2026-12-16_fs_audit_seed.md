# fs.tex audit — session seed

Paste the prompt below into a new Claude Code session started in `C:\dan\personal\Repos\r`.

---

Start an audit of `common/fs.tex` ("Fourier Series", 289 lines, CRLF, no BOM, 32 commented lines).

**1. Branch**

I create the branch (suggested name: `20261216_fs_audit`) from master after the pwspace merge. Check that it is checked out and contains `b9d5d74`; don't create another branch.

**2. Where the chapter is used**

Included through `\ifDocHasCommonInclude{fs}` in trigsys (`main.tex:101`), abcdsp (151), abctran (116), msdwsd (207), bsplines (125), msdframes (143) and A290826 (164). `games` sets `\dochas{fs}` but has no include line for it. Confirm this against each `main.tex`; most are git-ignored, so `git grep` will not find them.

Flags that matter for the guards in fs:

| Flag | Set in | Not set in |
|---|---|---|
| `operator` | trigsys, abctran, msdwsd, bsplines, msdframes, A290826 | abcdsp |
| `vsinprod` | msdframes | the other six |
| `harPoly`, `harFour`, `transop` | all seven | |
| `delta` | none | all seven |

External uses of fs labels:
- `thm:opFSi`: transop:1000 (guarded by `fs`) and 1163 (inside `\ifdochas{fs}`); wavelets_partuni:145 and 216 (unguarded; only msdwsd includes it, and msdwsd has fs); analyses:329 and operator:2876 (guarded by `harPoly`, see C below); mra:37 (commented); wavelets/wavstrct:42.
- `thm:opFSc`: pwspace:90 (guarded by `fs`); wavelets/ortho:238.
- `def:opFS`: symbols:210 (guarded by `fs`).
- `def:fs`: wavelets/compactp:92 and 277. `def:fs` is also defined in archive.tex and fourierf.tex; check that no book includes either one together with fs.
- `chp:fs`, `app:fs`, `thm:opFSa`, `cor:fs_unitary`, `cor:fs_prop`: no external uses found.

The search covered the top level of `common/`, `common/wavelets`, `common/dsp`, `common/math` and each project's `main.tex` and `front.tex`. It did not cover the other subfolders.

**3. Audit the chapter**

- First check every displayed identity numerically, before reading the proofs. Write a short Python script (scipy or mpmath) with τ-periodic test functions: a trigonometric polynomial, a smooth non-polynomial such as e^{cos(2πx/τ)}, a complex one without symmetry, and a discontinuous one (sawtooth or square wave) as the control for pointwise convergence. Use at least two values of τ other than 1 and 2π. Check:
  - `def:opFS` and `thm:opFSi` as an inverse pair, including the 1/√τ on each side;
  - `thm:opFSa`: ⟨F̂f, y⟩ over ℤ against ⟨f, F̂⁻¹y⟩ over [0, τ];
  - Parseval and Plancherel in `cor:fs_prop`, with the norm taken over one period;
  - orthonormality in `thm:opFSc` on [0, τ], and on a shifted interval such as [−τ/2, τ/2];
  - what the series converges to at a jump, and at the endpoints 0 and τ.
- Conventions on master:
  - `\fsscale` = `\fsscalei` = 1/√τ (`math.sty:1388–1389`). `\opFS` = F̂; `\opFT` = F̃ is the Fourier transform, with `\fscale` = `\fscalei` = 1/√2π.
  - `\Dn` (harPoly `def:Dn`) already contains the factor 1/τ.
  - `\spLLR` is L²(ℝ) and `\spLLab{a}{b}` is L² of the open interval (a, b).
- Leads. The first two come from the transop and pwspace audits; the rest are from one reading of the file, without numerical checks. Verify each before recording it.
  - **`def:opFS` (74–79), domain.** The set {f ∈ L²(ℝ) : f is τ-periodic} is {0}. The natural domain is L² over one period. `\spLLab{0}{\tau}` already exists; a separate symbol for τ-periodic functions is the alternative. This choice drives `thm:opFSa`, `cor:fs_prop` and `thm:opFSc`, so settle it first.
  - **`thm:opFSi` (88–193), convergence.** 102–107 state Luzin's conjecture and Carleson's theorem as pointwise convergence. Carleson (1966) gives convergence almost everywhere for L². The theorem itself doesn't say in what sense its series converges (L² norm, a.e., or everywhere).
  - **`thm:opFSi`, proof.** The text says it is "by no means a real proof". An L² proof needs only orthonormality and completeness of the exponentials, so it could rest on a proved `thm:opFSc`. Offer options: replace the delta argument, or keep it, labelled formal, after a real proof (which is what pwspace B2 did).
  - **Proof details (143–192).**
    - 145 uses x both as the integration variable and as the free variable.
    - 156 writes lim D_N(x) where the argument is x − u.
    - 169 ends the first chain with `\opI \Fx(n)`; it should be I f(x).
    - 181 exchanges Σ and ∫ without justification.
    - 182–187 divide by k − n at k = n and then use l'Hôpital; treating k = n separately is simpler.
  - **`thm:opFSa` (196–221).** The last inner product (219) is over ℝ; it should be over one period. 210 exchanges ∫ and Σ, which needs an argument (finitely supported sequences, then density).
  - **`cor:fs_prop` (261), ranges.** It gives R(F̂) = R(F̂⁻¹) = L²(ℝ). F̂ maps onto ℓ² and F̂⁻¹ maps onto L² of one period, so the two ranges are different spaces.
  - **`cor:fs_prop` and `cor:fs_unitary`, the cited theorem.** `thm:unitary_prop` (operator.tex) is stated for an operator on a single Hilbert space H, but F̂ maps between two different spaces. Check that the citation covers this.
  - **`thm:opFSc` (279–289).** It has no proof. It says "all functions with support in [0, τ]" without requiring L², and the exponentials themselves are not supported there. The proof of `thm:cardinalSeries` in pwspace applies it to L²(−σ, σ), so state it for L² of any interval of length τ, then check pwspace:90 against the new wording.
  - **Circularity.** If `thm:opFSi` is proved from `thm:opFSc`, the proof of `thm:opFSc` must not use `thm:opFSi`. The order of the sections may have to change.
  - **Introduction (60–63).** A Fourier series is called "simply a complex trigonometric polynomial", but a polynomial has finitely many terms.
  - **History (12–22).** The quotation is sourced to January 1812 documents, while the text attaches it to the 1807 paper. Check whether the quoted report was about the 1807 memoir or a later prize submission, and who sat on the committee. Use the cited sources; mark anything you can't check as unverified.
  - **Typos.** 102 "Nokolai" → "Nikolai". 230 "Plancheral's" → "Plancherel's". 29–30 "l`auteur", "n`est" use a backtick for an apostrophe. 32 "cot\'e" → "c\^ot\'e", unless it follows the original spelling.
- Guards and callers:
  - analyses:329 and operator:2876 guard `thm:opFSi` with `harPoly`, but the label is in fs.tex.
  - operator:2876 cites `thm:opFSi` for the inverse Fourier *transform*. The right target is probably harFour's `thm:opFTi`, guarded by `harFour`.
  - `def:inprod` is defined in both `vsinprod.tex` and `operator.tex`. fs guards it with `vsinprod` (212, 215), so the reference drops out in the books that set only `operator`.
  - For every caller of `thm:opFSi`, check that it still follows after the convergence statement is corrected: transop:1000 and 1163, wavelets_partuni:145 and 216.
  - Guard with `\ifxref{flag}{label}` (no leading space) or `\ifsxref{flag}{label}` (leading space). Check that the flag matches the file that defines the label.
- Check that every hypothesis is stated and sufficient, then check proof logic, citations and LaTeX. For anything you cite from another chapter, check the target file first.
- Sort the findings into the categories below, and write them with line numbers to `Docs/AI/<today's date>_fs_audit.md`:
  - A: wrong statements;
  - B: logical gaps;
  - C: naming/labels;
  - D: typos/LaTeX.

  Keep a Progress table in that doc (item → commit hash). Fill in each hash once I commit.

**Working pattern**

- Section A: one item at a time. Show the exact LaTeX fix; I apply it or ask you to.
- Sections B and C need structural decisions. Propose options and don't edit until I choose. Show the LaTeX for the option you recommend, so I can see what I'm choosing.
- Section D: one batch, after I approve the list.
- Re-check each item against the file before proposing anything, because I may have edited or committed in between.

**Rules**

- Don't run `make` while another build is running, because books share `common/*.aux`. If a `make`/`xelatex` process is already running, wait; don't stop it.
- Before merging, build trigsys and then abcdsp, one at a time, with `make new`. I can run the root `make all` for the other books. Check:
  - `mainx.log` for `!` errors;
  - overfull boxes inside fs's file block in `mainx.log` (from `(../common/fs.tex` to its matching `)`), and inside the block of every other file you edited;
  - undefined references and citations on those pages;
  - `*.ilg` for rejected entries and "multiple encaps" conflicts. makeindex reports these as `input = mainx.idx, line = N`; look up that line of `mainx.idx` to get the page.
- Baseline from the pwspace branch (2026-12-16): no `!` errors, and no overfull boxes or undefined references in fs's block in any of the seven books. Multiple encaps: 67 in trigsys and 47 in abcdsp, none on fs's pages (trigsys 79–84, abcdsp 159–162).
- Keep CRLF line endings. Edit with the Edit tool or Python in `'rb'`/`'wb'` mode, never `sed -i`. Count `b'\r\n'` in Python to check.
- Write Python scripts to scratchpad `.py` files and run them with `python file.py < /dev/null`. `python -` hangs or opens the REPL.
- Don't `grep -r` from the repo root; it takes more than two minutes. Search `*/main.tex`, `common/*.tex` and named subfolders.
- The `proof` environment takes no optional argument: `\begin{proof}[…]` prints the brackets. Put a title in the first sentence. Leave a blank line between two consecutive proofs.
- `\thmd`, `\thme`, `\structe`, `\ope`, `\opd`, `\fncte` and similar macros write `\index` entries, so give them plain text only. Two of them indexing the same term on the same page can cause a "multiple encaps" conflict.
- `\set{x}{cond}` takes two arguments, and `\setn{…}` takes one. `\xrefr` takes one.
- In `\brs{…}`, `\brp{…}` and similar macros, the argument must not span an `align` row break. Use `\left[ … \right.` / `\left. … \right]` across rows.
- When fixing an overfull box, keep the justification; move a long annotation into a sentence before the `align`.
- Use `[ht]` floats.
- I stage and commit. End every reply that changed files with a one-line, subject-only commit message.

---

## Known noise (not caused by this branch)

- References to labels in chapters a book does not include (see CLAUDE.md).
- abcssp: a 7.28pt overfull box reported "while \output is active", 156 times across the book.

## Not part of this branch

- `sampling.tex`: check its text against the angular-bandwidth convention that pwspace now uses.
- The PSF/IPSF callers that should cite `cor:psf`/`cor:ipsf` and meet their hypotheses: partuni 91 and 106; wavelets_partuni 137, 163 and 178; wavseq 453–503; isi 382, 1075 and 1716; pwrspec 145; fourierf 359 and 391.
- `mra.tex:260`: T^{−n}DʲTᵏ = DʲT^{k−2n} holds only for j = 1. The correct form is k − 2ʲn.
- `wavelets_partuni.tex:168–171`: continuity of the periodization.
- `pwrspec.tex:336`: apply `prop:Fsum_af` to finitely supported sequences, then extend by density.
- pwspace citations still to check against the sources: the Higgins (1996) p. 52 "Definition 6.15" locator on `thm:cardinalSeries`, and the Nyquist (1928) sentence in the `thm:t_sampling` footnote.
