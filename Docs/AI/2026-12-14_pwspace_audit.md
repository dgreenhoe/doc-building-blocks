# pwspace.tex audit — 2026-12-14

This audits `common/pwspace.tex` (402 lines, CRLF, 63 commented lines) on branch `20261214_pwspace_audit`. Line numbers in sections A–D refer to the file at `144b263`, where it is unchanged from master `9083bc4`. Sections A–D record the findings and options as first written; the Progress table records what was decided and done, with line numbers as they were at the time.

Categories (as in the transop audit):
- **A**: a displayed statement, equation or hypothesis that is false as written. This includes equations inside proofs and missing domain restrictions.
- **B**: a proof step that is unjustified, or a proof or framework that needs restructuring (needs your decision).
- **C**: naming, labels, cross-references and the index.
- **D**: typos and LaTeX problems where the surrounding lines show what was intended.

## Progress

| Item | Status | Change |
|---|---|---|
| A1 | `bf5181e` | `thm:t_sampling`: the cardinal series now runs over n ∈ ℤ. |
| A5 | `bf5181e` | `def:PW`: added `\fscalei` in front of the integral, so that F = F f. Applied together with B2 because the B2 proof uses this normalization. |
| A6 | `bf5181e` | `thm:cardinalSeries`: "1/τ ≥ 2σ" is now τ = π/σ, and the sequence is normalized by 1/√τ (both are in the text of B1 (a)). |
| B1 | `bf5181e` | Option (a), angular. `thm:t_sampling` needs 0 < τ ≤ π/σ. The figure uses ω, ±σ and ticks 2πk/τ, with sample rates 2π/τ = 3σ, 2σ, σ. The prose uses σ and τ (D5 included). transop `ex:TD_cardinalseries`: PW_{1/2} → PW_π and σ ≤ ½ → σ ≤ π. |
| B2 | `bf5181e` | Fourier-series proofs added for `thm:cardinalSeries` (which had no proof) and `thm:t_sampling`. Decision: keep the delta-function proof for now. It follows the new proof, with an added opening sentence ("This is an alternative proof, …") and its text otherwise unchanged. Its remaining errors were fixed under A8 + A9. |
| C2 | `bf5181e` | `pwspace` was already declared (switches.sty:117) but no book set it. `\dochas{pwspace}` added to the main.tex of trigsys, abcdsp, abctran, abcssp and msdwsd (all git-ignored), and the four transop guards changed from `interpo` to `pwspace`. |
| B3 + A2 + A3 + A4 | `1fda495` | `thm:f_sampling` now assumes what `cor:ipsf` needs (f continuous, f, F f ∈ L¹, Σ\|f(nτ)\| < ∞), instead of f_d, F_d ∈ L² (A4). F_d is defined as (1/√2π) Σ f(nτ) e^{−iωnτ}, the factor is 1/τ (A2), equality holds a.e., and the ш(x) term is gone (A3). The delta steps stay in the proof as the formal reason for the definition. The last step cites `cor:ipsf` (guarded by `transop`) instead of `thm:ipsf`. |
| A8 + A9 | `1fda495` | Kept delta proof of `thm:t_sampling` corrected and labelled formal. F s = τ/√2π on \|ω\| ≤ π/τ (A8). The stray translation operator and the undefined W and T are gone, and F f = √2π·F_d·F s is now derived from σ ≤ π/τ (A9). x and t are no longer mixed. The "orthonormal: see hardy1941" item was dropped: the sequence without 1/√τ is not orthonormal, and `thm:cardinalSeries` now has its own proof and cites hardy1941. Checked numerically at τ = π/σ and 0.6π/σ (errors ≤ 3e-7). |
| C1 (part) | `1fda495` | Within the two rewritten proofs: `thm:opFTi` citation replaced by `def:PW`; `thm:conv`, `def:conv`, `cor:ipsf` guarded by `harFour`, `convolution`, `transop`; `def:dirac` guard changed from `relation` to `delta`. |
| C1 (rest) | `03ff93b` | Intro: `\ifxref{relation}{def:dirac}` → `\ifsxref{delta}{def:dirac}`. This closes C1. |
| A7 | `03ff93b` | Intro: the coefficients are now "proportional to" the samples, with the value √τ f(nτ) in the orthonormal basis of `thm:cardinalSeries`. The δ pairing now represents "the samples" instead of "the coefficients". |
| D1, D2, D4, D7 | `7ab26dd` | D1: `\dt` → `\dx` in the intro δ pairing. D2: comma after `\citePp{shannon1949}{11}`. D4: "consists of the functions with". D7: "every function f ∈ H". D3, D5, D8 and D9 were resolved by B1–B3, A8 and A9. |
| D6 | `b9d5d74` | `thm:t_sampling` footnote: history now lists E. T. Whittaker (1915), Kotelnikov (1933), J. M. Whittaker (1935) and Shannon (1948, 1949), with Nyquist (1928) credited for the related signaling rate. "(DSP?)" is gone. The Nyquist sentence has not been checked against the 1928 paper. This closes section D. |
| C3 | `b9d5d74` | distorted_frequency:427: the citation of `thm:f_sampling` is now inside `\ifdochas{pwspace}{…}`, so it drops out in abcdc, which does not include pwspace. abcdc was rebuilt afterwards (see the builds section). fourierf:209–210 left as is (no book includes it). |
| C5 | `b9d5d74` | 34 dead commented lines deleted from pwspace, plus the trailing `%:\\` on the "interpolation techniques" line. Kept: the figure's `\graphpaper` and tick-label comments. |
| B4, C4 | declined | Figure caption, theorem names and index entries are left as they are. The "Paley-Wiener" multiple-encaps conflict (C4) therefore stays, and so does the unverified Higgins (1996) locator. |

## Pre-merge builds (2026-12-16, all items applied)

`make new` was run in trigsys and then in abcdsp, one after the other. Both builds finished with exit code 0.

| Check | trigsys (pwspace pp. 74–78, transop pp. 59–73) | abcdsp (pwspace pp. 3–7, transop pp. 65–79) |
|---|---|---|
| `!` errors in `mainx.log` | none | none |
| Overfull boxes in pwspace's and transop's file blocks | none | none |
| Undefined references or citations on pwspace's and transop's pages | none | none |
| `.ilg` rejected entries | 0 (all three indices) | 0 (all three indices) |
| Multiple encaps, whole book | 67 (same as the transop merge) | 47 (same as the transop merge) |
| Multiple encaps on pwspace's pages | 1 (p. 74) | 1 (p. 3) |
| Multiple encaps on transop's pages | 2 terms (pp. 60, 70) | 2 terms (pp. 66, 76) |

- The conflict on pwspace's pages is "Paley-Wiener": plain in the intro and bold in `def:PW` (C4, declined). Both macros were already in master.
- The two on transop's pages are "translation operator" and "sampling operator", which the transop audit left on purpose.
- C5 changed nothing in the text of trigsys.pdf except the date stamp.

The other books were built the same evening, after the last edit to a source file. The root `make all` then found every book up to date. The logs of the books affected by this branch show:

| Book | `!` errors | pwspace, transop and distorted_frequency blocks |
|---|---|---|
| abctran, msdwsd | none | no overfull boxes, no undefined references |
| A290826, bsplines, msdframes (transop only) | none | no overfull boxes, no undefined references |
| abcssp (pwspace only) | none | no undefined references; three 7.28pt overfull boxes from page output, which occur 156 times across the book |
| abcdc (transop, distorted_frequency) | none | no overfull boxes; three undefined references (`sec:whiten`, `sec:d-whiten`, `sec:est_mms`) to chapters it does not include. `thm:f_sampling` is no longer among them. |

## Where the chapter is used

Each `main.tex` was checked directly (most are git-ignored).

| Book | Route | Flags that matter here |
|---|---|---|
| trigsys | `\input` at main.tex:99 (unconditional) | harFour, transop, convolution; **no** interpo, sampling, delta, relation, frames |
| abcdsp | `common/sampling.tex:110` | harFour, transop, interpo, sampling; **no** convolution, delta, relation, frames |
| abctran | `common/sampling.tex:110` | harFour, transop, convolution, frames, sampling; **no** interpo, delta, relation |
| abcssp | `common/interpo.tex:823` | interpo only; **no** harFour, transop, convolution, delta, relation, frames |
| msdwsd | `common/interpo.tex:823` | harFour, transop, convolution, frames, interpo; **no** delta, relation (commented) |

Not included in: A290826 (`%\dochas{interpo}`), msdsams (`%\dochas{interpo}`), msdframes (`%\input` at 136), bsplines (no interpo flag), abcdsp's commented `%\ifDocHasCommonInclude{pwspace}` (153). abcdsp gets pwspace once, through sampling.

External uses of pwspace labels:
- `def:PW`: transop:1131 (`\ifsxref{interpo}`).
- `thm:cardinalSeries`: transop:1134 (`\ifsxref{interpo}`) and 1147 (inside `\ifdochas{interpo}`).
- `thm:t_sampling`: transop:1136 (`\ifsxref{interpo}`).
- `thm:sampling`: sampling:63.
- `thm:f_sampling`: fourierf:209–210 (fourierf.tex is included by **no** book), and **distorted_frequency:427** (not in the seed; abcdc includes it, and abcdc does not include pwspace).
- `sec:cardinal`, `sec:sampling`, `fig:f_sampling`: none (transop:1139 has `sec:cardinal` only in a comment).

## Method

The script `pw_check.py` (scratch, not kept) used scipy `quad` and direct summation at random arguments. The harFour transform is F f(ω) = (1/√2π)∫f e^{−iωx}dx.

Test functions:
- sinc(ax) with a = 2 (band [−2, 2], angular);
- sinc²(ax/2) (band [−2, 2], triangular spectrum);
- e^{i x/2} sinc²(ax/2) (band [−1.5, 2.5], complex, not symmetric);
- a Gaussian as the non-band-limited control.

The closed-form transforms of the test functions agree with quadrature to 3e-6.

Results:

| Check | Result |
|---|---|
| (40) with F = F f | fails (errors 5e-3 to 1.5) |
| (40) with F = (1/√2π) F f | passes (≤ 1e-16) |
| ⟨s_n, s_m⟩, s_n(x) = sinc(π(x − nτ)/τ), τ = 0.5, 1, 2 | = τ δ_{nm}: orthogonal, norm √τ |
| ⟨f, s_n⟩ for f ∈ PW_{π/τ} | = τ f(nτ), not f(nτ) |
| Cardinal series Σ_{n∈ℤ}, τ = π/σ (critical) | passes (≤ 2e-16) |
| Σ_{n∈ℤ}, τ = 0.7π/σ and τ = 1/(2σ) | passes (≤ 6e-16) |
| Σ_{n∈ℤ}, τ = 1.3π/σ (under-sampled) | fails (4e-2, 8e-2), as it should |
| Σ_{n=1}^{∞} (as written at 134), any τ | fails (0.1 to 1.1) |
| Gaussian control, τ = 1 | fails (3e-4), as it should. At τ = 0.5 the Gaussian is band-limited to 2.7e-11, so that case is too weak to count as a control. |
| (1/√2π) Σ f(nτ) e^{−iωnτ} = (1/τ) Σ_k F f(ω − 2πk/τ), τ = 0.6, 1.7 | passes (≤ 2e-10), all three test functions |
| Same, with 2π/τ (as at 356) | fails (0.1 to 6.5) |
| Unnormalized ∫f e^{−iωx}dx (as at 362) with 2π/τ | fails; with 1/τ passes |
| Σ F(ω + 2πk/τ) vs Σ F(ω − 2πk/τ) | identical (shift sign is immaterial) |

The δ line (26) is the definition of the δ pairing for continuous f; it was not tested numerically.

## A — False statements and equations

**A1. `thm:t_sampling` (134): the cardinal series runs over n = 1…∞.** It must run over n ∈ ℤ. Numerically the n ≥ 1 sum misses f(x) by 0.1 to 1.1 at every rate. This is the same slip as transop A10. The fix does not depend on the B1 convention:
```latex
  \ff(x) = \mcom{\ds\sum_{n\in\Z} \ff(n\tau) \frac{\sin\brs{\frac{\pi}{\tau}(x-n\tau)}}{\frac{\pi}{\tau}(x-n\tau)}}
```

**A2. `thm:f_sampling` (356, 368, 371): the factor is 1/τ, not 2π/τ.** It is 1/τ under the harFour normalization and also under the unnormalized transform used at 362 (see Method). This agrees with `cor:ipsf` (transop), which gives Σ F(ω − 2πn/τ) = (τ/√2π) Σ f(nτ) e^{−iωnτ}. It also agrees with the prose at 202–204 ("scaled by 1/T"), the figure (A/τ), and the only live caller, distorted_frequency:427 (1/T, in Hz). The proof's definition (362) also needs `\fscale` to match harFour `def:opFT`. The full rewrite of the statement and proof is under B3, which settles the hypotheses as well.

**A3. `thm:f_sampling` (354): f(x)ш(x) ≠ f(x)Σ_n δ(x − nτ).** `def` (198) defines ш(x) = Σ δ(x − n), which has period 1. In fact Σ δ(x − nτ) = (1/τ) ш(x/τ). The middle term is wrong unless τ = 1. Fix: drop the middle term, or write (1/τ)ш(x/τ).

**A4. `thm:f_sampling` (349): "f_d ∈ L²(ℝ) and F_d ∈ L²(ℝ)" is false.** f_d is a sum of point masses, not a function. F_d is (2π/τ)-periodic, so it is not in L²(ℝ) unless it is 0. The hypothesis also says nothing to make Σ f(nτ) e^{−iωnτ} converge. The replacement hypotheses depend on B3.

**A5. `def:PW` (40–41): F in (40) is not the Fourier transform of f.** Under harFour, (40) holds with F = (1/√2π) F f (Method). The parenthetical at 41 calls F "the Fourier transform", which is off by √2π. Fix: put `\fscalei` in front of the integral in (40), so that F = F f, which matches `thm:opFTi`. Membership in PW^p_σ is unchanged, because a scalar factor does not matter.

**A6. `thm:cardinalSeries` (87–95): neither "orthonormal" nor "≥" holds.**
- ⟨s_n, s_m⟩ = τ δ_{nm} (Method). The sequence is orthogonal (as the intro at 13 says), and it is orthonormal only when τ = 1. The normalized sequence is τ^{−1/2} s_n.
- s_n has band [−π/τ, π/τ]. If π/τ > σ (strict oversampling), then s_n ∉ PW²_σ, so the sequence cannot be a basis *for PW²_σ*: it is a basis for the larger space PW²_{π/τ}. The basis claim needs equality. The reconstruction theorem (`thm:t_sampling`) may keep an inequality.
- Under the angular convention of (40) and the Paley–Wiener theorem, equality means τ = π/σ, not 1/τ = 2σ. See B1.

**A7. Intro (20–22, 26): the cardinal-series coefficients are τ f(nτ), not f(nτ).** For f ∈ PW_{π/τ}, ⟨f, s_n⟩ = τ f(nτ) (Method), and in the orthonormal basis ⟨f, τ^{−1/2} s_n⟩ = √τ f(nτ). They are proportional to the samples, and equal to them only when τ = 1. Line 26 is a δ pairing ⟨f, δ(· − nτ)⟩ = f(nτ), which is not one of these coefficients. Fix: say "proportional to samples" and give √τ f(nτ). Also see D1.

**A8. Proof of `thm:t_sampling` (140–146): the transform of s is wrong.** It reads "F s(ω) = τ for |f| ≤ 1/(2τ)". Under harFour, F s(ω) = τ/√2π for |ω| ≤ π/τ, and 0 otherwise. The B2 rewrite removes this.

**A9. Proof of `thm:t_sampling` (157–174): the conclusion carries an extra factor.** `\opT` (the translation operator macro, math.sty:1288) stands for the scalar T throughout. The proof therefore ends with f(x) = T Σ f(nτ) s_n(x), which contradicts the statement unless T = 1. Line 157 also needs F = T·F_d·F s, which holds only if the replicas do not overlap on the passband. "W ≤ 1/(2T)" uses W and T, which are never defined. The B2 rewrite removes this.

## B — Proof logic and framework (decision needed)

**B1. Angular frequency or Hz: pick one convention for the chapter, the figure and transop.**
- (40) integrates ω over [−σ, σ], so σ is angular.
- The Paley–Wiener theorem (64), |f(z)| ≤ C e^{σ|z|}, is angular, and so are all six sources cited at 49–55 (Boas, Katznelson, Zygmund, Yosida, Rudin 19.3, Young). Check: |sinc(a·iy)| = sinh(ay)/(ay) ≤ e^{a|y|}, so sinc(ax) has type a, which is its angular band edge.
- `thm:cardinalSeries` (89) and `thm:t_sampling` (131) use "1/τ ≥ 2σ", which is the Hz form. Under the angular convention this condition is sufficient but 2π times too strict: the sharp condition is τ ≤ π/σ.
- The figure (209–343), the prose at 202–204 and 396–397, and distorted_frequency:427 all use Hz with a bandwidth W.
- transop `ex:TD_cardinalseries` (1141–1142) uses Hz: an orthonormal basis for PW_{1/2}, with (2) for σ ≤ ½.

Options:
- **(a) Angular (recommended).** This keeps (40) and the PW theorem as the cited literature has them.
  - `thm:cardinalSeries`: τ = π/σ ⟹ {τ^{−1/2} s_n} is an orthonormal basis for PW²_σ.
  - `thm:t_sampling`: τ ≤ π/σ.
  - Figure: relabel the axis ω, the band edge ±σ, and the ticks 2πk/τ, with sample rates 2π/τ = 3σ, 2σ and σ. Alternatively, keep the Hz figure and add one sentence that sets W = σ/2π.
  - Prose 202–204 and 396–397: use σ and τ.
  - transop 1141–1142: PW_{1/2} → PW_π, and σ ≤ ½ → σ ≤ π. With τ = 1, sinc(πx) has angular band π, and its translates are orthonormal.
- **(b) Hz.**
  - (40): integrate over [−2πσ, 2πσ].
  - (64): change the bound to e^{2πσ|z|}, which departs from every cited source.
  - `thm:cardinalSeries`: 1/τ = 2σ, normalized by τ^{−1/2}.
  - `thm:t_sampling`: 1/τ ≥ 2σ (as now).
  - transop and the figure stay as they are.

**B2. Proof of `thm:t_sampling` (138–177) needs restructuring.**
- The enumerate proves "orthonormal" (by citing hardy1941 only) and "basis". That is the content of `thm:cardinalSeries`, which has no proof of its own.
- The basis argument passes through f_d (a distribution, A4). It cites:
  - `thm:conv` (harFour:405), which needs f, g ∈ L¹, while sinc ∉ L¹;
  - `def:conv`;
  - `thm:opFTi`, which needs f, F f ∈ L¹, and a PW² function need not be in L¹.
- The interchange of Σ and ∫ at 168 is not justified. The proof also mixes x and t (154–168).
- Its equations are wrong (A8, A9).

Options:
- **(a) Fourier-series proof, no distributions (recommended).** Take τ ≤ π/σ (B1 (a)), and extend F by zero to [−π/τ, π/τ].
  1. {√(τ/2π) e^{−inτω}} is an orthonormal basis of L²(−π/τ, π/τ). By (40) (with A5's `\fscalei`), the coefficient of F on the nth element is √(τ/2π)·√(2π)·f(nτ) = √τ f(nτ).
  2. Apply (40) to the L²-convergent expansion. The map F ↦ f(x) is the inner product with the bounded vector e^{−ixω}, so it can be applied term by term. The nth term gives f(nτ) s_n(x).
  3. This gives pointwise convergence for every x. Uniform convergence follows by Cauchy–Schwarz, because Σ_n |s_n(x)|² = 1 and Σ|f(nτ)|² = ‖f‖²/τ (Parseval).
  4. The same argument at τ = π/σ proves `thm:cardinalSeries`: F ↦ (√τ f(nτ))_n is unitary from PW²_σ onto ℓ², and its preimages are the τ^{−1/2} s_n.

  This drops the citations of `thm:conv`, `def:conv`, `thm:opFTi` and `thm:f_sampling`. That removes four of the guard problems in C1 and the `\opT`, W and T slips. It cites harFour's Fourier-series results (or fs.tex `thm:opFSi`, guarded), which I will check when drafting.
- **(b) Keep the distributional route.** State it in tempered distributions and cite a distributional convolution theorem. The repository has no such theorem, so this adds a framework.
- **(c) Cite only.** Replace the proof with citations (higgins1996 Ch. 6, young2001 pp. 90–91).

**B3. `thm:f_sampling` (346–373): state it without f_d ∈ L².**
- The theorem is the IPSF in disguise. The proof's step 365→368 is exactly `cor:ipsf`, and `cor:ipsf` needs f continuous, f, F f ∈ L¹ and Σ|f(nτ)| < ∞. sinc fails both summability conditions, so this result cannot carry the general PW² sampling theorem. B2 (a) does not need it.
- The interchange of Σ and ∫ at 363–364 is not justified.
- The citation at 370 points to `thm:ipsf`, which after the transop B1 rewrite is the coefficient form. The pointwise form is `cor:ipsf`.

Options:
- **(a) Recommended: define F_d as the DTFT of the samples.** Write F_d(ω) ≜ \fscale Σ f(nτ) e^{−iωnτ}, with a sentence that this is the formal transform of f_d = Σ f(nτ) δ(x − nτ). State, under `cor:ipsf`'s hypotheses: F_d(ω) = (1/τ) Σ_k F f(ω − 2πk/τ) for a.e. ω, and for every ω when the right side is continuous. The proof is one line from `cor:ipsf`, guarded with `\ifsxref{transop}{cor:ipsf}` because abcssp lacks transop. This fixes A2–A4.
- **(b)** State it as an identity of tempered distributions (same objection as B2 (b)).

**B4. Figure `fig:f_sampling` (209–343).**
- The axis is labelled f (Hz) under the heading F_d(ω), with bandwidth W. That follows B1.
- The undersampled panel (293–335) draws the overlapping replicas one by one. F_d is their sum, which here is the constant A/τ. The overlap is the point of the panel, so the drawing is reasonable as a picture of the replicas.
- Options: (a) add "(replicas shown before summation)" to the panel text or caption; (b) leave it as is.
- The heights (100 → 67 → 33 for A/τ at 3W, 2W, W) are consistent with the 1/τ factor in A2.

## C — Naming, labels, cross-references, index

**C1. Guards in pwspace.** The flags per book are in the table above.

| Line | Reference | Defined in | Problem |
|---|---|---|---|
| 24 | `\ifxref{relation}{def:dirac}` | delta.tex | Wrong flag (transop C1 changed this to `delta`). The space before it should be `\ifsxref`. |
| 367 | `\ifxref{relation}{def:dirac}` | delta.tex | Same flag fix. |
| 156 | `\xref{thm:opFTi}` | harFour | Undefined in abcssp. B2 (a) removes it. |
| 161 | `\xref{thm:conv}` | harFour | Undefined in abcssp. B2 (a) removes it. |
| 164 | `\xref{def:conv}` | convolution | Undefined in abcdsp and abcssp. B2 (a) removes it. |
| 370 | `\xref{thm:ipsf}` | transop | Undefined in abcssp. Change to `\ifsxref{transop}{cor:ipsf}` (B3). |
| 21 | `\ifsxref{frames}{def:fcoef}` | frames | OK. |

No book that includes pwspace sets `delta` today, so the δ references simply drop out. That is correct behaviour once the flag is right.

**C2. transop guards on pwspace labels hide valid references.** transop:1131, 1134 and 1136 use `\ifsxref{interpo}{…}`, and 1146 wraps the proof in `\ifdochas{interpo}`. pwspace is included in trigsys (direct `\input`, no interpo flag) and abctran (via sampling, no interpo flag), so in those two books the references and the proof drop out even though the labels exist.

Options:
- **(a) New flag `pwspace`.** Declare it in switches.sty, set `\dochas{pwspace}` in trigsys, abcdsp, abctran, abcssp and msdwsd, and change the four transop guards to `pwspace`. This follows the switches convention. Note that every main.tex is git-ignored, so those edits are not versioned.
- **(b) OR guard.** Use `\ifthenelse{\boolean{interpo}\OR\boolean{sampling}}{…}{}` in transop. This covers abctran but not trigsys, unless trigsys also sets `\dochas{sampling}`, which would change `\ifdochasnot{sampling}` elsewhere.
- **(c) Label-existence test.** Add an `\ifrefxref{label}` macro to math.sty that tests `\r@label`. It needs no flags, but it resolves only from the second pass on, and it is a new mechanism.

**C3. External callers.**
- distorted_frequency:427 cites `thm:f_sampling`. That is undefined in abcdc, which does not include pwspace (pre-existing). Its formula, (1/T) Σ F(f − n/T), already matches A2. Options: guard it, or log it under "Not part of this branch".
- fourierf.tex:209–210, 359 and 391 reference `thm:f_sampling` and `thm:ipsf`, but fourierf.tex is included by no book. Record only.
- sampling:63 (`thm:sampling`) resolves in every book that includes sampling.

**C4. Names and the index.**
- 73: `\thmd{Cardinal sequence}` titles a theorem whose label and text say "series", so the index gets "Cardinal sequence" as a theorem. Propose "Cardinal series basis", or keep it.
- 346: `thm:f_sampling` has no name. Propose `[\thmd{Sampling in frequency}]`, or a name that avoids a clash with "Sampling Theorem".
- 210: `\index{nyquist sampling rate}` → "Nyquist sampling rate".
- 17 vs 21: `\fncte{Fourier coefficient}` (singular, inside `\mcom`) and `\fncte{Fourier coefficients}` create two index entries.
- 12 vs 38: `\prope{Paley-Wiener}` (plain) and `\hid{Paley-Wiener}` (`|textbf`) index the same term. If they fall on the same page this is a makeindex "multiple encaps" conflict. To be checked in the build.
- 76: the footnote of `thm:cardinalSeries` repeats the `def:PW` locator ("Definition 6.15", p. 52) for a theorem. I cannot verify it without the book; please check the locator.
- 13: "orthogonal basis" against "orthonormal" at 94; A6 settles this.
- 122–123: the two labels on one theorem are kept, because both have external uses.

**C5. Dead commented lines (63).**
- Old bandwidth hypotheses: 84–86 and 125–127, superseded by B1.
- Alternative citations: 31, 33, 52, 79–80, 103–104.
- Alternative statement forms: 66, 74, 88, 92, 101.
- `\graphpaper`: 217, 234, 262, 294.
- Figure tick labels: 307–308.
- An interpolation list and footnote: 379–393, 400–401.

Options: (a) delete them all except the figure lines (217–308), which are layout aids; (b) delete only 84–86 and 125–127; (c) leave them.

## D — Typos and LaTeX

- **D1** 26: `\dt` → `\dx` (the integration variable is x).
- **D2** 109: missing comma after `\citePp{shannon1949}{11}`.
- **D3** 350: "fourier" → "Fourier".
- **D4** 12: "The Paley-Wiener class of functions … are those with" → "consists of the functions with".
- **D5** 375: "sampled at every time T" → τ. 397: "W ≤ 1/(2T)" → the B1 form in σ and τ. 202–204: T → τ.
- **D6** 115–118: the footnote's history line, "Nyquist in 1928 (DSP?)", is a placeholder. It omits Kotelnikov 1933 and E. T. Whittaker 1915, although both are cited at 105–106. Proposed wording: "…published independently by E. T. Whittaker (1915), Kotelnikov (1933), J. M. Whittaker (1935) and Shannon (1948/1949); Nyquist (1928) gave the rate."
- **D7** 16: "in the space spanned by the frame". A frame's closed span is all of H, so this should be "every f ∈ H".
- **D8** 352 and 354: f_d is defined twice, once as `\eqd` in the text and once as `\eqd` inside the hypothesis of the implication. B3 (a) keeps one definition.
- **D9** 143 (|f| for |ω|), 154–168 and 362–364 (x/t mixing), and 158 (W, T): these go with B2 and B3.

## Not part of this branch

(Carried over from the seed, plus what this audit found.)
- The PSF/IPSF callers that should cite `cor:psf`/`cor:ipsf` and meet their hypotheses: partuni 91 and 106; wavelets_partuni 137, 163 and 178; wavseq 453–503; isi 382, 1075 and 1716; pwrspec 145; fourierf 359 and 391.
- `mra.tex:260`: T^{−n}DʲTᵏ = DʲT^{k−2n} holds only for j = 1. The correct form is k − 2ʲn.
- `fs.tex`: `def:opFS` (71) has domain {0}, and the `thm:opFSi` proof claims convergence everywhere (Carleson gives a.e.).
- `wavelets_partuni.tex:168–171`: continuity of the periodization.
- `pwrspec.tex:336`: apply `prop:Fsum_af` to finitely supported sequences, then extend by density.
- fourierf.tex is not included by any book (C3).
- `fs.tex` `thm:opFSc` (orthonormal basis of exponentials on [0, τ]) is stated without a proof. The new proof of `thm:cardinalSeries` cites it.
- The footnote of `thm:cardinalSeries` cites Higgins (1996) p. 52, "Definition 6.15", the same locator as `def:PW`. It needs checking against the book.
- The sentence on Nyquist (1928) in the `thm:t_sampling` footnote needs checking against the paper, which has no entry in `common/bib`.

## Token usage (estimate)

These are rough estimates, not metered counts.

| Item | Tokens (approx.) |
|---|---|
| Reading the seed, pwspace, the transop audit and the cross-reference targets | 45k |
| Numerical check scripts and output | 12k |
| Findings and the first version of this document | 30k |
| Applying A–D (edit scripts, diffs, rendered pages, macro and label checks) | 90k |
| Builds, log checks and finalizing this document | 25k |
| **Total** | **≈200k** |

## Speed comparison

An experienced analyst who knows the repository's macros would need an estimated 2–3 working days for this branch:
- about 1 day for the findings: the numerical checks, the angular/Hz analysis, and the guard table for five books;
- 1–2 days for the fixes: two new proofs, the restated `thm:f_sampling`, the corrected delta proof, the figure, and the repeated builds.

By the commit times, Claude Code went from the committed findings to the end of B3, A8 and A9 in about 2 hours (2026-12-16, 06:11 to 08:04), including eight book builds and your review between steps. The remaining items took a second, shorter session the same day. The time spent on the findings themselves was not recorded.

## Future direction

- **`fs.tex` next.** It now supports `thm:cardinalSeries` through `thm:opFSc`, which has no proof, and it has the two problems listed above. The seed is `2026-12-16_fs_audit_seed.md`.
- **`sampling.tex` after that.** It includes pwspace directly, and its own text should be checked against the angular convention chosen here (B1).
- **Delta proof of `thm:t_sampling`.** It can be dropped whenever you like: nothing depends on it, and the Fourier-series proof is complete without it.
- **Reusable check script.** Keeping the numerical script in `Docs/AI/` would make it possible to re-run the checks after later edits. Every audit so far has found wrong constants this way.
