# harPoly.tex audit — 2026-11-30

Audit of `common/harPoly.tex` (1698 lines) on branch `20261129_harPoly`. Line numbers refer to the file at commit `1a1d2b1`.

Categories:
- **A**: a displayed statement or equation that is false as written.
- **B**: a proof step that is unjustified, or a proof that needs restructuring.
- **C**: naming, labels, cross-references and the index.
- **D**: typos and LaTeX problems where the surrounding lines show what was intended.

## Already fixed on this branch

| Commit | Change |
|---|---|
| `de25f46` | `thm:ltinxy` statement: sign of the Σsin bracket, and the cos/sin factors swapped in the second row |
| `393d919` | `cor:trig_circle` proof: Σsin bracket sign (1400, 1454), sin(2θ+a) expansion (1444), bracket pairing and ½ factor (1448–1476), denominator 2Mπ → 4Mπ (1450) |
| `93fa884` | `cor:trig_circle` statement split into 3 rows, with conditions N∤M (first row) and N∤2M (product, squares) |
| `1a1d2b1` | `thm:ltrigids` and `thm:ltinxy` restricted to x ∈ ℝ∖2πℤ |

After these commits trigsys builds cleanly with `make new`: no `!` errors, no overfull hboxes, and no undefined references to the labels involved.

## Progress (updated 2026-12-08)

The line numbers below are for the working tree at the time of each change.

| Item | Status | Change |
|---|---|---|
| A1 | `58481d1` | `thm:cosnx` sin row replaced with sin x · (double sum in cos x), valid for all n ∈ ℤ⁺; proof rewritten via Im (cos x + i sin x)ⁿ |
| A2 | `b010d3d` | `prop:dkernel` box: x ∈ ℝ∖τℤ |
| A3 | `b010d3d` | `prop:Dn_0`: n ≥ 1 for the width (also clears D13) |
| A4 | `b010d3d` | `thm:Kn_sin` box: x ∈ ℝ∖2πℤ |
| A5 | `b010d3d` | `def:Pn`: r ∈ [0:1), x ∈ ℝ |
| A6 | `b010d3d` | `def:sumkernel`: n ∈ ℤ in (1), sup over n in (2), δ ∈ (0:π) in (3) |
| A7 | `b010d3d` | `thm:sumkernel`: convergence in L¹(𝕋) |
| A8 | `b010d3d` | `thm:Fejer-Riesz`: N ∈ ℤ⁺, q summed from n = 0, b₀ … b_N |
| A9 | `1a72859` | `thm:cosnx` cos proof: nested (1−cos²)ᵏ expansion; also D2 (Σ_{k∈ℤ}ⁿ → Σ_{k=0}ⁿ) |
| A10 | `1a72859` | Muniz remark, cos chain: doubled factor 2 removed |
| A11 | `695f5b5` | Muniz remark, sin chain: three sign fixes, `thm:trig_cs` citation added |
| A12 | `695f5b5` | Dirichlet intro: uniform convergence restricted to continuous, piecewise C¹ functions |
| B1 | `e78bc86` | `thm:Fejer-Riesz` proof rewritten (option a): coefficient comparison for Hermitian symmetry, reduction to a_N ≠ 0, inline reflection identity with multiplicities, even multiplicity of zeros on the unit circle, p = K·\|r\|² with K > 0 proved, q = √K·r. Also fixes D8, the "recipricol" spelling in the proof and in the `\index` entry. Identities checked numerically. |
| B2 | `e78bc86` | ∫₀^τ D_n = 1 proof rewritten on [0, τ]: n → k in the exponent, k = 0 term separated, e^{i2πk} = 1; no interval change and no 0/0 (also D10) |
| B3 | `e78bc86` | `prop:Dn_0` proof: D_n(0) from the definition (no l'Hôpital on the closed form, no x/t mix-up); first zeros ±τ/(2n+1) justified by the nonzero denominator on 0 < \|x\| < τ |
| B4 | `86fbfb7` | `prop:dkernel_even` proof from the definition by reindexing k → −k; valid for all x ∈ ℝ (no closed form, no x/t mix-up) |
| B5 | `86fbfb7` | `thm:chebyshev_evenodd` proof added: T_n(−x) = cos(n(π−θ)) = (−1)ⁿT_n(x) on [−1, 1] by angle addition, extended to ℝ because T_n is a polynomial |
| B6 | `82a2429` | `thm:Kn_sin` proof: final division by −4(n+1) sin²(x/2) added for x ∉ 2πℤ; also D17 (missing `+` before the third sum, 3 places) and a stray `:` at the end of Lemma 1 |
| B7 | `1d35b3e` | `src.tex` 79–80: δ_{n mod N} = (1/N)Σ e^{−i2πnm/N} now justified inline by the geometric series (w ≠ 1, w^N = 1) for all n ∈ ℤ, citing `\ifsxref{sums}{thm:series_geometric}`; drops the `cor:trig_circle` citation (wrong scope, and undefined in abcdc, which does not include harPoly) |
| C1 | `1d35b3e` | `thm:ltinxy` named "shifted Lagrange trigonometric identities" |
| C2 | `1d35b3e` | ∫₀^τ D_n = 1 proposition labelled `prop:Dn_int` |
| C3 | `1d35b3e` | `thm:Kn_sin` → `prop:Kn_sin` (no external references) |
| C4 | `1d35b3e` | e^{inx} = cos nx + i sin nx steps (2 places) cite `\thme{Euler's Identity} \xref{thm:eid}`; the sin-as-exponentials step cites `\thme{Euler formulas} \xref{cor:trig_ceesee}` |
| C5 | `1d35b3e` | the figures draw n = 0–3: labels renamed `fig:lat_T0-T3`, `fig:lat_cos0-cos3`, `fig:lat_cos^0-cos^3`; cos(nx) caption n = 0,1,2,3 |
| C6 | `1d35b3e` | duplicate plain `\index` entries for DeMoivre and Fejér–Riesz deleted (`\thmd` already writes them with `\|textbf`) |
| D table | `1d35b3e` | D1, D3–D7, D10 (rest), D11, D12, D15, D16, D18, D20 applied in one batch; D2, D8, D9, D13, D14, D17, D19 were folded into A9, B1, A3, B3/B4 and B6. All D items done. |

Changes outside the audit list:
- `cor:trig_circle` box (`695f5b5`): the user's reformatting of the 3-row array dropped the closing `\end{array}}` and left a stray `& &` in row 2, which stopped the build with "File ended while scanning use of `\thmbox`". Both are fixed.
- `.gitignore`: added `!**/trigsys/Docs/` after `**/trigsys/*` so new session write-ups are not ignored. `.gitignore` ignores itself (`**gitignor*`, line 33), so this change is local and untracked.
- `sums.tex:857` (`thm:series_geometric`) states r ∈ ℂ∖{0}; it should be r ∈ ℂ∖{1} (r = 1 gives 0/0, r = 0 is fine). Recorded, not fixed.
- Builds on 2026-12-08, after all A–D fixes, run one at a time: `make new` in trigsys, then in abcdsp. Both finished with exit 0 and no `!` errors, and neither has an undefined reference to a harPoly label. makeindex conflicts in trigsys dropped from 72 to 70 (DeMoivre and Fejér–Riesz are gone). The harPoly conflicts that remain predate the branch: Euler's Identity on page 9 is inside harTrig, Binomial Theorem is in polynom, and Fejér's kernel has `\fnctd`/`\fncte` on one page.
- One overfull hbox in harPoly (36 pt, the `cor:trig_circle` proof `align*` ending at line 1369) appears in both books. It was not in the section 2 build. The likely cause is the inline `\qquad\text{by \thme{angle addition formulas} \xref{thm:trig_a+b}}` that replaced the `&&` column in `695f5b5`. Open; not fixed.

## Method

1. I checked every displayed identity numerically in Python, at random arguments, against a direct evaluation. The script was a temporary scratch file and was not kept. All of the following passed to 1e-9:
   - DeMoivre; the cos row of `thm:cosnx`; the tables in `ex:cos5`, `ex:cosn` and `ex:Tn`
   - Chebyshev parity; both forms of `thm:cos^nx`; the table in `ex:cos^nx`
   - `prop:dkernel`, ∫D_n = 1, D_n(0), and D_n even
   - both forms of both rows of `thm:ltrigids`; both rows of `thm:ltinxy`; the Muniz closed forms (1286, 1301)
   - all 5 sums of `cor:trig_circle` under the new conditions
   - `thm:Kn_sin` and both of its lemmas; the Poisson closed form for 0 ≤ r < 1

   The checks that failed are listed under A1, A3, A10 and A11.
2. I then checked by reading what random sampling cannot catch: singular sets, quantifiers, and statements that aren't numeric.
3. Every `\xref`, `\ifxref`, `\pref*` target exists in the repository. Every `\thme` name matches the target's `\thmd` name, with one exception, item C4.
4. The `{/'e}` and `{/<o}` accents render correctly in `trigsys.pdf` (Fejér, Vallée, l'Hôpital), so they are not a finding.

## A — False statements and equations

**A1. `thm:cosnx` sine row (69–72) is false.** It holds only for n ≡ 1 (mod 4): n = 1, 5, 9, 13 pass, and every other n fails.
- For n = 2: sin 2x ≠ 2 sin²x − 1 (that is −cos 2x).
- The proof is where it goes wrong:
  - Line 104 substitutes x − π/(2n) and gets powers of cos(x − π/(2n)). It writes these as cos^…(n[x − π/(2n)]), which is the wrong argument.
  - Line 108 then replaces cos(nx − π/2) by sin(nx). Neither step turns powers of cos(x − π/(2n)) into powers of sin x.
- The correct identity, checked for every odd n ≤ 15: sin(nx) = (−1)^((n−1)/2) T_n(sin x).
- For even n, sin(nx) is not a polynomial in sin x.
- Options:
  - (a) restrict the row to odd n and add the sign, with a new proof via cos(n(π/2 − x)) = cos(nπ/2 − nx);
  - (b) drop the row and its proof (lines 69–72, 98–108).
- The only use outside this file (`wavelets/compactp.tex:304`) uses the cosine row, so either option is safe.
- `ex:cos5` line 120 (sin 5x) is correct, because 5 ≡ 1 (mod 4).

**A2. `prop:dkernel` (911–913) has no domain.** The right side divides by sin(πx/τ). It needs x ∉ τℤ, with D_n(mτ) = (2n+1)/τ there, as in A3.

**A3. `prop:Dn_0` (1090–1091) fails for n = 0.** D₀ = 1/τ is constant, so there is no centre pulse and w₀ is undefined. The width statement needs n ≥ 1.

**A4. `thm:Kn_sin` (1591) has no domain.** It needs x ∉ 2πℤ, where K_n(2πm) = n + 1.

**A5. `def:Pn` (1694): the series diverges unless |r| < 1.** Katznelson restricts to 0 ≤ r < 1. The definition needs `0\le r<1` (and x ∈ ℝ).

**A6. `def:sumkernel` (1532–1534).**
- Condition 2 says ∫|κ_n| ∈ ℝ. That only says each κ_n is integrable. Katznelson's condition is a uniform bound: sup_n (1/2π)∫|κ_n| < ∞.
- Condition 3 has "∀n∈ℤ" under lim_{n→∞}, where n is already bound. The quantifier should be ∀δ ∈ (0, π) only.
- The sequence is indexed by n ∈ ℤ, but only n → ∞ matters. Katznelson indexes by n ∈ ℕ (or a continuous parameter). This is minor.

**A7. `thm:sumkernel` (1554).**
- `\ff(x-x)\dx` is missing its integration variable. It should be κ_n(t) f(x − t) dt.
- As stated, the conclusion is pointwise equality for every f ∈ L¹(𝕋), which is false. Katznelson I.2.2, which I recalled from memory and you should check on p. 11, gives convergence in L¹ norm: ‖σ_n(f) − f‖_{L¹} → 0.
- Pointwise convergence holds at points of continuity, or everywhere if f is continuous, with uniform convergence then.

**A8. `thm:Fejer-Riesz` statement (711–729).**
- Line 711, "Let [0,∞) ⊊ ℝ", says nothing. In the PDF it renders as "Let [0, ) ⊊ and". Delete it.
- Line 718: q = Σ_{n=1}^{N} b_n e^{inx} has N coefficients, so |q|² has order 2(N−1). The sum must start at n = 0.
- Line 725: ∃(b_n)_{n∈ℤ} should be ∃(b_n)_{n=0}^{N}.
- Lines 727–728: the identity holds on all of ℝ, but the hypothesis is stated only on [0, 2π]. That is harmless by periodicity, but it could say ∀x ∈ ℝ for consistency.

**A9. `thm:cosnx` proof, lines 94–95.** The proof writes [Σ_k …][Σ_{m=0}^k …], a product of two sums, but the inner sum depends on k. It must be the nested sum Σ_k ( … Σ_{m=0}^k … ), as on lines 96–97.

**A10. Muniz comparison remark, line 1291.** 2 sin(x/2) cos(Nx) = sin((½+N)x) + sin((½−N)x), so the bracket must not have the factor 2. Line 1296 is correct, but only without that 2. Fix: delete the `2` in front of `\brs{` on line 1291.

**A11. Muniz comparison remark, lines 1305–1313.**
- Line 1305 should read `+ 2\sin\brp{\frac{1}{2}x}\sin\brp{\xN x}`, because the numerator comes from subtracting −sin(Nx).
- Lines 1309–1313 then carry the sign through and reach the wrong conclusion on line 1313: `+ \frac{\cos…}`, which is the old wrong bracket.
- Corrected chain: cos((N+½)x) + [cos((½−N)x) − cos((½+N)x)] = cos((N−½)x), with 1313 ending in `- \frac{\cos\brp{\brs{\xN-\frac{1}{2}}x}}{…}`.
- The numeric check confirms that lines 1305 and 1313 as written are false and the corrected forms are true.

**A12. Dirichlet kernel introduction (875–878).** It says that "for a broad class of periodic functions" a function is recovered from its Fourier series "with uniform convergence". That is false for continuous functions in general: du Bois-Reymond gave a continuous function whose Fourier series diverges at a point. Uniform convergence needs more, such as Hölder or Dini–Lipschitz continuity, or a piecewise-smooth periodic function. The failure is the reason summability kernels (Section "Summability Kernels") exist. Options: qualify the class (for example, continuous and piecewise C¹), or drop "with uniform convergence".

## B — Logical gaps (decision needed)

**B1. `thm:Fejer-Riesz` proof (731–839).**
- Step 1 (759): r_n = r_{−n} and φ_n = −φ_{−n} are concluded from "imaginary part = 0" without an argument. The argument needed is linear independence of {sin(nx + ·)}, or simply that p is real so p = p̄, and then compare coefficients of e^{inx}.
- Step 2 (762–768): it cites `thm:hsym==>rconj` only under `\ifdochas{polynom}`. Books without `polynom` get the claim with no support. It also switches to c_n and P(z) (see D8).
- Step 3:
  - The proof assumes all 2N zeros are off the unit circle and pair as σ, 1/σ*. Zeros on |z| = 1 must have even multiplicity because p ≥ 0, and the proof never addresses this.
  - It also needs a_N ≠ 0, for the count of 2N zeros.
  - The constant C₂ (830–831) requires C∏(−1/σ_n*) > 0, so that C₂ = √(…) is real and C₂C₂* equals that constant. This is not shown.
- Options: (a) complete the proof along these lines; (b) state the theorem with a citation (Pinsky pp. 330–331) and keep only a proof sketch.

**B2. Dirichlet integral proof (1058–1077).**
- The integrand uses n instead of k throughout (see D10). As written, all 2n+1 terms are the same.
- Line 1061 changes the interval [0, τ] to [−τ/2, τ/2] without citing periodicity.
- Lines 1073–1075 evaluate the k = 0 term as sin(π·0)/(π·0), which needs a limit or a separate case.
- Suggested rewrite: ∫_0^τ e^{i2πkx/τ} dx = τ δ_k. Then ∫ D_n = (1/τ)·τ = 1. This is 3 lines, with no interval change and no limit.

**B3. `prop:Dn_0` proof (1104–1133).**
- It uses l'Hôpital on the closed form, which is undefined at 0 (A2), when D_n(0) = (1/τ)Σ_{k=−n}^{n} 1 = (2n+1)/τ follows directly from the definition.
- The location of the first zeros, ±τ/(2n+1), is asserted without justification. It needs: the numerator vanishes first there, and the denominator ≠ 0 for |x| < τ.

**B4. `prop:dkernel_even` proof (1152–1167)** uses the closed form, so it inherits A2's singular set. Evenness follows directly from the definition by reindexing k → −k.

**B5. `thm:chebyshev_evenodd` (441–454) has no proof.** A one-line proof: with x = cos θ, −x = cos(π − θ), so T_n(−x) = cos(nπ − nθ) = (−1)^n cos(nθ).

**B6. `thm:Kn_sin` proof (1614–1653)** stops at −4 sin²((n+1)x/2) and never divides by −4(n+1) sin²(x/2). The division needs x ∉ 2πℤ (A4).

**B7. `src.tex:80` cites `cor:trig_circle`** for (1/N)Σ_{m=0}^{N−1} e^{−i2πnm/N} = δ_{n mod N}.
- That is a complex-exponential sum. For N | n it is trivially N, and for N ∤ n it equals 0 by the first row of the corollary with M = n (real and imaginary parts).
- The citation is acceptable only with the N | n case stated.
- Options: (a) add a complex-exponential row to `cor:trig_circle`; (b) cite the geometric series there instead.

## C — Names, labels and references

**C1. `thm:ltinxy` (1321) has no `\thmd` name.** Every other theorem in the section has one. A suggestion: `[\thmd{shifted Lagrange trigonometric identities}]`.

**C2. The proposition at line 1046 (∫_0^τ D_n = 1) has no `\label`.** Suggestion: `prop:Dn_int`.

**C3. `\label{thm:Kn_sin}` (1586) is on a `proposition`.** Nothing outside harPoly references it, so renaming it to `prop:Kn_sin` is safe.

**C4. Line 1600: `\hi{Euler Formulas}`.** harTrig names `cor:trig_ceesee` "Euler formulas" (lowercase f). Elsewhere the file uses `\thme{…}` plus `\xref`. Suggestion: `\text{by \thme{Euler formulas} \xref{cor:trig_ceesee}}`.

**C5. Figure captions vs labels:**
- `fig:lat_T0-T7` (437): the caption says n = 0, 1, 2, 3.
- `fig:lat_cos^0-cos^7` (526): the caption says n = 0, 1, 2, 3.
- `fig:lat_cos0-cos7` (227): the caption says n = 0, 1, 2, ….

Either the labels or the captions are stale. Check the graphics.

**C6. Duplicate `\index` entries:**
- Lines 36–37 (DeMoivre) and 707–709 (Fejér–Riesz) repeat the entries that `\thmd` already writes, on the same page.
- makeindex then reports "Conflicting entries: multiple encaps" (`mainx.idx` lines 406 and 443 in the trigsys build).
- Fix: delete lines 36–37 and 708–709.
- Line 707 (`conjugate recipricol pairs`) is spelled wrong; see D9.

## D — Typos and LaTeX

| # | Line(s) | Now | Fix |
|---|---|---|---|
| D1 | 26 | `www-groups.dcs.sx-and.ac.uk` | `st-and` (MacTutor) |
| D2 | 82, 83 | `\sum_{k\in\Z}^n` | `\sum_{k=0}^n` |
| D3 | 199, 201 / 358, 360 | `\binom{n}{2k}`, `(\cos\fvx)^{n-…}` | n = 5 / n = 7 |
| D4 | 256–259 | `\binom{3}{…}` in the cos 2x derivation | `\binom{2}{…}` (values on 260–262 are already right) |
| D5 | 573 | trailing `+` before `\right]` | delete |
| D6 | 642–643 | missing `+` before `\binom{6}{2}` | add |
| D7 | 649 | `\sum_{k=0}^2` (n = 7) | `^3` (line 652 already has the k = 3 term) |
| D8 | 736, 739, 750, 762, 766–768, 807 | `\fp(e^{in\fvx})`; `e^{i n\fvx+\phi_n}`; `p(\fvx)`; `c_n`, `P(z)`; bare `N` | `\fp(e^{i\fvx})`; `e^{i(n\fvx+\phi_n)}`; `\fp(e^{i\fvx})`; `a_n`, `\fp(z)`; `\xN` |
| D9 | 707, 765, 802 | `recipricol` | `reciprocal` (707 is an index key) |
| D10 | 919, 1059–1067 | exponent `\frac{2\pi}{\tau}nx` | `kx` (see B2) |
| D11 | 968 | `dirichlet10.pdf` twice | second → `dirichlet20.pdf` (the file exists) |
| D12 | 972 | caption `N=1,5,10,20` | `n=…` |
| D13 | 1085 vs 1091 | `w_\xN` vs `w_n` | `w_n` |
| D14 | 1106–1121, 1156–1160 | `t` and `x` mixed | `x` throughout |
| D15 | 1202, 1323 | `Tagents` | `Tangents` |
| D16 | 1238–1239, 1264–1265 | `-i\frac{1}{2}\sin` | `-2i\sin` (the ratio is unchanged, so it's harmless, but the line is wrong) |
| D17 | 1625, 1630, 1635 | missing `+` before the third sum | add |
| D18 | 224, 434, 523, 963 | `\begin{figure}` | `\begin{figure}[ht]` |
| D19 | 1602 | trailing `:` inside `align*` | delete |
| D20 | 1681 | `\norm{\Kn}` (which norm?) | `\norm{\Kn}_{L^2}` per Katznelson p. 17 |

## Order of work

1. A1–A12, one at a time with exact LaTeX. A2/A4/A5 and A10/A11 are mechanical. A1, A6, A7, A8 and A12 have options.
2. B1–B7: choose options first.
3. C1–C6, then the D table. These can go in one batch.
4. Before merging: `make new` in trigsys, then in abcdsp, one at a time, and check `mainx.log`.

## Token usage (estimate)

There are no exact counters in this session, so these figures are rough:

| Phase | Input (cumulative context) | Output |
|---|---|---|
| Stash recovery and verification | ~40 k | ~2 k |
| Section 2 fixes (6 items plus the domain fix) and trigsys build | ~180 k | ~9 k |
| Full read of harPoly (1698 lines) | ~60 k | ~1 k |
| Numeric check script, cross-reference and name checks | ~70 k | ~6 k |
| This document | ~45 k | ~7 k |
| Sections A–D: re-checks, proposals, fixes (A2–A12, B1–B7, C1–C6, D batch), Fejér–Riesz numeric check, progress table | ~1.6 M | ~45 k |
| trigsys and abcdsp builds, log, index and overfull analysis | ~150 k | ~4 k |
| **Total** | **~2.15 M** | **~74 k** |

## Speed compared with an experienced human

A mathematician fluent in LaTeX would need roughly the following for the same audit:
- 4–6 h to read 1700 lines critically and check identities by hand or in a CAS;
- 1–2 h for cross-references and index warnings;
- 1 h to write it up.

That is about 6–9 h in total. The session took about 45 min of wall-clock time for the audit itself, roughly 8–12× faster. Applying the fixes (two proof rewrites, five short proofs, about 40 mechanical edits) and building two books would take a human another 5–7 h; here it took about 2–3 h of session time, most of it waiting on decisions.
- The numeric pass took about 1 minute to run, against hours by hand.
- The human advantage is judgement on mathematical scope: which form of a theorem the book should state (A1, A7, A12) and how much rigour the Fejér–Riesz proof should carry (B1). Those are left to you as options.

## Future direction

- Keep a permanent numeric-check script next to the chapter, for example `trigsys/Docs/AI/harPoly_numcheck.py`. Run it after each edit to a displayed identity. The section 2 and A1 errors survived an earlier audit because nobody evaluated the closed forms.
- Audit every closed form for its singular set (division by sin, cot, or a series with a radius of convergence) and state the domain in the thm box.
- `\thmd` already writes index entries. A repository-wide grep for `\index` lines that duplicate a neighbouring `\thmd` would clear most of the 72 "conflicting encaps" warnings in the trigsys build.
- Consider moving the summability-kernel section, which is `\ifexclude{wsd}`, next to the Fourier-series chapter. It depends on L¹(𝕋) and convergence theory that harPoly doesn't develop.
