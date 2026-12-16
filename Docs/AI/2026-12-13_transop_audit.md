# transop.tex audit — 2026-12-13

This audits `common/transop.tex` (1585 lines) on branch `20261213_transop_audit`. Line numbers in sections A–D refer to the file at `ac2d07a`, where it is unchanged since master `48a60c6`. The Progress table gives line numbers as they were when each fix was made.

Categories (as in the harFour audit):
- **A**: a displayed statement, equation or hypothesis that is false as written. This includes equations inside proofs and missing domain restrictions.
- **B**: a proof step that is unjustified, or a proof or framework that needs restructuring (needs your decision).
- **C**: naming, labels, cross-references and the index.
- **D**: typos and LaTeX problems where the surrounding lines show what was intended.

## Progress

| Item | Status | Change |
|---|---|---|
| A1 | `40704ec` | Intro (36–41) now reads $\spLLR\subseteq\clFrc$. `\spCC`→`\clFrc` in `def:opT` (110–111, which now also quantifies τ, α ∈ ℝ), `prop:opTi` (171–175), `prop:DjTn` (214) and `prop:DjTnfg` (403, which now also quantifies g). Commented stubs are left for C5. |
| A2 | `459aee0` | `thm:opTD_linear` (305–315): added a "Let f, g ∈ ℱ(ℝ,ℂ)" line. Homogeneity rows now scale by c on both sides, with x, τ, α ∈ ℝ and c ∈ ℂ. Proof (343–347) now uses D_α and c. Citation at 341 changed from `def:opTrn` to `def:opDil` (part of C3). |
| A3 | `459aee0` | `prop:DTTD` (455–456): row 1 now reads T_{2^{−j}n} D^j, and both rows use the subscript form T_τ, so the shifts may be non-integer. Proof (462–481) now uses the 2^{−j}n shift. Citations at 464 and 475 changed from `prop:DjTnfg` to `def:opT` and `prop:DjTn` (part of C3). |
| A4 | `459aee0` | Adjoint prose (491–495) now says "bounded linear operator on a Hilbert space" and states that T and D are linear and norm-preserving, hence bounded on L². In `prop:wavstrct_Ta`'s proof (532, 544), `def:adjoint` changed to `prop:op_adjoint` (part of C3). |
| A5 | `459aee0` | `prop:opD_constant` (605): now quantified over ℱ(ℝ,ℂ) instead of L². The remark and counterexamples are unchanged. Caller issue logged under "Not part of this branch". |
| A6 | `459aee0` | `prop:wavstrct_BTD` proof (853–897): dropped every 1/√2π (`\Lscale` is empty). Fixed the exponent e^{−s2^{−j}u} and the factor 2^{−j/2}, and the step now uses D^{−j}. Citations now go to `prop:DjTn` and `prop:opDi` instead of the adjoint and unitary results (part of C3). Statement rows 3–5 (845–847): the unused `\forall n\in\Z` is blanked. |
| A7 | `459aee0` | `cor:FTD` proof (950–953): now states F h(ω) = (1/√2π)(L h)(iω) for h ∈ L¹ and notes that the factor cancels row by row. The L² hypothesis is left for B4. `prop:FTDf` proof: citations changed from (3),(3) to (2),(1), and the last step now cites `prop:DjTn` instead of `prop:opDi` (part of C3). |
| A10 | `459aee0` | `ex:TD_cardinalseries` (1388–1389): index set ℤ⁺ changed to ℤ, and the sum now runs over n ∈ ℤ. (1) now reads "orthonormal basis for PW_{1/2}". |
| A11 | `459aee0` | `ex:TD_fs` (1401–1403): `\spL\intoo{0}{2\pi}` changed to `\spLLab{0}{2\pi}`. (2) now holds "for a.e. x" instead of ∀x. |
| A12 | `459aee0` | `ex:TD_ft` (1416–1421): (1) now says e^{iωx} is the kernel of F and not in L², instead of calling it a basis. (2) now holds for a.e. x, for f, F f ∈ L¹, and F is defined on L¹. The footnote now also cites `thm:opFTi`. |
| A13 | `459aee0` | `ex:TD_gt` (1437–1439): (1) now says "continuous frame (not a basis)". (2) is now the full reconstruction (1/(√2π))∬G·T_τg·e^{iωx}dω dτ, weakly on L². (3) is now quantified over τ, ω instead of x. |
| A14 | `4e1455c` | `ex:TD_flinear` (1347–1354): "linear functions in L²" (`\clLcc`) changed to the set A of affine functions ax + b, a, b ∈ ℂ, in ℱ(ℝ,ℂ). Rows and proof now say "affine". |
| B1 + A8 + A9 | `52b2f68` | PSF/IPSF (1033–1180) rewritten in coefficient form, following harFour `lem:sfixceq`. `def:opS` (A9) now maps ℱ(ℝ,ℂ) → ℂ^ℤ, with a note that it is applied only to continuous functions. `thm:psf`: for f ∈ L¹, the coefficients of the periodization are √(2π/τ) F(2πk/τ), proved by Tonelli/Fubini with explicit integrals (no `def:opFS`). New `cor:psf` gives the pointwise form under Σ\|F(2πk/τ)\| < ∞, a.e. or everywhere if P is continuous, and keeps the operator form. `thm:ipsf`: for f continuous with f, F ∈ L¹, the coefficients are √τ f(−kτ); S no longer appears (A8), and the τ/√(2π/τ) slip is gone. New `cor:ipsf` gives the pointwise form under Σ\|f(nτ)\| < ∞. Removed: `ilem:psf_h`, `ilem:ipsf_h`, the commented spectral-theorem proof (part of C5), the plain IPSF `\index` lines (fixes the multiple-encaps conflict, part of C2), and the stray `\\` (part of D). Coefficient formulas checked numerically (Gaussian and bump, τ = 0.8 and 1.7; worst error 6e-7). |
| B8 | `52b2f68` | `prop:opT_periodic` (132–137): now quantified over f ∈ ℱ(ℝ,ℂ) and x with Σ\|f(x − nτ)\| < ∞, which avoids a circular reference to `thm:psf`. Added a sentence: for f ∈ L¹ this holds a.e. (proof of `thm:psf`). |
| B2 | `e47c148` | `prop:opD_constant` proof (620–631): part 2 is now "constants are continuous". Part 3 is now direct: f(x) = f(2^{−m}x) → f(0), using continuity at 0 only. Removed the item labels `item:opD_constant_*`, which had no external references. |
| B3 | `e47c148` | `prop:DjTn` (216–226): the commented stub is replaced by a live proof by induction on n and j, with `prop:opTi`/`prop:opDi` covering negative exponents (part of C5). |
| B4 | `c29a069` | Option (a), keeping the Laplace route. `prop:wavstrct_BTD`: added a region-of-convergence clause (absolute convergence; 2^{−j}s or 2s in the region; L⁻¹ assumed for rows 4 and 5). `cor:FTD`: hypothesis is now f ∈ L¹ ∩ L², with a sentence extending it to L² by density. The proof now notes that iℝ is in the region of convergence for L¹, proves rows 1–3 via BTD, extends them by density (F unitary), and derives rows 4–5 from rows 2–3. `prop:FTDf`: hypothesis is now L¹ ∩ L² (a.e. for L²). |
| B5 | `c29a069` | Option (a). `prop:Fsum_af` now requires a ∈ ℓ¹ (`\splp{1}{\R}`); the unused f is replaced by φ ∈ L² with Φ = F φ. A note says the sum converges absolutely in L² and D_a uniformly, with equality a.e. The proof justifies moving F inside the sum (F continuous on L²) and notes that the L² and pointwise limits agree a.e. Caller logged under "Not part of this branch". |
| B6 | `c29a069` | Option (a). `prop:vsmra_real_sa` (761–789) restated as the bilinear identity ⟨Σ Tⁿf, g⟩ = ⟨f, Σ Tⁿg⟩ for compactly supported f, g ∈ L¹ ∩ L^∞, with a note that Σ Tⁿ is not an operator on L². The proof now justifies the interchange and reindexes explicitly (m = −n), dropping the "commutative property" (`def:field`) citation and the adjoint/self-adjoint references. |
| B7 | `c29a069` | Option (a). `\section{Poisson Summation Formulas}` and the Poisson quote are restored (988–1004), and the quote's footnote now uses `\citetblt`. The duplicate `\label{sec:psf}` is dropped (fourierf.tex:193 keeps its own). The intro sentence is restored with `\emph` (not `\hie`, to avoid a multiple-encaps conflict) and "Forumla" corrected. |
| C1 | `f19733e` | Guards added: `def:linop`/`thm:L_prop` (operator; sentences rewritten so the reference trails), `def:algebra` (algebra), `def:spLLR` (calculus; 717/742 now read "the norm and inner product of L²"), `def:opLT` ×7 (laplace), `def:dtft` ×2 (dtft), `thm:opFSi` (fs; `ex:TD_fs` proof wrapped in `\ifdochas{fs}`). Flags fixed: `def:operator` relation→operator, `def:dirac` relation→delta; `prop:TD_unitary` (730) plain `\xref`. Rescan: no unguarded or leaking references (remaining hits are inside `\ifdochaselse`/`\ifdochas`). |
| C2 | via B1, B6; rest declined | The IPSF `\index` lines (multiple encaps) were removed in B1, and the "self adjoint"/"self-adjoint" split was removed in B6. Lower-casing the index terms ("Fourier transform", "Poisson summation formula", "Zak transform", "Selberg trace formula", "cardinal series") was declined: capitalization is left as is. |
| C3 | via A2, A3, A6, A7, B1, B6 | All listed citations fixed within those items (342, 465/476, 878/893, 972/974/977) or removed with rewritten text (1036, 1092, 1293, 804). |
| C4 | `b40aff7` | `thm:TD_unitary` (747–748): rows 4 and 5 relabelled "(surjective)" → "(preserves inner product)". |
| C5 | `b40aff7` | 218 dead commented lines deleted (only `%` and blank lines; file 1429 → 1211). The blocks are: old sum definitions/operator-sum propositions (232–298), old norm-proposition wording and box (709–713, 722–726), old hypothesis wording for `cor:FTD`/`prop:FTDf` (895–897, 928–932), `def:opDalpha` and its examples (1298–1427), and the `prop:vsmra_real_FT`/`FD` comment and labels (884, 890–891). Earlier blocks went with B1, B3 and B7. None of the labels has a live reference (`def:sum`/`def:suminf` resolve to sums.tex/series.tex). |
| D | `9586ac2` | D1 "defintion" ×4; D2 `cor:opTrn_linear`/`cor:opDil_linear` quantifiers now f, g, fₙ ∈ ℱ(ℝ,ℂ), α ∈ ℂ, and `\opL\fg` → `\opTrn\fg`/`\opDil\fg`; D6 Zak (Zf)(t,ω) → (Zf)(x,ω); D7 `ex:TD_wavelets` α_n → α_{k,n}; D10 `\prop{unitary}` → `\prope{unitary}`. D3, D4, D5, D8 and D9 were resolved by A1, A6, B1, A13 and B5. |

## Pre-merge builds (2026-12-14, at `9586ac2`)

`make new` was run in trigsys and then in abcdsp, one after the other. Both builds finished with exit code 0.

| Check | trigsys (transop pp. 59–73) | abcdsp (transop pp. 63–77) |
|---|---|---|
| `!` errors in `mainx.log` | none | none |
| Overfull boxes in transop's file block | none | none |
| Undefined references or citations on transop's pages | none | none |
| `.ilg` rejected entries | 0 (all three indices) | 0 (all three indices) |
| Multiple encaps, whole book | 67 | 47 |
| Multiple encaps on transop's pages | 2 (p. 60, p. 70) | 2 (p. 64, p. 74) |

The IPSF multiple-encaps conflict that C2 listed is gone. Two conflicts remain on transop's pages. Both were already in master at master lines 133 and 1057:
- **translation operator** (trigsys p. 60): `\opd{translation operator}` in `def:opT` (108) and `\fncte{translation operator}` in `prop:opT_periodic` (131) index the same term on the same page.
- **sampling operator**, and its "operations!" subentry (trigsys p. 70): `\opd{sampling operator}` in `def:opS` (925) and `\ope{sampling operator}` in `cor:psf` (978).

Changing the second macro in each pair to `\emph{…}` would clear both, but that was declined: both are left as is. The other conflicts (65 in trigsys, 45 in abcdsp) come from other chapters.

## Method

1. Every displayed identity was checked numerically in Python (scipy `quad`) at random arguments.
   - Test functions: a complex, non-symmetric modulated Gaussian, a second complex Gaussian–polynomial, and a compactly supported bump.
   - Integrals were taken on [−14, 14]. Two `cor:FTD` row 2 cases with j < 0 failed there (errors 3e-4 and 3e-7) because the dilated Gaussian spreads past the window; they pass on [−60, 60].
   - The scripts were scratch files and were not kept.
   - These pass to 1e-7 or better:
     - `prop:DjTn`, `prop:DjTnfg`, `prop:DTTD` row 2, `prop:opTi`/`prop:opDi` (both orders);
     - the adjoints of `prop:wavstrct_Ta`/`Da` via ⟨Tg, f⟩ = ⟨g, T⁻¹f⟩ and ⟨Dg, f⟩ = ⟨g, D⁻¹f⟩; norm and inner-product preservation (`thm:TD_unitary`);
     - `prop:wavstrct_BTD` rows 1, 2 (j = 1, 2, −1), 3 and 5 at real and complex s; rows 4 and 5 also follow algebraically from rows 2 and 3;
     - `cor:FTD` rows 1 and 2, `prop:FTDf` (j = 1, 2, −1), `prop:Fsum_af` (finite sequence);
     - `thm:psf`, both the operator form and the frequency sum (τ = 0.8 and 1.7); `thm:ipsf`;
     - the bilinear identity behind `prop:vsmra_real_sa`, for compact or Gaussian f, g;
     - `prop:opT_periodic`, `ex:TD_flinear`, `ex:TD_fs`, and the cardinal series with n ∈ ℤ.
   - Failures:
     - `prop:DTTD` row 1 (A3);
     - `prop:wavstrct_BTD` proof line 874 for j = 2 (A6);
     - F = L|ₛ₌ᵢω in the `cor:FTD` proof (A7);
     - the IPSF proof coefficient at 1301 (D5);
     - the cardinal series summed over n = 1…∞ (A10);
     - `ex:TD_gt` (2) (A13): it gives 2π f(x) g(x − τ), not f(x).
2. Then the chapter was read for hypotheses, singular sets, quantifiers and proof chains, which random sampling cannot catch.
3. One script mapped every transop citation to its defining file. A second parsed each book's `main.tex` for `\dochas` flags and included chapters, including `interpo`'s conditional `\input` of `pwspace`. It also listed every use of a transop label repo-wide.
   - The books that include `common/transop.tex` are A290826, abcdc, abcdsp, abctran, bsplines, msdframes, msdwsd and trigsys.
   - The seed's list was wrong on two counts:
     - 2014plat, 2014punity and 2014td `\input` their own local `transop.tex` copies;
     - games sets `\dochas{transop}` but includes no common chapter.
   - The predictions were checked against the existing `mainx.log` files: trigsys (12:20) has no transop warnings, and abcdsp (09:43) has the four listed in C1.
4. All callers of `prop:DTTD` (mra 260 and 1455, wavstrct 591 and 613, wavelets_partuni 133) use row 2, which is correct. So A3 does not affect them.

## A — False statements and equations

**A1** (36–41, 110–111, 171–175, 214, 403): the introduction claims L²(ℝ) ⊆ ℝ^ℝ ⊆ ℂ^ℂ. This is wrong on three counts:
- since harFour A1, `def:spLLR` (calculus:32) makes L² a subset of `\clFrc` (ℝ → ℂ), not ℝ^ℝ;
- ℝ^ℝ is not a subset of ℂ^ℂ, because the domains differ;
- line 38 gives `\spRR` the domain ℂ.

The operators are then defined on `\spCC` (ℂ → ℂ), which does not contain L². Every later result applies them to L² functions. Fix: the introduction states L² ⊆ `\clFrc`, and `def:opT`, `prop:opTi`, `prop:DjTn` and `prop:DjTnfg` quantify over `\clFrc` with τ, α ∈ ℝ.

**A2** (309–315, 344–350): `thm:opTD_linear`.
- The homogeneous rows read T_τ[αg] = c T_τ g and D_α[αg] = c D_α g. The scalar on the left differs from the one on the right, and in the D row it reuses the dilation parameter α.
- The domain column "∀x, α ∈ ℂ c ∈ ℝ" is garbled.
- Proof 344–348 derives D[αg(x)] = αg(αx) = αDg(x), which is false.

Correct: T_τ[cg] = c T_τ g and D_α[cg] = c D_α g for all c ∈ ℂ.

**A3** (456, 477–481): `prop:DTTD` row 1. DʲTⁿ = T^{2^{−j/2}n} Dʲ is wrong; numerically it fails for every (j, n) tried. The correct relation is DʲTⁿ = T_{2^{−j}n} Dʲ. Write it with the subscript form `\opTrn_{2^{-j}n}`, because Tⁿ with a non-integer exponent is undefined (`def:opT` defines T_τ). Proof 477 needs the same change. Row 2 is correct, and every caller uses row 2.

**A4** (492–494): "In an inner product space every operator has an adjoint and this adjoint is always itself an operator." This is false. The bounded-operator adjoint exists for every *bounded* operator on a *Hilbert* space. T and D are bounded (unitary) on L², so the chapter needs no more than that.

**A5** (597–605, 655–656): `prop:opD_constant` is stated ∀f ∈ L².
- In L² the only constant is 0, so the proposition says nothing useful there.
- The remark's claim that continuity "cannot be removed" is false in L²: f(2x) = f(x) a.e. with f ∈ L² forces f = 0 a.e., since ∫ over [2ᵏ, 2ᵏ⁺¹] of |f|² equals 2ᵏ ∫ over [1, 2].
- Both counterexamples (663, 695) are in ℝ^ℝ, not L².
- The one caller (wavelets_partuni:171) applies it to a periodization Σₙ Tⁿφ, which is not in L².

Fix: quantify over `\clFrc`. The proof itself is B2.

**A6** (855–896): `prop:wavstrct_BTD` proof.
- `\Lscale` is empty (harFour convention), but the proof introduces `\cft` at 860, 869, 872, 874, 876, 884, 887–892. Each of those equalities is false as written; for example, 860 equates ∫f(u)e^{−s(u+n)}du with e^{−sn}·(1/√2π)∫….
- 872 drops u from the exponent.
- 874's √2/2 is right only for j = 1; it should be 2^{−j/2}.
- 876 writes D⁻¹ for D^{−j}.

The statement rows are correct.

**A7** (950): the `cor:FTD` proof says F = L|ₛ₌ᵢω. Under harFour B2 the relation is F f(ω) = (1/√2π)(L f)(iω). The rows are homogeneous in F, so the factor cancels, but the proof should say that. It also needs iℝ in the region of convergence, which is part of B4.

**A8** (1290–1297): the IPSF proof uses S as "sample F⁻¹F at −kτ". That is the commented-out definition at 1235. The live `def:opS` (1039) samples at 2πn/τ. So 1290, 1293 and 1295 are false under `def:opS`. Either evaluate directly without S, or define a second sampling operator. This should follow the B1 decision.

**A9** (1035–1039): `def:opS` claims S ∈ O(L², ℓ²). Point samples are not defined on L² equivalence classes, and the samples of a continuous L² function need not be square-summable. The domain should be continuous functions, with the range unrestricted or ℓ² under a decay hypothesis. This is tied to B1.

**A10** (1386–1387): `ex:TD_cardinalseries`.
- The index runs over n ∈ ℤ⁺ and the sum over n = 1…∞. It must be ℤ. Over 1…∞ the numerical error is 0.7.
- (1) "is a basis for PW_σ" holds only for σ = ½. For σ < ½ the sincs are not in PW_σ.
- (2) holds for σ ≤ ½.

σ ≤ ½ matches `thm:cardinalSeries`'s Hz convention. `def:PW` (pwspace:40) integrates ω over [−σ, σ], which would need σ ≤ π; that clash is in pwspace (see Future direction).

**A11** (1401–1403): `ex:TD_fs`.
- `\spL` is the generic "linear space" macro; it should be L²(0, 2π).
- "∀x ∈ (0, 2π)" claims pointwise equality for every f. For f ∈ L² the series converges in norm, and a.e. by Carleson.

**A12** (1418–1420): `ex:TD_ft`.
- (1) "{e^{iωx}} is a basis for L²" is false, because e^{iωx} ∉ L².
- (2) is stated ∀f ∈ L² pointwise. Under harFour it holds for f, F f ∈ L¹, a.e. (`thm:opFTi`).

**A13** (1436–1438): `ex:TD_gt`.
- (1) The Gabor family over (τ, ω) ∈ ℝ² is a continuous frame, not a basis.
- (2) ∫G(τ,ω)e^{iωx}dω = 2π f(x) g(x−τ) with g(x) = e^{−πx²}; this was confirmed numerically.
- The reconstruction is f(x) = (1/(2π‖g‖²)) ∬ G(τ,ω) g(x−τ) e^{iωx} dτ dω, with ‖g‖² = 1/√2.

**A14** (1348): `ex:TD_flinear` says "the set of all linear functions in L²". The only such function is 0. The functions ax + b are affine, and `\clLcc` is "linear functions ℂ → ℂ". It should read "functions f(x) = ax + b, a, b ∈ ℂ, x ∈ ℝ". The identity itself is correct.

## B — Proof logic and framework (decision needed)

**B1** PSF/IPSF framework (1031–1309). This should be consistent with harFour `lem:sfixceq`.
- Both theorems assume only f ∈ L². F f then has no point values, and Σ f(x + nτ) need not converge.
- The lemmas `ilem:psf_h` and `ilem:ipsf_h` claim "h periodic ⇒ h ≡ F_S⁻¹F_S h". That is false pointwise, and false outright unless h ∈ L²(0, τ).
- Sums and integrals are exchanged without justification (1108, 1263).

Options:
- (a) **Coefficient form first**: for f ∈ L¹, P = Σ f(x + nτ) ∈ L¹(0, τ), and its Fourier coefficients are √(2π/τ) F(2πk/τ). This is the form `lem:sfixceq` uses. The pointwise form then follows under Σₖ |F(2πk/τ)| < ∞ with P continuous.
- (b) **Pointwise form only**, under |f(x)| ≤ C(1+|x|)^{−1−δ} and |F(ω)| ≤ C(1+|ω|)^{−1−δ} (Stein–Weiss).

The callers must meet whichever hypothesis is chosen: partuni 91 and 106; wavelets_partuni 137, 163 and 178; wavseq 453–503; pwspace 370; isi 382, 1075 and 1716; pwrspec 145; fourierf 359 and 391; harFour 741 (which already uses the coefficient form). A8 and A9 follow from the choice.

**B2** (607–649): `prop:opD_constant` proof.
- Part 2 states continuity with the quantifiers reversed: "∀h > 0 ∃ε".
- Part 3's step "= lim ‖f(2ᵐxₙ) − f(2^ℓyₙ)‖ = 0" is unjustified.

Option: replace parts 2 and 3 with one line: f(x) = f(2^{−m}x) → f(0) as m → ∞, by continuity at 0. Part 2 then becomes "constants are continuous".

**B3** (213–230): `prop:DjTn` has no proof; a stub is commented out. Options:
- (a) a two-line induction on j (with T⁻¹, D⁻¹ for negative exponents);
- (b) "by `def:opT` and induction on j" in prose.

**B4** Laplace and Fourier hypotheses (834–1004):
- `prop:wavstrct_BTD` states no region of convergence. Row 2 needs 2^{−j}s in the ROC of f, and row 4 uses L⁻¹.
- `cor:FTD`, `prop:FTDf` and `prop:Fsum_af` assume f ∈ L² but are proved through the Laplace transform. That route needs f ∈ L¹ with iℝ in the ROC (harFour B1/B2).

Options:
- (a) state f ∈ L¹ ∩ L², prove there, and extend to L² by density, since T, D and F are unitary;
- (b) prove `cor:FTD` directly from `def:opFT` by substitution (three lines per row), and drop the Laplace dependence and its guard.

**B5** (982–1004): `prop:Fsum_af` takes a ∈ ℓ² and φ ∈ L².
- Σ aₙ Tⁿφ need not converge in L², and the DTFT of an ℓ² sequence converges only in L²(0, 2π).
- F is moved inside an infinite sum without justification.

Options:
- (a) a ∈ ℓ¹, so the sum converges absolutely in L² and the DTFT uniformly;
- (b) keep ℓ² and add Σₖ |Φ(ω + 2πk)|² ≤ B a.e. (Riesz-sequence condition).

The caller pwrspec:336 should be checked against whichever option is chosen.

**B6** (781–825): `prop:vsmra_real_sa` states that Σₙ Tⁿ is self-adjoint. Σₙ Tⁿ is not an operator on L², because the periodization of a nonzero f ≥ 0 is not in L². Line 803 justifies reindexing n → −n by "commutative property" (`def:field`). No file references the label.

Options:
- (a) restate it as the bilinear identity ⟨Σ Tⁿf, g⟩ = ⟨f, Σ Tⁿg⟩ for f, g ∈ L¹ ∩ L^∞ with compact support (numerically confirmed);
- (b) delete it.

**B7** (1007–1029): the `\section{Poisson Summation Formulas}` heading and its quote are commented out, but `\label{sec:psf}` is live. The label attaches to "Fourier transform properties", so PSF and IPSF render under that heading. fourierf.tex:193 also defines `sec:psf`. No file references either label.

Options:
- (a) restore the section heading (with or without the Poisson quote) and drop the label;
- (b) restore it with a unique label `sec:transop_psf`.

**B8** (130–139): `prop:opT_periodic` holds for every f ∈ ℝ^ℝ only where Σₙ f(x − nτ) converges. Options:
- (a) add "wherever the sum converges";
- (b) require f ∈ L¹ (convergence a.e.), consistent with B1(a).

## C — Naming, labels, cross-references, index

**C1** Guards. The abcdsp log confirms the first item; the other books are predicted by script.
- `def:linop`, `thm:L_prop` (370, 371, 391, 392) → `\ifxref{operator}`: undefined in abcdsp.
- `def:spllR` (987) → `convolution`: abcdsp, A290826, abcdc, bsplines.
- `def:opLT` (839–896) → `laplace`: A290826, abcdc, bsplines; disappears under B4(b).
- `def:algebra` (467, 478), `def:field` (804) → `algebra`: A290826, abcdc.
- `def:spLLR`/`def:spLLRBu` (737, 762, 937, 963, 1035, 1036), `def:dtft` (987, 1002), `def:opFS`/`thm:opFSi` (1107–1303, 1407) → `calculus`/`dtft`/`fs`: abcdc.
- Wrong flags:
  - 154: `def:operator` sits under `relation`; it should be `operator`.
  - 1382: `def:dirac` lives in delta.tex; the guard should be `delta`.
  - 750: `\ifsxref{operator}{prop:TD_unitary}` guards transop's own label; it should be plain `\xref`.

**C2** Index.
- 1209–1211: plain `\index` of "Inverse Poisson Summation Formula" and "IPSF" sits beside `\thmd` of the same entries. This causes multiple encaps (trigsys p. 70, abcdsp p. 74). Delete the three lines.
- "Fourier Transform" (501, 937, 963, 986, 1411 title) → lower case, per harFour C2.
- "self adjoint" (788) vs "self-adjoint" (792, 822): the index splits them. Use "self-adjoint".
- Title case in the index: "Poisson Summation Formula" vs harFour:741's "Poisson summation formula"; "Zak Transform"; "Selberg Trace Formula"; "Cardinal Series"/"Cardinal series". These need a decision on house style.

**C3** Wrong citations:
- 342: `def:opTrn` → `def:opDil`;
- 465, 476: `prop:DjTnfg` → `prop:DjTn`;
- 878, 893: `prop:wavstrct_Da` + `prop:TD_unitary` → `prop:opDi`;
- 972: "(3)" → "(2)"; 974: "(3)" → "(1)";
- 977: `prop:opDi` → `prop:DjTn`;
- 1036: ℓ² cites `def:spLLR` → `def:spllR`;
- 1092: `lem:series_sumT` (sums) → this chapter's `prop:opT_periodic`;
- 1293: "by definition of F" (`def:opFT`) → `thm:opFTi`;
- 804: "commutative property" → reindexing n → −n (under B6).

**C4** `thm:TD_unitary` labels rows 4 and 5 "(surjective)". They state inner-product preservation; surjectivity is what makes an isometry unitary. Rename them "(preserves inner product)".

**C5** Dead commented blocks: 217–230, 236–281, 283–302, 742–746, 1011–1028, 1093–1095, 1138–1199 and 1454–1583. That is about 330 lines.
- None of their labels has a live reference. `def:sum`/`def:suminf` are defined live in sums.tex:49 and series.tex:59. `prop:opTD_sum` is cited only in commented lines (mra 259, wavelets_partuni 136).
- The seed's labels `def:opDalpha`, `def:opE`, `def:opM`, `ex:psf`, `ex:legendre_polynomials`, `ex:bspline_recursion`, `ex:fs` and `prop:vsmra_real_FT`/`FD` exist only in these comments.
- Safe to delete. 1011–1028 depends on B7.

## D — Typos and LaTeX

- **D1** "defintion" (184, 189, 196, 201).
- **D2** `cor:opTrn_linear`/`cor:opDil_linear` (361–363, 382–384) were copied from `thm:L_prop`:
  - quantifiers ∀x ∈ X and xₙ ∈ X → f, g ∈ `\clFrc`;
  - `\opL\fg` → `\opTrn\fg` / `\opDil\fg`.
- **D3** `prop:DjTnfg` (403): ∀f → ∀f, g.
- **D4** `prop:wavstrct_BTD` (842–846): row 2 ∀n → ∀j; rows 3–5 drop the spurious ∀n ∈ ℤ.
- **D5** IPSF proof:
  - 1244: 2π/T → 2π/τ;
  - 1264, 1268: Tk → τk;
  - 1301: τ/√(2π/τ) → τ/√2π (the factor is √τ·√(τ/2π));
  - 1303: duplicate annotation;
  - 1213: stray leading `\\`.
- **D6** Zak remark (1322): (Zf)(t, ω) with x on the right-hand side.
- **D7** `ex:TD_wavelets` (1450): αₙ → α_{k,n}.
- **D8** `ex:TD_gt` (1437–1438): "∀x ∈ ℝ" on the analysis row, where x is the integration variable.
- **D9** `prop:Fsum_af` (986–990): the hypothesis names f, but the box uses φ.
- **D10** 500: `\prop{unitary}` → `\prope{unitary}`.

## Not part of this branch

- `pwspace.tex`: `def:PW` (40) uses angular bandwidth (∫ over [−σ, σ] in ω), but `thm:cardinalSeries` (89) uses Hz (1/τ ≥ 2σ). The same labels are defined in `sampling.tex`.
- `mra.tex:260`: T^{−n}DʲTᵏ = DʲT^{k−2n} is right only for j = 1. The correct form is k − 2ʲn.
- `def:setind` references in abcstat (pwrspec, spline), which includes neither relation nor transop.
- `pwspace.tex:370` `thm:ipsf` is undefined in abcssp (in the log) and msdsams.
- `fs.tex` `thm:opFSi` proof: Carleson gives a.e. convergence, not convergence everywhere.
- `wavelets_partuni.tex:168–171` concludes Σₙ Tⁿφ is constant via `prop:opD_constant` without showing that the periodization is continuous, which hypothesis (2) requires. It needs continuity, for example from φ continuous with Σₙ Tⁿφ converging uniformly on compacts, or a different argument.
- Callers of the PSF and IPSF, after B1. `thm:psf` and `thm:ipsf` are now the coefficient forms; the pointwise and operator forms are `cor:psf` and `cor:ipsf`. These callers use the pointwise or operator form, so they should cite the corollaries and meet their hypotheses (Σ\|F(2πk/τ)\| < ∞, or Σ\|f(nτ)\| < ∞, plus continuity for equality everywhere):
  - `partuni.tex:91, 106`;
  - `wavelets_partuni.tex:137, 163, 178` (operator form, `\opS_2`);
  - `wavelets/wavseq.tex:453–503`;
  - `pwspace.tex:370`;
  - `isi.tex:382, 1075, 1716`;
  - `pwrspec.tex:145`;
  - `fourierf.tex:359, 391`.

  The partition-of-unity callers (partuni, wavelets_partuni) only need "Σₙ f(x − n) constant a.e. ⇔ F(2πk) = 0 for k ≠ 0", which follows from `thm:psf` directly. `harFour.tex:741` already uses the coefficient form and is fine.
- `fs.tex` `def:opFS` (71): the domain is "periodic functions in L²(ℝ)", and that set is {0}. It should be L²(0, τ), or locally integrable τ-periodic functions with the L² restriction on the range. The B1 proofs avoid citing it for this reason.
- `pwrspec.tex:336` (Riesz-basis lemma `ilem:rbasis_S_aw`) applies `prop:Fsum_af` to general ℓ² sequences. After B5 that proposition needs a ∈ ℓ¹. The lemma should apply it to finitely supported sequences and extend to ℓ² by density, using the bounds it is proving.

## Token usage (estimate)

| Item | Tokens (approx.) |
|---|---|
| Reading transop.tex (1585 lines) and seed / harFour doc | 45k |
| Cross-reference and book-mapping scripts and output | 25k |
| Numerical check script and output | 12k |
| Logs, .ilg, caller checks | 20k |
| Reasoning and this document | 30k |
| Applying A–D (proposals, edit scripts, re-reads, PSF coefficient re-check) | ≈250k |
| Pre-merge builds and log checks | 15k |
| **Total** | **≈395k** |

## Speed comparison

An experienced analyst would need about 1½–2 working days for this audit. That covers reading 1585 lines with the proofs, writing and debugging quadrature checks for about 40 identities, and mapping citations across 8 books. Claude Code took about 1 hour of wall-clock time to reach the same point: findings written, nothing yet applied. Applying the fixes is another 2–3 days for a human: the PSF/IPSF rewrite, the new proofs, guards across 8 books, and two full builds with log triage. Claude Code took about 4–5 hours, most of it waiting on review of each item.

## Future direction

- Decide B1 first, because A8, A9, B8 and the callers in six chapters depend on it. Choosing B1(a) also fits harFour's `lem:sfixceq`.
- B4(b) removes transop's whole Laplace dependency, about 15 guards. `prop:wavstrct_BTD` could then move to laplace.tex, where it belongs.
- Next audit candidates: `mra.tex` (it leans on transop and has the j = 1 commutator slip), then `pwspace.tex`/`sampling.tex` (duplicate labels, bandwidth convention).
