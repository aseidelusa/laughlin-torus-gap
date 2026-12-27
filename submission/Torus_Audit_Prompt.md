# Independent audit of the Laughlin torus arguments

Please audit the attached research package as a skeptical mathematical physicist. Start with **the fermionic torus transfer**. I want to know exactly what survives a serious attempt to disprove it. Give me a verdict even if you can only settle part of the claim. Keep this work private. Use local calculations and public literature searches with public terms only. No external upload, cluster, credentials, repository changes or publication.

## First pass

Read `proofs/Fermion_Transfer.tex` or pages 2–7 of the combined reader. Reconstruct the proof before reading the suggested checks or trusting the logs. Assume initially the following single dynamical input. On the full infinite orbital line, for every circumference and every finite particle count, the sum of orthogonal two-body range projectors satisfies
\[
\widehat H_{\rm cyl}^{\,2}\succeq\gamma\widehat H_{\rm cyl}
\]
with the same positive \(\gamma\). Work first at \(M=3N\) on a rectangle. The three Laughlin sections may be used in this pass. Do we get a size-uniform positive gap along the full path from any fixed thin circumference to the square? Is the commuting endpoint included in projector units? Does the stronger quantitative statement \(\gamma-O(M^{-1/12})\) follow? Separate the conclusions.

## What to try to break

1. Reconstruct physical fusion and the two normalizations from Landau orbitals. Derive the winding phases at odd flux as well as even flux. Distinguish the periodized normalized sum \(K\) from the actual torus pair-projector sum. Check the comparison on the common kernel complement.
2. Re-derive (4)–(7) and (9) independently. In particular, test the sign and coefficient of the single contraction, the lift of the common orbital, the star norm on arbitrary auxiliary vectors, and the CAR channel on a torus state with correlations. Compare normal ordering before and after inserting filters. Keep pair emission outside the retained window in the second moment.
3. Check (10)–(13) with \(R\) as large as order \(\sqrt M\). Track all powers of \(M,R,\delta,N\), operator domains, midpoint multiplicities, and the sums over aliases. Can the disjoint term be absorbed if it is arbitrarily large? Does the proof silently assume a bound on the number of particles or contacts?
4. Derive the low-energy alternative explicitly. Either exclude the entire positive branch near zero by a rank argument or identify the first missing step. Check the endpoint at fixed flux, the passage to varying flux, and the use of compactness for finitely many sizes. Verify the two-page `proofs/Kernel_Count.tex` independently for shear, arbitrary common twists and all fillings.
5. If any step fails, give the smallest precise failure, an example if possible, and a repair. If uniformity near the square is the only issue, try the proof for \(\kappa\ge\kappa_0>0\) first. Identify which results follow from that restricted argument alone and which need another theorem.

## Second pass

- Match the assumed input to the exact operators in `inputs/fermionic_v1/cylinder/fermion_cylinder.tex`. Check the all-sector quantifiers and the normalization. Assess the computer-assisted \(1/100\) and the smaller analytic constant separately. Do not spend the first pass rechecking the entire cylinder paper.
- Independently audit `proofs/Torus_Spectator.tex`. Assess the bosonic all-width bound and disjoint remainder, the small-flux supplement, and the stronger direct fermionic thin estimate. Section 9 is an earlier research direction. A failure of one argument need not affect the other. If time is limited, state which parts you did not check.
- Reproduce the relevant arithmetic, then scrutinize the correspondence of the code to the equations. The logs give reproducibility checks only. Identify any step still supported solely by sampling or an unverified analytic bound.
- Search for an earlier equivalent periodic result, including recent revisions, repositories and unpublished manuscripts that are publicly accessible. Read `PRIOR_WORK.md` for specific leads. Compare the geometry, units, sectors, hypotheses and quantifier order. Credit Gu's attenuation method. Check whether the separate strip-window argument already entails the result. Distinguish a matching theorem, a proof requiring another new lemma, and an overlap in method. State access limitations.

## Please return

Lead with the strongest statement you can defend. Give separate verdicts for the one-third path, the all-shape and all-sector extension, the numeric coefficient, and the direct spectator claims. For every objection, give the file, equation or section, the reason, and a proof or counterexample where possible. Distinguish verified facts, assumptions, repairable gaps, decisive failures, and numerical evidence. Say exactly which prior result, if any, makes the main claim redundant. A uniform spectral gap, uniform quasi-local spectral flow, and a classification of phases are different claims.
