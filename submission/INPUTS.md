# Inputs and provenance

## The one dynamical assumption for the fermion transfer

The full orbital line is \(\mathbb Z\), the circumference is \(2\pi/\kappa\) and \(\ell_B=1\). In [the cylinder proof](inputs/fermionic_v1/cylinder/fermion_cylinder.pdf), Theorem 1, \(Q_s\) sums over **ordered** pairs with weight \((i-j)e^{-\kappa^2(i-j)^2/4}\). The exact dictionary to [the transfer](proofs/Fermion_Transfer.pdf), Eq. (1), is
\[
 D_s=\frac{\kappa^{3/2}}{(2\pi)^{1/4}}Q_s,\qquad
 L_s=\sum_{r\equiv s\bmod2}\sqrt{2/\pi}\,\kappa^3r^2 e^{-\kappa^2r^2/2},
 \qquad q_s=D_s/\sqrt{L_s}.
\]
Consequently the cylinder operator in the cut argument is
\(\widehat H_{\rm cyl}=\sum_s q_s^\dagger q_s\).
The hypothesis is the lower bound \(\widehat H_{\rm cyl}^2\succeq\gamma\widehat H_{\rm cyl}\) for every \(\kappa>0\) and every finite particle count. The zero- and one-particle sectors are trivial. The attenuated state has a distribution of particle counts. One may apply the inequality by linearity sector by sector. A density-specific estimate, a hard-wall chain estimate or the physical bound alone would leave a missing comparison.

| Input | Where to read | Scope of its replay |
|---|---|---|
| Quantitative \(\gamma=1/100\) | [Fermionic cylinder source](inputs/fermionic_v1/cylinder/fermion_cylinder.tex), especially Theorem 1, §§4–8 and the arithmetic and integer appendices | [verify.py](inputs/fermionic_v1/cylinder/verify.py) with [checks](inputs/fermionic_v1/cylinder/checks/), including `data.json`. Checks scalar budgets, 23 quartet pivots and 122 intermediate matrices. The independent parser compares the printed integers with the data file. |
| Smaller positive analytic \(\gamma=1/M_{3/4}\) | [Coverage note](inputs/fermionic_v1/cylinder_zero_mode/RANGE_COROLLARY.pdf), [continuation](inputs/fermionic_v1/cylinder_zero_mode/continuation/CONTINUATION_DERIVATION.pdf), [preceding criterion](inputs/fermionic_v1/cylinder_zero_mode/predecessor/DERIVATION.md), wide appendix of the cylinder paper and [planar reading copy](inputs/fermionic_v1/analytic/Fermionic_V1_Human_Checkable_Proofs.pdf) | [verify.py](inputs/fermionic_v1/cylinder_zero_mode/verify.py) compares the two finite checkers with their expected outputs and checks endpoint arithmetic. The analytic inequalities, including reevaluation at cap \(3/4\), need review. \(M_{3/4}\) is a fixed large cost, unrelated to flux. |
| Earlier bosonic reference | [Boson cylinder proof](inputs/bosonic_v0/cylinder/cylinder.pdf) and [source](inputs/bosonic_v0/cylinder/cylinder.tex) | [verify.py](inputs/bosonic_v0/cylinder/verify.py) checks the earlier cylinder arithmetic. The degree-twelve and winding estimates in the torus proof have their own checker. |

The transfer uses a fixed positive \(\gamma\). Substitution of the smaller analytic constant changes the asymptotic coefficient and the required flux threshold. The proof of a qualitative path would still go through if the analytic input and the proposed transfer both hold. The analytic coverage note uses \(\sqrt{\log(4/3)}<\sqrt2\pi/8\) to overlap the wide estimate and the continuation.

## Provenance of the local copies

- The two torus notes, their TeX and `verify_torus.py` are the original 27 December research outputs for this investigation. `Kernel_Count`, the reader, the review guides, the additional tests and the combined runner are additions for this audit. These are AI-assisted research materials for independent checking.
- The authors' supplied torus brief contains the full bosonic cylinder source and a fermionic excerpt. The full fermionic source in this package includes that excerpt. [brief_probe.py](inputs/brief_probe.py) and [brief_output.txt](inputs/brief_output.txt) preserve the supplied rectangular diagnostic and its reference output. Its finite windows can change last digits.
- The Seidel–Tang input set was assembled from the supplied source, the saved 15 December fermionic draft, and the code and proof additions in the authors' `laughlin-cylinder-v0.6-draft.patch` and `laughlin-cylinder-v0.7-draft.patch`. Each `SOURCE_SHA256SUMS` lists only the included files from the respective upstream manifest. All 31 entries match those hashes, including the two principal TeX sources. The supplemental 2 December planar reading copy is separately included for the analytic route. The PDFs of the input papers were typeset locally from the included TeX.
- This is a selection of proof dependencies. The complete upstream repository, exploratory logs, optional unrelated improvements and external literature PDFs are outside the package. Some historical links in upstream sources refer to their original repository layout. The public [pinned tree](https://github.com/aseidelusa/laughlin-spectator-formalism/tree/59d97f250f8a9876b5d9d235f772ff7bbad5dc54) and [source archive](https://github.com/aseidelusa/laughlin-spectator-formalism/archive/59d97f250f8a9876b5d9d235f772ff7bbad5dc54.zip) provide context. The local checks use only the files supplied here. In a complete upstream tree the wider command is `python3 scripts/verify_all.py cylinder`.
- The rank supplement derives the known genus-one dimension. It makes no claim of priority for the formula. External comparisons and their limits are in [PRIOR_WORK.md](PRIOR_WORK.md).
