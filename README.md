# Laughlin gaps on flat tori

**Alexander Seidel and Xiang Tang** · v0.1-draft · 27 December 2026

Do the full Laughlin parent Hamiltonians stay gapped as a thin torus opens into a square? These research notes give two arguments for a size-independent spectral gap along that path, starting at **any fixed positive circumference**. The pair-projector formulation also includes the commuting thin-torus endpoint.

[Results and proof overview](TORUS_RESULTS.md) · [Collected proofs (PDF)](submission/Torus_Audit_Reader.pdf) · [Review record](docs/REVIEW.md) · [Sources and AI assistance](docs/PROVENANCE.md)

## Results

The bounds below apply both to the gap for the sum of pair-range projectors and to the physical gap divided by the smallest positive two-particle energy on the same torus.

| Interaction | Argument | Scope |
| --- | --- | --- |
| Bosonic $V_0$ | [Direct spectator bound](submission/proofs/Torus_Spectator.pdf) | At least $0.0106$ at every flux, with positive ordered disjoint-pair remainders. Two ground states at filling $1/2$. |
| Fermionic $V_1$ | [Transfer from the full cylinder](submission/proofs/Fermion_Transfer.pdf) | A uniform cylinder projector bound $\gamma$ gives $\gamma-O_\gamma(M^{-1/12})$ at flux $M$, uniformly in shape, common twists and particle number. Three ground states at filling $1/3$. |
| Both statistics | [Exact kernel count](submission/proofs/Kernel_Count.pdf) | At every finite flux the count agrees with the cyclic exclusion count, including excess flux. |

For fermions the [cylinder input](submission/INPUTS.md) must hold at every circumference in every finite particle sector. Its quantitative proof is computer assisted. The [rank and compactness argument](TORUS_RESULTS.md#uniformity-over-all-fluxes) gives a positive constant valid at **all** fluxes. Its value at small flux remains unspecified. The numerical guarantee of $0.01$ applies at sufficiently large flux.

The physical gap can lose its energy scale at zero circumference. The results concern spectral gaps and ground-space ranks. A uniform driving time or quasi-local spectral flow to the square would require additional arguments.

## Reviews and refinements

The [first audit](docs/Torus_Audit.pdf) proposes a [localized transfer estimate](review/strengthening.md) with error $O_\gamma(M^{-1/4})$. [Xiang Tang’s audit](xiang/Laughlin-Torus-Gap-Audit.pdf) of [the original revision](https://github.com/aseidelusa/laughlin-torus-gap/tree/5febd17a12eb553da123937cbe84b7724b35104b) supports the submitted results and that refinement. His additional proposals include a [bosonic bound of $1/90$](xiang/boson_90.md) and a sufficient fermionic flux of $10^{30}$ given the full-line bound $0.0102$. These proposals are recorded separately for further scrutiny.

This is a public research draft. The dated proofs and reviews retain their original wording, including historical labels such as “private” and requests for review. The reviews are part of the research process. No external peer review, formal proof verification or claim of priority is implied.

## Reproduce the checks

Run from the repository root with Python 3.9 or later and assertions enabled. The first three commands use the standard library. The complete replay also requires NumPy and SciPy.

```sh
python3 -B verify.py hashes
python3 -B verify.py core
python3 -B verify.py xiang
python3 -B verify.py all
```

The full run includes the independent all-momentum checks and numerical diagnostics. For those parts alone use `independent` or `diagnostics`. Use `python3 -B verify.py pdf` to rebuild both reviews in `build/` with pdfLaTeX. The scripts test the finite certificates and stated numerical budgets. The analytic estimates and kernel argument require mathematical review.

## Citation and reuse

Please cite Alexander Seidel and Xiang Tang, *Laughlin gaps on flat tori*, v0.1-draft (2026). See [citation metadata](CITATION.cff), [release notes](CHANGELOG.md) and [licenses](LICENSE.md). The code is under MIT. Original research documents, data and certificates are under CC BY 4.0.
