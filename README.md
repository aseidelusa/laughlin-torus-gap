# Laughlin gaps on flat tori

**Private research draft · 27 December 2026 · Awaiting Xiang Tang’s review**

The question is whether the full Laughlin parent Hamiltonians stay uniformly gapped as a thin rectangular torus opens into a square. The two arguments below cover different particle statistics. The accompanying AI-assisted audit found no fatal step. Mathematical review by the authors is pending.

[Read the proofs](submission/Torus_Audit_Reader.pdf) · [Read the technical audit](docs/Torus_Audit.pdf) · [Review checklist](docs/REVIEW.md) · [Sources and attribution](docs/PROVENANCE.md)

## What to check first

| Problem | Proposed conclusion | Start here |
|---|---|---|
| Fermions at filling 1/3 | Three ground states along the path. The all-width proof transfers a uniform cylinder projector gap to the torus, with an error of order $M^{-1/12}$ at flux $M$. | [Six-page transfer](submission/proofs/Fermion_Transfer.pdf), especially (5)–(13), then [kernel count](submission/proofs/Kernel_Count.pdf) |
| Bosons at filling 1/2 | Two ground states along the path. The direct proof proposes a lower bound of 0.0106 in both pair units at all fluxes, plus positive disjoint-pair terms. | [Spectator proof](submission/proofs/Torus_Spectator.pdf), §§1–7 and Appendix A |
| Optional refinement | The audit proposes an improved fermionic error of order $M^{-1/4}$. The baseline argument stands independently. | [Separate derivation](review/strengthening.md), also Appendix C of the audit |

Both pair units refer to the gap of the sum of pair-range projectors and the physical gap divided by the least positive pair energy on the same torus. The estimates concern the whole kernel complement, including other particle sectors, shears and common twists. The physical path starts at any fixed positive circumference. The projector path includes the commuting Tao–Thouless endpoint. A uniform spectral gap alone does not establish uniform quasi-local spectral flow.

## Replay offline

Use Python 3.9 or later with assertions enabled. The first two commands require only the standard library. The complete run also needs NumPy and SciPy.

```sh
python3 verify.py hashes
python3 verify.py core
python3 verify.py all
```

The `core` run covers the submitted exact arithmetic, cylinder checks, threshold calculation and two-field reserves. To run just the independent all-momentum check, use `python3 verify.py independent`. Use `python3 verify.py diagnostics` for the separate numerical comparisons. The finite tests leave the analytic estimates and their interpretation to the reader. Rebuild the review with `python3 verify.py pdf` if pdfLaTeX is available. The output goes to `build/audit.pdf`.

## Working convention

The [submission](submission/) and [review](review/) directories preserve the two original snapshots. Place subsequent revisions outside those directories so the archived checks remain reproducible. The [submission guide](submission/00_START_HERE.md) and [audit guide](review/README.md) document their original commands. The authors will decide on release after review.
