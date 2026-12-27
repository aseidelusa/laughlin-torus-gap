# Independent Laughlin torus gap checks

Private audit of [5febd17a12eb553da123937cbe84b7724b35104b](https://github.com/aseidelusa/laughlin-torus-gap/tree/5febd17a12eb553da123937cbe84b7724b35104b), 27 December 2026.

## Run the supplementary checks

Use Python 3.9 or later with assertions enabled and a local checkout or extracted archive of the revision above. From the extracted checks directory run

    python3 -B run-checks.py /path/to/laughlin-torus-gap

The path is the repository directory containing verify.py and submission/. The standard library suffices. The runner reads a single data file from the original repository and checks its digest before starting. No repository modules are imported. Compare with results.log. All calculations are offline.

| File | Purpose |
| --- | --- |
| residual_test.py | Reconstruct the bosonic residual by Euler differentiation and interpolation. Test the effect of six-decimal rounding. |
| boson_ordered.py | Check all 1,750 ordered-tensor compressions. The runner supplies 68 for a threshold of 0.68. The standalone default is 49. |
| boson_90.py and boson_90.md | Check and explain the 1/90 variant, using the original radial, folding and interpolation arguments. |
| cylinder_interval.py | Rebuild the 23 quartet pivots and 122 Bernstein matrices with outward dyadic arithmetic and exact elimination. |
| cylinder_scalar.py | Check the proposed 0.01028 coefficient with the original matrix inequalities and tail majorants. |
| transfer_bound.py | Check the rational bounds in Appendix A, assuming the full-line estimate and the analytic inequalities in that appendix. |

## Repository replay

In the original repository, with NumPy and SciPy available, run

    python3 -B verify.py all

The captured output is repository-replay.log, with the machine-specific absolute Python executable replaced by python3. The 450 symmetry-reduced bosonic tests form a subset of the 1,750 all-momentum tests. Floating-point diagnostics may differ slightly across platforms. Neither numerical probes nor script success establishes the operator identities, holomorphic argument or uniform estimates.

## Report and integrity

Laughlin-Torus-Gap-Audit.tex contains the full source of the report, including Appendix A. Compile it twice with pdfLaTeX. The supplementary checks and their logs are included. The underlying private repository, its certificate data and third-party manuscripts are omitted. SHA256SUMS lists the other members of this archive.

The audit supports the submitted statements. The stronger constants and explicit flux estimate on page 9 and in Appendix A are proposed refinements for separate review.
