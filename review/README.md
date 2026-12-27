# Laughlin torus audit

The accompanying PDF contains the full review. The numbered pages use the equation numbers in each standalone source. The three appendices are also available here as cylinder.md, spectator.md and strengthening.md. The last is an optional new derivation. The explicit flux bound uses the submitted rate.

## Reproducing the calculations

The supplied archive was Torus_Audit_2026-12-27.zip, SHA-256 `54639ce49fcc0e6e73daf10acc064bbdbcafac54984f2ed793d43db3046dc610`. It remains separate from this supplement. Set PKG to the unpacked directory containing replay.py and run these commands from the review directory. Use Python 3.9 or newer with assertions enabled. The review used Python 3.9.25, NumPy 1.23.5 and SciPy 1.9.3.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PKG=/path/to/Torus_Audit_2026-12-27
python3 -B "$PKG/replay.py" hashes
python3 -B "$PKG/replay.py" exact
python3 -B "$PKG/replay.py" diagnostics
python3 -B threshold.py
python3 -B cylinder_reserves.py
python3 -B spectator_check.py
python3 -B cylinder_fields.py "$PKG/inputs/fermionic_v1/cylinder"
python3 -B fusion_check.py
python3 -B landau_test.py
```

The first two runs are recorded together in exact_run.log. The supplied diagnostics are in diagnostic_run.log. Each additional script has its own .txt or .log output. Floating-point output can vary across systems.

| Script | What is checked |
|---|---|
| threshold.py | Rational arithmetic for the conservative sufficient flux on page 6. Requires the operator estimates in the review. |
| cylinder_reserves.py | Exact two-field planar reserves via a different polynomial basis. |
| spectator_check.py | Small-flux blocks in all momenta, wide coefficients, leading exchange signs and six moment bounds. A numerical basis proposal is tested by exact integer congruence. |
| cylinder_fields.py | Four-particle quadrature compared with the trimer coefficients in the supplied checker, including a deliberate phase reversal. |
| fusion_check.py | Twisted boundary laws, continuum derivative contact and kernel counts with Gauss–Legendre quadrature at fluxes 2 through 10. |
| landau_test.py | Alternate lift recurrence and rectangular quadrature. Separate many-body sums for the physical, periodized and projector operators. |

The last three tests are diagnostics. No inference from a sampled spectrum is needed for a uniform estimate. The supplied replay and cylinder_fields.py execute Python from the original package. The other added checks have no imports from that package.

## Rebuilding the review

The three LaTeX fragments are included. To regenerate them after editing the Markdown appendices, run `python3 -B format_addenda.py`. Compile audit.tex twice with `pdflatex -no-shell-escape -halt-on-error audit.tex`. The report links to the public sources used for the literature check. The supplement contains no downloaded papers.

