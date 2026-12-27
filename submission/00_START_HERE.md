# Laughlin gaps on flat tori · Private audit package

**27 December 2026 · Research proposals for independent review**

The principal question is whether a uniform fermionic cylinder gap transfers to the full periodic interaction at *every* width. Start at filling \(1/3\). The proof is short enough to examine separately from the longer boson calculation and from the cylinder certificates.

**For another reviewer**, send the ZIP and ask them to follow [Torus_Audit_Prompt.md](Torus_Audit_Prompt.md). **For reading**, open [Torus_Audit_Reader.pdf](Torus_Audit_Reader.pdf). Its first page links to three notes. The original PDFs and editable LaTeX are in [proofs](proofs/). Each proof has its own equation numbers.

## Claims to decide separately

| Combined PDF | Claim under review | Essential inputs |
|---|---|---|
| 2–7 | The full fermionic \(V_1\) gap on flat tori, in both pair units, is at least \(\gamma-O(M^{-1/12})\) as flux \(M\) grows. Uniform in shape, common twists and \(2\le N\le M\). | Full-line cylinder **projector** inequality with a common \(\gamma>0\), plus enough exact zeros. The stated \(\gamma=1/100\) uses a computer-assisted cylinder proof. |
| 8–9 | A direct derivation of the familiar genus-one Laughlin dimension for exponents 2 and 3. | Holomorphic lowest-Landau-level sections and elementary theta-function identities. At \(M=3N\), page 8 supplies the three independent sections needed for the preceding proof. |
| 10–24 | Direct boson \(V_0\) argument, both gap ratios at least \(0.0106\) for every flux and \(N\ge2\), plus ordered disjoint-pair remainders. | Folded positive forms, occupation comparison and row lemma. For \(4\le M\le7\) also the kernel count and 450 exact finite matrices. |
| 18–20 | Separate direct fermion result, both ratios at least \(2/3\) for \(M\ge5,\ e^{-\kappa^2}\le1/16\). | Thin-region constraints and exchange estimates in §8 of the spectator note. Independent of the all-width transfer. |

Here the two ratios are \(\operatorname{gap}(\widehat H)\) and \(\operatorname{gap}(H)/\Lambda\), with \(\Lambda\) the smallest positive physical pair eigenvalue on the **same** torus. The gap means the lower edge of the positive spectrum above the full kernel. The finite-size torus estimate in the first row is asymptotic, with no effective threshold supplied. A fixed strictly positive starting circumference gives a physical path to the square. The normalized path also reaches the commuting endpoint. No bound on uniform quasi-local spectral flow or a driving time is claimed.

The final research suggestions in §9 of the spectator note predate the six-page transfer. Transporting the full four-particle spectator comparison directly remains a distinct problem. The transfer instead uses the completed cylinder theorem and a fermionic attenuation channel. No other torus gap theorem enters that deduction.

## Reading and replay

1. Read the transfer and try to derive its decisive estimates independently. [AUDIT_MAP.md](AUDIT_MAP.md) maps the equations to hypotheses, possible failure modes and tests.
2. See [INPUTS.md](INPUTS.md) for the original Seidel–Tang cylinder arguments, the smaller analytic alternative, the provenance of the selected files and the exact matching of normalizations.
3. See [PRIOR_WORK.md](PRIOR_WORK.md) for public links, attributions and unresolved overlap questions. External articles are linked. The local proof and arithmetic review can proceed offline.

From this folder after unzipping, run the following commands as needed. Python 3.9 or later, with assertions enabled, suffices for the checksum and exact runs.

```sh
python3 -B replay.py hashes
python3 -B replay.py torus
python3 -B replay.py inputs
python3 -B replay.py diagnostics
```

- `python3 -B replay.py` combines `torus` and `inputs`. The first covers finite arithmetic in the direct proof, row comparisons and small counts. The second runs the supplied cylinder checks.
- `diagnostics` additionally requires NumPy and SciPy. It covers the fermionic transfer identities, star, original rectangular probe, bosonic shear comparisons and a separate high-precision cylinder cross-check. `all` runs both groups and diagnostics. Rounding can vary across machines.
- [logs/exact.txt](logs/exact.txt) and [logs/diagnostics.txt](logs/diagnostics.txt) record the two runs. No package installation, downloads or remote computation are built into the runner. It verifies 31 upstream source checksums at the start. `hashes` also checks all listed files in this package, excluding the manifest itself. Compare a fresh copy before editing.
- The tests establish the stated finite calculations or probe identities. **None proves the uniform torus transfer.** In particular the fermionic all-width argument has no finite matrix certificate of its own.

To rebuild a note, run `pdflatex -no-shell-escape -halt-on-error` twice on its TeX file in a working copy of its directory. Compile `proofs/Torus_Audit_Reader.tex` from `proofs/` after the three individual PDFs. The combined reader embeds their pages, so the individual PDFs retain the original live citations and equation links.
