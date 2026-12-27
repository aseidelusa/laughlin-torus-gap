# Review record

The two reviews concern the 27 December 2026 proofs in [submission](../submission/). The source, numerical checks and review transcripts are preserved for reproducibility.

## First audit

[Report](Torus_Audit.pdf) · [Source and calculations](../review/) · [Localized transfer estimate](../review/strengthening.md)

This audit covered the normalization, lifting phases, contraction, attenuation and spectral rank argument for fermions. It checked the bosonic exchange and occupation estimates, the finite-flux compressions in all momenta, and the separate thin-fermion proof. Its optional rate improvement uses a joint norm over the pair labels. The original transfer is independent of this refinement.

## Xiang Tang’s independent audit

[Report](../xiang/Laughlin-Torus-Gap-Audit.pdf) · [Checks and logs](../xiang/) · [Audited revision 5febd17](https://github.com/aseidelusa/laughlin-torus-gap/tree/5febd17a12eb553da123937cbe84b7724b35104b)

Tang found no proof-breaking error in the four submitted results. His report covers the following points.

| Pages | Finding |
| --- | --- |
| 2–4 | The averaged moment comparison excludes a test level. The exact dimension exhausts the low spectral projection along the path. |
| 5–6 | The direct boson estimates and the separate thin-fermion estimate pass. The bosonic quartic coefficients need the printed precision. Six-decimal rounding can reverse four residual signs. |
| 7–8 | The full-line numerical input uses a computer-assisted proof. The localized transfer rate is supported under the same cylinder hypothesis. |
| 9–12 | The stronger bosonic and cylinder coefficients and explicit flux budget are new proposals. The conditional flux estimate uses $0.0102$ and does not require $0.01028$. |
| 13 | Reproduction instructions, prior work and limits of the review. |

The supplementary runner independently reconstructs 1,750 finite bosonic blocks, 23 quartet pivots and 122 intermediate matrices. It reads only the original integer cylinder data from the proof package. The [report](../xiang/Laughlin-Torus-Gap-Audit.pdf) explains the analytic steps beyond the scripts. The smaller, qualitative cylinder argument received less scrutiny than the quantitative route.

## Interpretation

These reviews are technical checks within the project. The proposed numerical improvements remain separate from the original statements. For the finite-flux corollary and the scope of the physical and normalized paths, see [the proof overview](../TORUS_RESULTS.md). For literature and attribution, see [provenance](PROVENANCE.md).
