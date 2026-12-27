# Sources and attribution

## Preserved inputs

The first two archives are preserved under separate directories. [SNAPSHOTS.sha256](../SNAPSHOTS.sha256) covers all 87 extracted files. The [third archive’s manifest](../xiang/SHA256SUMS) covers the twelve other files in Xiang Tang’s supplement. Its PDF was compiled separately from the included source. The ZIP containers are omitted.

| Input | Location | Archive SHA-256 |
|---|---|---|
| Torus_Audit_2026-12-27.zip | [submission](../submission/) | `54639ce49fcc0e6e73daf10acc064bbdbcafac54984f2ed793d43db3046dc610` |
| Torus_Audit_Supplement.zip | [review](../review/) | `ee4f8206fdf7e769c92e017a351ff3706b7d38d953d66fa9c28c8eeb440b2d8d` |
| Laughlin-Torus-Gap-Checks.zip | [xiang](../xiang/) | `daaac431a443886e4de8d1c739895c5d00af3f8627095fc2e70d52c7b90e295d` |

The [audit PDF](Torus_Audit.pdf) was compiled from the supplement's [LaTeX source](../review/audit.tex). The numerical and analytic versions of the Seidel–Tang cylinder input are described in the [input guide](../submission/INPUTS.md). The original [Seidel–Tang archive](https://doi.org/10.5281/zenodo.25360643) contains the earlier cylinder work. The [second report](../xiang/Laughlin-Torus-Gap-Audit.pdf) reviews [5febd17](https://github.com/aseidelusa/laughlin-torus-gap/tree/5febd17a12eb553da123937cbe84b7724b35104b). Its proposed bounds are identified in [the review record](REVIEW.md).

## Authorship and AI assistance

Alexander Seidel and Xiang Tang are the authors of this research release. Tang supplied the independent audit and supplementary calculations in `xiang/`. ChatGPT and Codex (OpenAI) assisted with mathematical exploration, drafting, proof analysis, computation, verification and preparation of the archive. The authors are responsible for the research claims. The audits are internal technical reviews. This draft has neither external peer review nor formal certification.

## Counting on the torus

The [kernel note](../submission/proofs/Kernel_Count.pdf) gives an elementary derivation. The count for quasiholes appears in [Fayyazuddin and Li (1996)](https://arxiv.org/pdf/cond-mat/9506032#page=4). The cyclic count including zero excess flux appears in [Seidel and Yang (2011), note 49](https://arxiv.org/pdf/1103.1903#page=15). The rank theorem for the Laughlin bundle gives the same expression at genus one in [Klevtsov and Zvonkine (2025)](https://arxiv.org/pdf/2506.20363#page=24).

## Literature updates after the original submission

Read pp. 7–8 of the [audit](Torus_Audit.pdf) alongside the [original comparison](../submission/PRIOR_WORK.md). The original access caveats are preserved in the snapshot. Subsequent checks located both the Gu and Canli pages.

- [Gu, revision 11](https://gjf-web.github.io/Jinfu-Gu-Research/laughlin-torus-gap/) is a methodological antecedent for the smooth attenuation and continuation arguments. Compare §21 of the cylinder argument separately from the large-shortest-period torus result.
- [Canli, version 3](https://github.com/arhancanli/physics-papers/tree/main/laughlin-contact-gap) treats the bosonic interaction with a lower cutoff on the shortest period. [spqlife](https://github.com/spqlife/laughlin-double-collision-gap) also gives a disjoint-contact comparison under different geometric and filling hypotheses.
- [Open Quantum Problems B14](https://openquantumproblems.com/p/B14) describes an unattributed planar-to-torus argument using localized first and second moments, conditional on the planar inequality and restricted to sufficiently large shortest period. The publicly reported scope leaves the thin-to-square path unresolved. Comparison with the complete underlying proof remains open.

The question of priority should be assessed separately for the geometric scope, the method, and the constants.
