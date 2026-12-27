# Sources and attribution

## Preserved inputs

The two archives were unpacked into separate commits. The ZIP containers are omitted. The file contents match the original archives. [SNAPSHOTS.sha256](../SNAPSHOTS.sha256) covers all 87 extracted files.

| Input | Location | Archive SHA-256 |
|---|---|---|
| Torus_Audit_2026-12-27.zip | [submission](../submission/) | `54639ce49fcc0e6e73daf10acc064bbdbcafac54984f2ed793d43db3046dc610` |
| Torus_Audit_Supplement.zip | [review](../review/) | `ee4f8206fdf7e769c92e017a351ff3706b7d38d953d66fa9c28c8eeb440b2d8d` |

The [audit PDF](Torus_Audit.pdf) was compiled from the supplement's [LaTeX source](../review/audit.tex). The numerical and analytic versions of the Seidel–Tang cylinder input are described in the [input guide](../submission/INPUTS.md). The proof proposals and audit used AI assistance. The repository organization and replay wrapper were prepared with OpenAI Codex. This snapshot records a working draft without a claim of external peer review or formal certification.

## Literature updates after the original submission

Read pp. 7–8 of the [audit](Torus_Audit.pdf) alongside the [original comparison](../submission/PRIOR_WORK.md). The original access caveats are preserved in the snapshot. Subsequent checks located both the Gu and Canli pages.

- [Gu, revision 11](https://gjf-web.github.io/Jinfu-Gu-Research/laughlin-torus-gap/) is a methodological antecedent for the smooth attenuation and continuation arguments. Compare §21 of the cylinder argument separately from the large-shortest-period torus result.
- [Canli, version 3](https://github.com/arhancanli/physics-papers/tree/main/laughlin-contact-gap) treats the bosonic interaction with a lower cutoff on the shortest period. [spqlife](https://github.com/spqlife/laughlin-double-collision-gap) also gives a disjoint-contact comparison under different geometric and filling hypotheses.
- [Open Quantum Problems B14](https://openquantumproblems.com/p/B14) describes an unattributed planar-to-torus argument using localized first and second moments, conditional on the planar inequality and restricted to sufficiently large shortest period. Respect the contributor’s request for anonymity. The publicly reported scope leaves the thin-to-square path unresolved. Comparison with the complete underlying proof remains open.

The question of priority should be assessed separately for the geometric scope, the method, and the constants.
