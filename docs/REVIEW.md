# Review checklist for Xiang

**Status as of 27 December 2026** · Independent computational audit completed. Author review remains open. Record corrections with equation numbers and distinguish a gap in a proof from a change to the theorem.

## Fermionic transfer

- [ ] Accept the full-line cylinder projector estimate provisionally, with any fixed positive coefficient. Reconstruct the path at one third before considering other sectors.
- [ ] Check the normalization before periodization, the odd-flux winding phase, the Gram comparison, and the single contraction in (4)–(5).
- [ ] Check the star bound on arbitrary auxiliary vectors in (6)–(7), including its scale at square aspect ratio.
- [ ] Check the order of normal ordering and attenuation in (9), including cylinder outputs outside the cut. Verify (10)–(13) without a hidden dependence on the number of electrons or disjoint contacts.
- [ ] Check the low spectral projection along the path at fixed flux. At one third the three exact sections suffice. Verify the count for all other fillings separately.
- [ ] Independently decide how much of the numerical coefficient to claim. The audit gives a very conservative sufficient flux of $10^{240}$ for 0.01 using the original rate. The qualitative path needs only a positive uniform cylinder input.

## Direct spectator proof

- [ ] Recheck the exchange and physical moment constraint, the signs of the degree-twelve residual, and the all-image occupation estimate in (16).
- [ ] Verify the finite-flux compression, interpolation, dimension count and ordered disjoint terms. Compare the original 450 symmetry-reduced tests with the audit’s [all-momentum run](../review/spectator_check.txt).
- [ ] Review the separate thin fermion estimate in §8. The four-particle comparison in §9 is an earlier proposed approach and is unnecessary for the all-width transfer.

## Optional refinement and release

- [ ] Review [the improved rate](../review/strengthening.md) independently. In (A) the key norm is that of the map into the joint tag space. Check the localized star estimate, the integrated second derivative bound and absorption of the disjoint cross term using the transition regions.
- [ ] Confirm credits, compare the scopes of earlier results, and decide how to cite the unattributed transfer described in B14.
- [ ] Agree on final theorem statements, authorship, AI disclosure and the material appropriate for a public release. Keep the repository private in the meantime.
