# Equation guide for an adversarial review

Equation numbers below refer to the named standalone notes. These are proposed checks on the mathematics. Passing a program is evidence about the implementation only.

## Fermion transfer

| Step | What must be true | How to challenge it |
|---|---|---|
| §1, (1)–(3) | The physical two-body form is the sum of \(L_p d_s^\dagger d_s\). Normalizing first and periodizing second produces \(K\). | Match lifted charge-one and charge-two modes. Common twists cancel. Check \(s\mapsto s+2M\), the \(s,s+M\) Gram block including its complex phase, and a two-sided comparison with the true torus projector. The operator \(K\) generally differs from it. |
| §2, (4)–(5) | \(K^2\) has scalar, single and disjoint terms \(G,-2J_M,D\). | Align one shared orbital lift, including the phase of the translated second tag. Check that the infinite \(t\)-sum has no extra multiplicity. [check_transfer.py](checks/check_transfer.py) compares full four-particle matrices and swap kernels for two sheared tori. |
| §2, (6)–(7) | \(J_a\) is bounded uniformly on the entire tag space, also on vectors outside the extraction image. | Recompute the Gaussian integral, the two frame resolutions and the CAR creation norm. The \(\sqrt\kappa/2\) factor has to cancel the synthesis scale. [check_star.py](checks/check_star.py) tests the integral, synthesis and a polarized CAR identity. |
| §3, (8)–(9) | The restriction of a ring state is a positive state of canonical line modes. The scalar contraction remains \(I\). | Normal order the line moments before evaluating the vacuum dilation. Replacing the Hamiltonian by a Hamiltonian compressed to the window would lose possible outputs of one application. [check_transfer.py](checks/check_transfer.py) retains those outputs and tests an explicit exterior-algebra dilation. |
| §3, (10)–(11) | The error is controlled in the sum of squared operator norms, uniformly in \(N\). | Use injection of window lifts and cancellation of first-order terms in the symmetric pair. Verify the estimate on the full winding series. The tests here do not verify this bound. |
| §3, (12) | After averaging, the six filters give \(A_6\) and a quadratic translation error. | Show that summing the common lift and averaging unfold to a real integral. Derive vanishing first variations and check the column bound as well as the row bound, with all lifts. |
| §3, (13) | Disjoint contacts can be extensive. The proof must keep their coefficient under control. | Apply Cauchy–Schwarz to the two sums of fourth powers over midpoint lifts. Check \(\mathbb E D_{\rm lead}\le A_8D\), the pair commutations and the choice of Young parameter. Never assume \(D=O(E)\). |
| §4 | A forbidden interval alone leaves possible positive levels near zero. | Check constant rank of the projector below \(\gamma/2\) at fixed \(M,N\), then show its whole rank is exhausted by exact sections. [Kernel_Count.pdf](proofs/Kernel_Count.pdf) includes the shear-to-holomorphic-gauge conversion. [check_counts.py](checks/check_counts.py) enumerates cyclic words and finite quotient orbits independently. |

### Uniformity ledger

With \(R=\max(1,1/\kappa)\lesssim\sqrt M\) and \(\delta=M^{-1/12}\), the two largest costs to inspect are
\[
 \sqrt M\,R^{5/2}(M\delta)^{-2}\lesssim M^{-1/4}\delta^{-2}=\delta,
 \qquad
 R^3(M\delta)^{-2}\lesssim M^{-1/2}\delta^{-2}=M^{-1/3}.
\]
The first is the pair error \(\Delta\), the second the averaged single-contraction error per unit energy. A raw absolute row bound on the *unaveraged* contraction would cost \(O(R)\) at the square. This is where (6) is indispensable for the proposed proof. For \(\kappa\ge\kappa_0>0\) the crude row bound is finite uniformly in flux. That narrower conclusion is worth salvaging if (6) fails.

For the disjoint vector error the proposed cost after Young is
\(O((\Delta^2 E+\Delta^4)/\delta)=O(\delta E+\delta^3)\).
The loss of \(1/\delta\) is paid by \(A_6-A_8\gtrsim\delta\). In particular one cannot use a sharp indicator in this step.

For the branch argument, write \(K^2\succeq(\gamma-a\delta)K-b\delta I\) with uniform nonnegative \(a,b\). At \(\lambda=\gamma/2\) this is impossible if
\((a\gamma/2+b)\delta<\gamma^2/4\).
After the rank check, divide at \(\lambda\ge\gamma/2\) to obtain
\(\lambda\ge\gamma-(a+2b/\gamma)\delta\).
This algebra exposes the dependence on the input constant. An explicit useful flux threshold is not given. The window has support length \(1/2+2\delta<1\) only once \(M>4^{12}\) for the stated choice. The small numerical examples test identities with an independently chosen injective window.

### Comparing the endpoints

For \(M=3N\), hold \(d/Y\) fixed and take the thin limit at fixed flux first. A commuting projector sum counts distance-one and distance-two pairs. Its three zero words match the three allowed holomorphic center-of-mass functions. For all \(N\), the count is needed with \(p=M-3N\). Physical energies vanish at the infinitely thin end. On a path with \(Y\ge Y_*>0\), parity prices have a positive lower bound as \(\kappa\) ranges down to zero. Use the common kernel and the form comparison, never squaring an operator order. For a fixed finite set of omitted fluxes at filling \(1/3\), check compactness separately for the physical path and the compactified projector path.

## Direct spectator argument

| Location in Torus_Spectator | Review target | Finite support |
|---|---|---|
| §§1–3, (2)–(7) | Lifted fusion, Gram phases, physical-image moment constraint, convergent exchange decomposition and coherent occupation cost after summing over all spectators. | Original rectangular probe and optional shear diagnostic. |
| §4, (8)–(10) | Nonnegative residual except the missing first moment, Newton/Laguerre conventions, treatment of every radial winding. Check the six nearly vanishing residuals exactly. | [verify_torus.py](checks/verify_torus.py), especially `wide`. |
| §5, (11)–(17) and Appendix A | Constrained row reduction on bounded sequences, reflection, infinite tail induction, all image charges and coefficient of \(V'\) in (16). Check overlap of the two width ranges. | [check_rows.py](checks/check_rows.py) reconstructs the reduced matrices and uses 28 rational Bernstein inequalities on \(0\le x\le7/30\). The limit arguments remain analytic. |
| §6, (18) | Codimension of the compression, direction of min–max, momentum reduction, grid coverage, aliasing at small flux, uniform truncation and interpolation. | 450 Gaussian-integer positivity tests in nine blocks, largest order 30. Omitted words need not be zero modes. |
| §§7–8, (19) | Conversion to the ordered disjoint remainder and direct thin fermion estimate with three missing moments. | Check physical units and the thin constants against the independent cylinder source. The thin result does not use the smooth cut. |
