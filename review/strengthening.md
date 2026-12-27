# Optional refinement of the fermionic transfer rate

The submitted exponent \(1/12\) suffices for the claimed transfer. This independent refinement gives \(1/4\) under the same cylinder inequality. It does not improve the input constant or supply an explicit flux threshold. Equation references and notation follow *Fermion Transfer*. The attenuation method and use of the transition regions in integrated bounds are due to Gu (revision 11, p. 41).

## A short refinement to \(1/10\)

In (10), a fixed separation \(r\) contributes to \(B_s\) only if the segment from \((s-|r|)/2\) to \((s+|r|)/2\) meets a transition of the cut. This happens for \(O(M\delta+|r|+1)\) values of \(s\). Minkowski's inequality in the tag variable and (2) give
\[
 \Delta\le C\left(R^{5/2}(M\delta)^{-3/2}+R^3(M\delta)^{-2}\right).
\]
Taking \(\delta=M^{-1/10}\) yields \(\Delta=O(\delta)\) and the row error in (12) is \(O(M^{-3/10})\). The rest of the argument applies unchanged.

## Refinement to \(1/4\)

Set \(\delta=M^{-1/4}\) and \(W=M\delta\). Let \(I_1,I_2\) be the two transition intervals, of length \(W\), in the orbital coordinate for a given cut. Let \(S_l\) be \(I_l\) enlarged by \(W\) on each side. Let \(Q_a\) be the integer tags with midpoint at distance at most \(aW\) from either interval. We use \(a=1,2\). All estimates apply at sufficiently large flux, uniformly in particle count and cut. Write \(\epsilon\) for a quantity bounded by \(C\exp(-c\sqrt M)\), allowing constants to change. By \(R\le C\sqrt M\), Gaussian tails beyond \(W\) remain this small after any fixed polynomial loss.

### Bound the map into all tags at once

Write \(B_s=B_s^L+B_s^T\) by keeping in \(B_s^L\) those terms for which both orbital indices are in the same \(S_l\). Every omitted nonzero term has \(|i-j|>W\), by the transition observation above. There are only \(O(M)\) active midpoints, so \(\left(\sum_s\|B_s^T\|^2\right)^{1/2}\le\epsilon\). Moreover \(B_s^L\) vanishes off \(Q_1\).

We claim
\[
 \sup_{\|\phi\|=1}\left(\sum_s\|B_s^L\phi\|^2\right)^{1/2}
 \le C R^2 W^{-3/2}\le C\sqrt\delta . \tag{A}
\]
The supremum runs over the whole torus Fock space. For this refinement use a fixed smooth ramp that is constant outside its transition, as in the original proof. On each \(S_l\), write \(t_i=H(x_i)\) with \(x_i=(i-\inf I_l)/W\). The transition profile \(H\) is fixed on \([-1,2]\). The quotient
\[
 U(x,y)=\frac{H(x)H(y)-H((x+y)/2)^2}{(x-y)^2}
\]
is smooth by Taylor's formula at fixed midpoint. Extend \(H\) by its constant tails and multiply the resulting smooth quotient by a fixed smooth compactly supported cutoff equal to one on the square. The Fourier transform of this extension has bounded absolute integral. Thus the filter difference is \((i-j)^2/W^2\) times an integral of separable phases with bounded total weight.

Put \(v_2(r)=(r/R)^2v(r)\). For annihilators \(a_j\) obtained by multiplying \(b_j\) on \(S_l\) by any phases and setting them to zero elsewhere, the map
\[
 (T_2 y)_i=\sum_j v_2(i-j)a_j^*y_{i+j}
\]
has uniformly bounded norm. For \(\kappa\ge1\) this follows from the absolute row and column sums. For \(\kappa\le1\) multiply the integrand in (7) by
\[
 ((\kappa i-z)-(\kappa j-z))^2.
\]
The right side acquires the factor \((\kappa(i-j))^2\). Expand the square into three products. On the synthesis side, replacing \(g_1(i)\) by \((\kappa i-z)^a g_1(i)\) gives frame bound \(C_a\kappa\) by the same two integrations. For the CAR multiplication, \(\sup_z\kappa\sum_j|\kappa j-z|^{2a}e^{-(\kappa j-z)^2}\le C_a\) for \(a=0,1,2\) by bounding the Gaussian times polynomial on each unit interval. Orbital labels in \(S_l\) are injective modulo \(M\). The original analysis map and parity prices are unchanged. This proves the bound on \(T_2\).

For any additional phases \(\xi_i\), duality against a tag vector \(y\) gives
\[
 \left|\sum_s\left\langle y_s,\sum_{i+j=s,\ i\in S_l}
 v_2(i-j)\xi_i a_j b_i\phi\right\rangle\right|
 \le \|T_2 y\|\left(\sum_{i\in S_l}\|b_i\phi\|^2\right)^{1/2}
 \le C\sqrt W\|y\|\,\|\phi\|.
\]
Integrating the separable phases, restoring \(R^2/W^2\) and summing over the two transitions proves (A).

### Local cross terms in the moments

Write \(Z_s=t_{s/2}^2d_s\), \(z_s=Z_s\psi\). Unfolding the midpoint lifts as in (11) gives
\[
 \mathbb E\|1_{Q_a}z\|^2\le C\delta E,
\]
because the interval union has length \(O(W)\). Thus (A) and Cauchy–Schwarz give
\(\mathbb E m_1=A_4 E+O(\delta(1+E))\).
The operator representing \(J_a\) in (6) has bounded norm. Its block from \(Q_2^c\) to \(Q_1\) has norm at most \(\epsilon\), by the absolute row and column sums since \(|s-t|>2W\) forces either \(|2i-s|>W\) or \(|2i-t|>W\). Applying (A) and the preceding localized estimate for \(z\) therefore gives
\(\mathbb E[J_a(y)-J_a(z)]=O(\delta(1+E))\).
In (12) every second derivative of the integrated product is bounded by \(C/\delta\), since at least one differentiated factor is supported on a set of length \(2\delta\) and the product is \(O(\delta^{-2})\). The resulting row error is \(O(R^3/(M^2\delta))=O(\delta)\).

For (13), put \(V_{st}=Z_s Z_t\psi\) and \(U_{st}=e_s e_t\psi-V_{st}\). The part \(U^L\) obtained by using only \(B^L\) in the difference is supported on the set \(P\) where \(s\in Q_1\) or \(t\in Q_1\). By (A), applied also to \(Z_t\psi\) and \(B_t^L\psi\), and commutativity of pair annihilators,
\[
 \|U^L\|\le C(\sqrt{\delta E}+\delta),\qquad
 \|U-U^L\|\le\epsilon(1+\sqrt E).
\]
We have \(\mathbb E\|V\|^2\le A_8D\) as in (13). Also \(\mathbb E\|1_PV\|^2\le C\delta D\), by unfolding one restricted midpoint and using the bound one for the sum of fourth powers over the other midpoint's lifts. Hence the absolute cross term in the averaged norm square is at most
\[
 C\sqrt{\delta D}(\sqrt{\delta E}+\delta)
 +\epsilon\sqrt D(1+\sqrt E)
 \le \tfrac12(A_6-A_8)D+C\delta(1+E)
\]
by Young's inequality and (8). Adding \(\mathbb E\|U\|^2\) leaves the error order unchanged. This absorbs arbitrary \(D\).

Consequently the same scalar inequality and rank argument in §4 apply with \(\delta=M^{-1/4}\). In particular both gaps in the proposition are at least \(\gamma-O(M^{-1/4})\), conditionally on the stated cylinder input.
