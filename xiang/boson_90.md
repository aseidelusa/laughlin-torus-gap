# A uniform bosonic lower bound of 1/90

This supplement changes the numerical choices in Sections 4–5 and Appendix A of `submission/proofs/Torus_Spectator.tex` at commit `5febd17a12eb553da123937cbe84b7724b35104b`. The unchanged folding, occupation argument, radial certificate, kernel and interpolation proofs are inputs. Run `python3 boson_90.py` with Python 3.9 or later for the new arithmetic, using exact fractions. The result is an independent refinement of the submitted bound.

**Wide region.** Use \(\kappa^2\le 1.4525\), so \(X_0\ge13.589\). The first row of the radial table now uses \(a'=13.589\), \(b'=45.10\) and \(J(a')<0.037679\). Keep the derivative argument at 13.55. The same row formula gives a tag coefficient above 0.01196. The other rows are unchanged. Both gap ratios exceed \(0.01196/1.07>1/90\).

**Narrow region.** Use \(x\le b=0.234\), which overlaps the wide interval since \(b\exp(1.4525)>1\). Now \(U_b=1.164268\), giving \(U_b+0.0001<1.165\). All occupation and alias bounds in Section 5 still hold. For Appendix A the same geometric bounds work in the zero class with the lower margin for \(d_9/x^4\) changed from 4.80 to 4.76. The upper bound remains 4.04.

In the other class keep \(z=x/b\), put \(u=\sqrt{z}\), and retain the same tail estimates for the columns and their corrections. Replace the raw costs at magnitudes 10 and 11 by 0.00227 and 0.00086, respectively. The raw cost touching each retained row is below \(0.00227z^2\). The correction is below \(0.00013z^2\), so the retained charge stays at \(0.0024z^2\). Replace the whole final four-row table and its entrywise estimates by
\[
 10^4 C=
 \begin{pmatrix}
 4060&-4444&-16&-61\\
 -4444&5790&-1115&-5\\
 -16&-1115&2000&-258\\
 -61&-5&-258&250
 \end{pmatrix}.
\]
Use the matrix \(R\) from (21) with the retained indices \((-4,5,-7,8)\) in this order. Let \(D=\operatorname{diag}(u,1,u,1)\) and let \(d_i^-\) use (14) with \(z_0\) replaced by \(1+2x^2\), \(z_1\) by 2, and \(\tau_i\) by zero. The four polynomials \(R_{ii}+d_i^{-}-0.0024u^4-(DCD)_{ii}\) and twelve polynomials \(\pm R_{ij}-(DCD)_{ij}\) for \(i<j\) are nonnegative on \([0,1]\). The script substitutes \(x=bu^2\) and verifies every Bernstein coefficient by the identity
\[
 u^j=\sum_{k=j}^{n}\frac{\binom{k}j}{\binom{n}j}
       \binom{n}k u^k(1-u)^{n-k}.
\]
For \(w=(112,100,71,104)^T\), one obtains \(10^4 Cw=(2840,1587,1876,350)^T\). Weighted diagonal dominance and comparison on absolute values prove the required positivity. This restores (15) and gives the unchanged (17). Thus both narrow ratios exceed \(0.013/1.165>1/90\).

**Small flux.** For \(4\le M\le7\) the original interpolation result \(0.38^2/9\) already exceeds \(1/90\). For \(M\le3\) use the identity projector on symmetric pairs. The cylinder argument uses the same wide row with axial windings removed and the same narrow estimates.

**Separate matrix check.** Running `python3 boson_ordered.py 68` tests the stronger grid threshold 0.68 on all 1,750 small-flux blocks, independently of the 1/90 improvement. The basis vector for an occupation word is the sum of all distinct permutations of its ordered tensor. Its squared norm equals their count. For each tensor the test extracts the first two entries, fixes the first lift, and shifts the second by all windings that can give a relative distance at most five. It keeps the remaining entries ordered, with one output row for each tag and ordered spectator tuple. Exact Hermitian elimination then certifies positivity. Combined with the same interpolation estimate this gives \((\sqrt{0.68}-0.32)^2/9>0.0282\) in the finite supplement.
