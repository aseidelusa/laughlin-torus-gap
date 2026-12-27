# Laughlin gaps from the thin torus to the square

For the full periodic Laughlin interactions, the arguments below give a size-independent gap along the rectangular path from **any fixed positive circumference** to the square. At filling $1/2$ the bosonic ground space has dimension two. At filling $1/3$ the fermionic ground space has dimension three. In pair-projector units the path includes the commuting thin-torus endpoint. The fermionic result uses a uniform cylinder estimate.

## Statements and energy scales

Set $\ell_B=1$. Take a flat torus of area $2\pi M$, with any common boundary twists. Let $H$ be the sum of the physical lowest-Landau-level pair interactions, $\widehat H$ the sum of the orthogonal projectors onto their respective ranges, and $\Lambda$ the smallest positive eigenvalue of the physical **two-particle** interaction on this torus. Write

$$
g=\min\left\{\operatorname{gap}(\widehat H),\ \frac{\operatorname{gap}(H)}{\Lambda}\right\}.
$$

The gap is the bottom of the spectrum on the orthogonal complement of the full kernel, including sectors with trivial kernel. The two operators have the same kernel and $H\succeq\Lambda\widehat H$.

**Bosons, $V_0$.** The [direct spectator proof](submission/proofs/Torus_Spectator.pdf) gives $g\ge 0.0106$ for every integer $M\ge1$ and $N\ge2$. Aligning the two lifts of the shared orbital before summing preserves the cylinder exchange coefficients and the forbidden moment on the physical image. The proof controls the remaining winding terms in the pair metric and occupation estimate. Fluxes $4\le M\le7$ use exact finite matrices. The proof also retains positive terms for ordered disjoint pairs.

**Fermions, $V_1$.** Assume that the range-projector Hamiltonian on the **full orbital line** satisfies $\widehat H_{\rm cyl}^2\succeq\gamma\widehat H_{\rm cyl}$ with the same $\gamma>0$ for every circumference and every finite particle number. The [transfer](submission/proofs/Fermion_Transfer.pdf) gives

$$
g\ge\gamma-O_\gamma(M^{-1/12})
$$

uniformly in shape, common twists and $2\le N\le M$. The [computer-assisted cylinder proof](submission/inputs/fermionic_v1/cylinder/fermion_cylinder.pdf) supplies $\gamma=0.01$, hence every fixed $c<0.01$ for sufficiently large flux. Independently, §8 of the spectator proof gives $g\ge2/3$ for $M\ge5$ and $e^{-\kappa^2}\le1/16$, where $\kappa=2\pi/Y$ and $Y$ is the shortest period.

## The exact rank at every flux

Put $b=2$ for bosons, $b=3$ for fermions, and $p=M-bN$. At every finite shape and all common twists,

$$
\dim\ker H=d_b(M,N)=
\begin{cases}
0 & p<0,\\
\dfrac{M}{N}\binom{p+N-1}{N-1} & p\ge0.
\end{cases}
$$

For the quasihole count see [Fayyazuddin and Li, Phys. Rev. Lett. **76**, 1707 (1996), following Eq. (6)](https://arxiv.org/pdf/cond-mat/9506032#page=4). [Seidel and Yang, Phys. Rev. B **84**, 085122 (2011), note 49](https://arxiv.org/pdf/1103.1903#page=15) give the thin-torus count, including $p=0$. See also the geometric derivation of [Klevtsov and Zvonkine, pp. 21–24](https://arxiv.org/pdf/2506.20363#page=21).

Here is the argument behind the [two-page derivation](submission/proofs/Kernel_Count.pdf). Divide the holomorphic wave function by the product of odd theta functions of all pair differences raised to power $b$. The symmetric quotient has matrix $A=pI+b\mathbf1\mathbf1^{\mathsf T}$. Common twists shift the characteristics equally in every coordinate.

- For $p<0$, each relative curve parallel to $e_i-e_j$ has degree $2p<0$, so the section vanishes.
- For $p=0$, the relative multipliers are trivial. The quotient depends only on the center-of-mass sum and has degree $b$, giving $b$ sections.
- For $p>0$, Fourier recurrence leaves one coefficient per class in $\mathbb Z^N/A\mathbb Z^N$. Permutations act without phases. A permutation with $r$ cycles fixes the labels constant modulo $p$ on each cycle. Indeed, $\sigma k-k=An$ implies $\sum_i n_i=0$ and hence $An=pn$, and the converse follows by division by $p$. There are $\det A/p^{N-r}=Mp^{r-1}$ fixed classes. Averaging over permutations gives $M\prod_{j=0}^{N-1}(p+j)/(pN!)$, as claimed.

## Why a small positive spectral branch cannot survive

The fermionic proof normalizes the two parity profiles **before** periodizing. Call the resulting sum of pair forms $K$. Its pair Gram matrix differs from the identity by $O(e^{-cM})$, so $K$ and $\widehat H$ agree up to this relative form error at large flux. Following [Gu’s attenuation method, §21](https://github.com/gjf-web/Jinfu-Gu-Research/blob/82864633845c95df8dcf3344841c0c163a1ca9f5/papers/laughlin-torus-gap-integrated-20261217-v11.pdf), one normal orders the first two cylinder moments and then attenuates a periodic state across a smooth cut. This mixes particle sectors, explaining the full-line hypothesis. Averaging the cut and bounding the single contraction on arbitrary auxiliary vectors gives, for eigenvalues $\lambda\le1$ of $K$,

$$
\lambda(\gamma-\lambda)\le C_\gamma M^{-1/12}.
$$

This excludes $\gamma/2$ at large flux while allowing a branch near zero. To determine its rank, increase $\kappa$ to infinity at fixed shear ratio $d/Y$, with periods $(0,Y)$ and $(2\pi M/Y,d)$. At fixed $M\ge5$ the normalized fermion columns converge up to phases to distinct unordered bonds of lengths one and two. Gaussian suppression of longer lifts is uniform in shear. Thus $K$ and $\widehat H$ have the same commuting limit. The analogous boson columns for $M\ge4$ select doubly occupied sites and nearest neighbors. The limits are

$$
\widehat H_{\rm B,thin}=\sum_j\left[\binom{n_j}{2}+n_jn_{j+1}\right],
\qquad
\widehat H_{\rm F,thin}=\sum_j(n_jn_{j+1}+n_jn_{j+2}),
$$

with cyclic indices. The positive spectrum starts at least at one. A zero word has occupied sites at least $b$ apart. Mark one of its $N$ particles, choose its position in $M$ ways and distribute $p$ excess vacancies among the $N$ gaps. Dividing by $N$ gives exactly $d_b$, even for words of shorter period.

For fermions the projection below $\gamma/2$ therefore has rank $d_3$ along the entire path by continuity. The exact zeros exhaust it. Every positive eigenvalue is at least $\gamma/2$, so division in the scalar inequality yields the stated asymptotic bound.

## Uniformity over all fluxes

**Corollary.** Under the cylinder hypothesis a single $c_{\rm F}>0$ bounds $g$ from below for all fermionic fluxes and sectors. This argument leaves $c_{\rm F}$ unspecified.

For each fixed $M\ge5$, reduce the lattice by taking $Y$ shortest and $s=d/Y\in[-1/2,1/2]$. The domain

$$
0\le Y\le \sqrt{2\pi M}\,(1-s^2)^{-1/4}
$$

is compact with the endpoint just described. The twists range over a compact torus. At positive $Y$ the pair rank is $2M$ by the formula at $N=2$, also the rank of the limiting bonds. Thus the continuous pair ranges give continuous orthogonal projectors through $Y=0$. The many-body kernel dimension is constant there too. For fixed $M,N$ the eigenvalue numbered $d_3+1$ in increasing order is consequently continuous and strictly positive on this compact set. For $2\le M\le4$ the pair projector is the identity on alternating pairs. Only finitely many $M,N$ lie below the large-flux threshold, so the minimum of their lower bounds and the large-flux bound is positive.

**Physical units.** On $Y_*\le Y\le\sqrt{2\pi M}$ with fixed $Y_*>0$, the fermionic cylinder parity energies are positive and tend to one as $\kappa\downarrow0$. The normalized Gram estimate therefore bounds $\Lambda$ away from zero at large flux. For bosons the corresponding estimate is in §7 of the spectator proof. The remaining sizes follow by compactness and constant pair rank. The physical pair scale can vanish as $Y\downarrow0$. The conclusion concerns a uniform neutral spectral gap. Uniform driving times and quasi-local spectral flow require further arguments.

## Refinements and their status

The [localized estimate](review/strengthening.md), checked in [Xiang Tang’s audit](xiang/Laughlin-Torus-Gap-Audit.pdf), p. 8, improves the fermionic error to $O_\gamma(M^{-1/4})$ under the same hypothesis. It bounds the map into all pair labels jointly and uses the small probability that a midpoint lies in a transition region.

The audit proposes additional bounds for separate review. Page 9 gives $1/90$ for bosons and a possible cylinder coefficient $0.01028$. Appendix A uses only $\gamma=0.0102$ to exclude the test level $0.0101$ for $M\ge10^{30}$ and hence obtain $g>0.01$ there. This is a conditional sufficient flux. The qualitative all-flux corollary and the two gapped paths are independent of these proposals.
