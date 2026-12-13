# Calculations and search record

## Independent spins and high temperature

For the three triangle products $u,v,w$, at zero coupling the three proposed tests give

$$
 \operatorname{Cov}(u^2v^2,w^2)=\frac{4(n-1)}{n^3(n+2)^2},\qquad
 \operatorname{Cov}(uvw,u^2)=\frac{2(n-1)}{n^3(n+2)},\qquad
 \operatorname{Cov}(u^3,uvw)=0.
$$

Indeed conditioning on the ends of $w$ gives $\mathbb E[u^2v^2\mid w]=(1+2w^2)/(n(n+2))$; conditioning on the ends of $u$ gives $\mathbb E[vw\mid u]=u/n$. The last zero also follows from odd vertex parity.

Here is the rational-in-$n$ coefficient rule used in `verify.py`. For a multiset $A$ of pairs, write $M(A)=\mathbb E_0 X^A$. Erase loops, set $M(\varnothing)=1$, and return zero at any odd vertex. At an even vertex of degree $k>0$, choose one incident edge, sum over the $k-1$ possible partners, deleting the two edges and joining their remote ends, and divide by $n+k-2$. This is the spherical pairing recursion: for a standard Gaussian the angular and radial parts are independent, and the ratio of radial moments of orders $k$ and $k-2$ is $n+k-2$. Gaussian pairings give the stated contraction, counting repeated edges separately.

For $0\le r\le4$ form

$$
 A_r(p)=\frac1{r!}\sum_{h_1,\ldots,h_r}J_{h_1}\cdots J_{h_r} M(p+h_1+\cdots+h_r).
$$

With $*$ denoting discrete convolution, put $D=A(0)*A(0)$ and $N=A(p+q)*A(0)-A(p)*A(q)$. The coefficients in order are $c_r=N_r-\sum_{j=1}^r D_j c_{r-j}$ since $D_0=1$. This gives the symbolic recursion for arbitrary dimension, graph and monomials; the implementation specializes $n$ before contracting.

At each $n=3,4,5,10$ the exhaustive zero-coupling tests use separate degree bounds 10, 6, 4 on three, four, five vertices respectively. The numbers of nonconstant monomials with positive mean were 75, 132, 90. Pairs with a zero mean are automatic by nonnegativity of every joint moment from the recursion. All remaining pairs passed. For each dimension the order-four tests use one seeded asymmetric integer weighting per graph on $K_3,K_4,K_5$, the wheel, $K_{3,3}$ and the triangular prism, with four probe pairs per complete graph and three per sparse graph. No first nonzero coefficient through order four was negative. A zero truncation gives no sign information.

## Large dimension

For $m$ fixed and $n>m+1$, the unit-diagonal Gram matrix $G$ has reference density proportional to $(\det G)^{(n-m-1)/2}$ on positive definite matrices. To see this, adding spin $k$ gives its first $k-1$ orthonormal coordinates density proportional to $(1-|x|^2)^{(n-k-1)/2}$ by spherical slicing. Changing to products with the preceding spins contributes $(\det G_{k-1})^{-1/2}$ and $1-|x|^2=\det G_k/\det G_{k-1}$, so the factors telescope.

At couplings $nK$ the limiting objective is $\tfrac12\log\det G+\sum_{i<j}K_{ij}G_{ij}$. It goes to minus infinity at the boundary and is strictly concave with negative definite Hessian. Its unique maximizer satisfies $G^{-1}=\Lambda-K$ with diagonal $\Lambda$. The limiting scaled covariance is the inverse negative Hessian on off-diagonal coordinates: rescale about the maximizer by $\sqrt n$ and use the quadratic Taylor term. For domination one may use the exact exponent with log-determinant coefficient $(n-m-1)/(2n)$, bounded below by $1/4$ for large $n$; all eigenvalues of a Gram matrix are at most $m$, giving a uniform strictly negative Hessian bound. Its maximizer converges to the limiting one by the stationary equations and the implicit function theorem. The rescaled densities about these moving maximizers are thus dominated by a fixed Gaussian up to normalization, also for second moments.

Equivalently differentiate the stationary equations. With $M_{ij}=G_{ij}^2$ and $(v_{ab})_i=G_{ai}G_{bi}$, the fixed diagonal gives $M\partial_{K_{cd}}\Lambda_{\rm diag}=2v_{cd}$. Hence

$$
 \lim_{n\to\infty}n\operatorname{Cov}(X_{ab},X_{cd})=
 G_{ac}G_{bd}+G_{ad}G_{bc}-2v_{ab}^T M^{-1}v_{cd}.
$$

Here $M$ is positive definite as a principal submatrix of $G\otimes G$. For fixed polynomials contract with the two gradients at $G$; those gradients are nonnegative because $G$ is entrywise nonnegative (expand the inverse of a positive definite matrix with nonpositive off-diagonals as a shifted geometric series). Thus the bond scan also tests the leading fixed-polynomial mechanism.

`scan.py` inverts a weighted graph Laplacian plus positive diagonal killing and normalizes the diagonal of the inverse to one. This gives admissible saddle points. Both the Wick term and the subtracted term scale by the same four endpoint factors, so their ratio can be optimized before normalization. Seed 64, 10,240 matrices per support, all probe pairs: complete graphs of orders 3 through 8, the wheel, prism and $K_{3,3}$. The smallest computed entry was about $1.51\times10^{-8}$ on the wheel. An earlier wider-range floating-point trial showed cancellation at the $10^{-13}$ scale; it gave no certified sign.

Differential evolution separately minimized the residual divided by the Wick term on each complete graph, using adjacent probes at order 3 and disjoint probes thereafter, log weights and log killing in $[-3,3]$. Recomputing at the exact rational values of the sampled binary numbers gave positive ratios, approximately $2.26,1.34,3.44,7.36,16.6,69.1$ in units of $10^{-10}$, in order of increasing size. These are candidate values, not global bounds; the exploratory large-$n$ and quadrature scans are completely independent of the hypotheses and proof of the low-temperature theorem in `Proof.md`.

## Finite-dimensional quadrature

The grid fixes the first spin and introduces subsequent spins by successive polar coordinates in a triangular frame. In remaining dimension $k$ each cosine uses Jacobi weight $(1-t^2)^{(k-3)/2}$, or two equiprobable signs at $k=1$. The grid uses 18 nodes per continuous coordinate for three spins and 6 for four. For each size and $n=3,4,5,6,10,50$ it tests all bonds and five sampled monomials at each degree 2, 3, 5, 8, 14, 24, at twelve positive weight vectors. All grid covariances were positive. These coarse grids are exploratory, especially for high powers.

As a factor check, on the triangle with $K_{ij}=1/4$ the saddle has constant off-diagonal $\rho=(\sqrt{17}-3)/4$ from $\rho/((1-\rho)(1+2\rho))=1/4$. The adjacent scaled covariance formula gives approximately 0.152963. The order-22 grid at the six dimensions above gives 0.182551, 0.176501, 0.172434, 0.169529, 0.163266, 0.155081 respectively.

## Balanced low-temperature checks

`verify.py` computes grounded inverses exactly. At balance the mixed derivative of the inverse vanishes, so in the raw Gaussian expectation of the chart correction one can replace the inverse by its affine Taylor polynomial in the two bond increments. The resulting polynomial has total degree at most three. The alternating four-corner sum at increments $\pm1$, divided by four, extracts its mixed coefficient exactly. The checks compare this independent expression with the two nonnegative sums in the proof.

For $K_4$ with weights $(J_{12},J_{34},J_{13},J_{14},J_{23},J_{24})=(2,7,3,6,5,10)$ the balanced cubic coefficient at $n=3$ is $720/5094049$. The unit complete graphs of orders 4, 5, 6 pass the formula $(n-1)^2/m^4$ across all $3\binom{m}{4}$ balanced pairs ($3, 15, 45$, respectively) at $n=2,3,4,5,10$. At $n=3$, unit $K_{3,3}$ has 27 balanced pairs (0 zero), unit $W_4$ has 5 balanced pairs (0 zero), the unit triangular prism has 6 balanced pairs (0 zero), and unit $K_{2,4}$ has 33 balanced pairs (3 zero).

## References

- R. B. Griffiths, *Correlations in Ising Ferromagnets. I–II*, J. Math. Phys. **8**, 478–489 (1967), doi:10.1063/1.1705219, doi:10.1063/1.1705220.
- D. G. Kelly and S. Sherman, *General Griffiths' Inequalities on Correlations in Ising Ferromagnets*, J. Math. Phys. **9**, 466–484 (1968), doi:10.1063/1.1664600.
- J. Ginibre, *General Formulation of Griffiths' Inequalities*, Commun. Math. Phys. **16**, 310–328 (1970), doi:10.1007/BF01646537.
- H. Kunz, Ch.-Ed. Pfister, and P.-A. Vuillermot, *Inequalities for some classical spin vector models*, J. Phys. A: Math. Gen. **9**, 1673–1683 (1976), doi:10.1088/0305-4470/9/10/019.
- J. Bricmont, *The Gaussian inequality for multicomponent rotators*, J. Stat. Phys. **17**, 289–300 (1977), doi:10.1007/BF01014399.
- G. S. Sylvester, *The Ginibre inequality*, Commun. Math. Phys. **73**, 105–114 (1980), doi:10.1007/BF01198120.
