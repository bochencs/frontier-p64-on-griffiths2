# Low-temperature invariant Griffiths inequalities, uniformly in the degrees

## 1. Statement

On a finite set of $m\ge2$ vertices put $X_{ij}=\sigma_i\cdot\sigma_j$, with independent uniform reference measures on $S^{n-1}$, $n\ge3$. Write $E$ for **all** unordered pairs of distinct vertices. The Gibbs density is proportional to $\exp(\beta\sum_{e\in E}J_e X_e)$, where $J\ge0$ has connected positive support. Put $d=n-1$. Orient the pairs arbitrarily, write $b_e$ for their incidence vectors, and ground one vertex (delete its coordinate). Use

$$
 L_K=\sum_e K_e b_e b_e^T,\qquad C_K=L_K^{-1},\qquad
 T_{ef}(K)=b_e^T C_K b_f,\qquad R_e(K)=T_{ee}(K).
$$

Extend grounded potentials by zero at the ground. Write $D_{ij}u=u_i-u_j$ in the chosen orientation. For a **balanced** pair $T_{ef}(K)=0$, let $u=C_K b_e$, $v=C_K b_f$, shifted separately so $u$ vanishes at both ends of $f$ and $v$ at both ends of $e$. Define

$$
 P_{ef}=\sum_h K_h(D_h u)^2(D_h v)^2,\qquad
 Q_{ef}=\sum_{h=ij} K_h(D_h u)^2(v_i^2+v_j^2).
$$

**Theorem.** Suppose every balanced pair at $J$ has $Q_{ef}>0$. For fixed $n$ there are $c>0$ and $\beta_0<\infty$ such that for every $\beta\ge\beta_0$ and **simultaneously for all** nonzero nonnegative integer multi-indices $p,q$, the moments of $X^p=\prod_e X_e^{p_e}$ are positive and

$$
 \log\frac{\langle X^{p+q}\rangle}{\langle X^p\rangle\langle X^q\rangle}
 \ \ge\ \frac{c}{\beta}
 \min(1,\|p\|_1/\beta)\min(1,\|q\|_1/\beta).
$$

Consequently GKS2 holds for all polynomials with nonnegative coefficients, strictly if both contain a nonconstant monomial. For each fixed vertex count $m$, spin dimension $n\ge3$, and compact family of admissible baseline weights satisfying the hypothesis, the constants $c>0$ and $\beta_0<\infty$ may be chosen independently of $J$, $p$, and $q$.

**Context.** Griffiths (1967) and Kelly and Sherman (1968) established the second Griffiths inequality (GKS2) for Ising spins ($n=1$), and Ginibre (1970) extended it to planar rotors ($n=2$); subsequent works (Kunz, Pfister, and Vuillermot 1976; Bricmont 1977; Sylvester 1980) obtained partial correlation inequalities for multicomponent rotors without resolving general $O(n)$-invariant polynomials for $n\ge3$. The theorem below establishes a partial positive resolution in the low-temperature regime, uniformly over all polynomial degrees, for every weight configuration satisfying the balanced-bridge condition.

**Graph consequences.** This includes every positively weighted complete graph. More generally it includes every 2-vertex-connected support whose complement contains no four-cycle, in particular $K_{3,3}$, the four-rim wheel and the triangular prism. Indeed a unit dipole has strict maximum and minimum at its terminals: from any other vertex a path to the minimum avoiding the maximum propagates a putative maximum by harmonicity, a contradiction, and conversely. Thus balanced pairs have disjoint terminals and each shifted potential is nonzero at both its own terminals. Some support edge joins the two terminal sets, otherwise the complement contains a four-cycle. That edge contributes strictly to $P$, and $P\le2Q$. For two vertices there is no balanced pair.

The proof needs both a curvature calculation and a uniform estimate. A fixed-degree spin-wave expansion alone would put the temperature threshold inside the quantifier over polynomials.

## 2. A uniform local integral

Pin the ground spin at the north pole by rotation invariance. Take a fixed small open north cap for every other spin, with all mutual dot products greater than $1/2$. For $a\ge0$ define the cap integral

$$
 I_\beta(a)=\int_{\rm cap}\exp\left[-\beta\sum_e J_e(1-X_e)+\beta\sum_e a_e\log X_e\right]d\mu.
$$

Let $K=J+a$, $C=C_K$, $s_i=C_{ii}$ (zero at the ground). Then

$$
 \log I_\beta(a)=k_\beta+H(K)+\beta^{-1}B_J(a)+O(\beta^{-2}),
 \qquad H(K)=-\frac d2\log\det L_K,
$$

where $k_\beta$ is independent of $a,J$ and

$$
 \begin{aligned}
 F(K)&=\frac d8\sum_h K_h\big[R_h^2-(d-1)(D_h s)^2\big],\\
 B_J(a)&=F(J+a)-\frac{d(d+2)}8\sum_h a_h R_h(J+a)^2 .
 \end{aligned}
$$

The remainder and its first and second partial derivatives in $a$ are uniformly $O(\beta^{-2})$ on the entire orthant. The same estimates hold for derivatives in $J$ at fixed $a$. Throughout, baseline weights may range over a compact set with connected support at every point; thus $L_J\ge\lambda I$ for one $\lambda>0$.

**Derivation and bounds.** Write $\sigma_i=(\sqrt{1-|x_i|^2/\beta},x_i/\sqrt\beta)$, $x_{\rm ground}=0$, and set $z_i=|x_i|^2$, $U_h=|D_h x|^2$, $S=\sum K_h U_h$. Apart from a constant times $\beta^{-d(m-1)/2}$, the density in these coordinates is $e^{-S/2}$ times a factor whose logarithm is

$$
 \beta^{-1}W+O\big(\beta^{-2}(1+S)^3\big),\qquad
 W=\tfrac12\sum_i z_i-\tfrac18\sum_h K_h(D_h z)^2-\tfrac18\sum_h a_h U_h^2.
$$

Indeed the Jacobian is $\prod_i(1-z_i/\beta)^{-1/2}$, and exactly

$$
 1-X_{ij}=\frac{U_{ij}}{2\beta}+
 \frac{(z_i-z_j)^2}{2\beta^2(\sqrt{1-z_i/\beta}+\sqrt{1-z_j/\beta})^2}.
$$

Use $\sum z_i\le S/\lambda$, $(D_h z)^2\le4(\max z_i)U_h$ and Taylor's formula for $\log X_h$ on the cap. In particular each omitted interaction term is bounded by a constant times $\beta^{-2}K_h U_h(1+S)^2$ after combining the two weights. Differentiating at fixed $x$ replaces a weight by one, with $U_h\le 4S/\lambda$; the log density is affine in the weights.

For clarity, split the estimates **after** differentiation at $S=\beta^{1/8}$. Inside, the whole ellipsoid lies in the chart for large $\beta$. Exponentiating gives $1+W/\beta$ with error bounded by $\beta^{-2}$ times a fixed polynomial in $1+S$, also after up to two derivatives of the factor (use $|W|+|\partial W|\le C_0(1+S)^2$). Derivatives of the Gaussian add only polynomial factors. Outside, the exact density is bounded by a constant times $e^{-S/2}$ since $-\log X\ge1-X$; derivative insertions $\beta(1-X_h)$ or $\beta\log X_h$ are bounded in modulus by a constant times $U_h$ on the cap. The Gaussian approximation has the same tail bound up to a polynomial. Under the normalized Gaussian, $S$ has the fixed chi-square law with $d(m-1)$ degrees of freedom. Hence the integrated errors, including derivatives, are $O(\beta^{-2})$ times the Gaussian integral. The first two logarithmic derivatives of that integral are bounded since $C\le\lambda^{-1}I$. Division and taking the logarithm therefore give the claimed estimates, with coefficient $\mathbb E W$.

The $d$ Gaussian coordinates are independent with covariance $C$. Wick contraction gives

$$
 \mathbb E U_h^2=d(d+2)R_h^2,\qquad
 \mathbb E(D_h z)^2=d(d+1)(D_hs)^2+2d(s_i+s_j)R_h-dR_h^2.
$$

Finally $\sum_{j}K_{ij}R_{ij}=2-(L_Ks)_i$ off the ground, by $L_K C=I$. Multiply by $s_i$ and sum to obtain $\sum_h K_h(s_i+s_j)R_h=2\sum_i s_i-\sum_h K_h(D_hs)^2$. This proves the formula for $B_J$.

**Removing the cap for integer powers.** Write $Z_\beta(p)$ for the full integral with weight $e^{-\beta\sum J_e(1-X_e)}X^p$. Uniformly even for arbitrarily large $p$,

$$
 Z_\beta(p)=I_\beta(p/\beta)(1+O(e^{-\eta\beta}))
$$

for some $\eta>0$. Off the cap the baseline energy has a uniform positive gap by compactness and connectivity. Spend half the baseline exponent on this gap. Using $|X|^r\le e^{-r(1-|X|)}$ bounds the remaining absolute integrand by $\exp[-(\beta/2)\sum K_h(1-|X_h|)]$. Keep only a spanning tree of maximum product of $K_h$. Integrating successive leaves costs at most $C_1(\beta K_h)^{-d/2}$ per edge: the one-coordinate density is proportional to $(1-t^2)^{(d-2)/2}$, and integration near either endpoint gives this bound. By the matrix-tree identity the maximum tree product is at least $\det L_K$ divided by the number of spanning trees of the complete graph (equivalently expand the determinant by Cauchy–Binet). This gives precisely the prefactor $O(\beta^{-d(m-1)/2}(\det L_K)^{-d/2})$ times the exponential gap. The local expansion gives a matching lower bound without the gap. At $p=0$ derivatives in $J$ up to order two cost at most polynomial factors in $\beta$ in this tail argument.

## 3. The balanced Hessian

Subscripts on derivatives here refer to individual weights. Direct inversion gives

$$
 H_{ef}=\tfrac d2 T_{ef}^2,\quad
 \partial_e C=-C b_e b_e^T C,\quad
 \partial_e R_h=-T_{he}^2,\quad
 \partial_f T_{he}=-T_{hf}T_{fe}.
$$

At balance $\partial_{ef}C=0$. Thus in differentiating $F$ twice, derivatives hitting the explicit weights give zero: $\partial_f R_e=0$ and $D_e\partial_f s=0$, and conversely. The remaining terms give

$$
 F_{ef}=\frac d4\left[P_{ef}-(d-1)\sum_h K_h D_h(u^2)D_h(v^2)\right]
 =\frac d4\big[P_{ef}+(d-1)Q_{ef}\big].
$$

For the first equality the potentials initially have grounded values. Shifting either by a constant does not change the cross sum: $\sum K_h D_h u D_h(v^2)=D_e(v^2)=0$ by balance, and likewise with roles reversed. For the second equality use the full Laplacian identity

$$
 (L_K u^2)_i=2u_i(L_Ku)_i-\sum_j K_{ij}(u_i-u_j)^2.
$$

Pair with $v^2$; the source term vanishes by the chosen shift. This also proves symmetry of $Q$. In particular the curvature contribution has positive sign.

Differentiating the full log integral at $p=0$ gives, on **every** connected support,

$$
 \operatorname{Cov}_{\beta J}(X_e,X_f)=
 \frac{d T_{ef}^2}{2\beta^2}+\frac{F_{ef}(J)}{\beta^3}+O(\beta^{-4}).
$$

On unit $K_m$ disjoint pairs have $P=Q=4/m^4$, hence the cubic coefficient is $d^2/m^4$. On unit $K_{2,4}$ two disjoint pairs in the larger part have potentials supported on their own terminals and $P=Q=0$.

## 4. Mixed increments at all scales

Write $\Delta_{a,b}U=U(a+b)-U(a)-U(b)+U(0)$, $r(a)=\min(1,\|a\|_1)$, and $H_J(a)=H(J+a)$. For positive scales put $w=r(a)r(b)$. The cap expansion yields

$$
 \Delta_{a,b}\log I_\beta=\Delta_{a,b} H_J+\beta^{-1}\Delta_{a,b}B_J+O(w\beta^{-2}).
$$

Indeed integrate a derivative for each increment of norm below one and use a difference of values for each larger increment. The same reasoning bounds $|\Delta B_J|/w$ uniformly, as detailed next.

**Continuity at infinite weights.** The functions $B_J$ and their first two $a$ derivatives extend continuously to the coordinatewise compactification $[0,\infty]^E$, jointly with the baseline $J$. To see this, along any converging sequence the inverse $C$ converges to the inverse quadratic form restricted to vectors constant across the infinite edges, extended by zero on the orthogonal complement. Indeed for any fixed load $y$ the minimizers of $x^TL_Kx/2-y^Tx$ are bounded, have bounded energy, and each limit minimizes the finite part on that subspace by comparison with each vector in it. Uniqueness gives convergence. Derivatives of $C$ are polynomials in $C$ by the inverse rule.

For an infinite edge $h$, $R_h\le1/K_h$ by the variational formula for resistance. The maximum principle for $C b_h$ gives $\|C b_h\|_\infty\le R_h$ since the ground has value zero. Differentiating $C L_K = I$ yields $\partial_g(C b_h) = -(C b_g)(b_g^T C b_h)$, whence $\|\partial_g(C b_h)\|_\infty \le \|C b_g\|_\infty |b_g^T C b_h| = O(1/K_h)$, and a second differentiation similarly preserves a factor of $C b_h$ so $\|\partial_f\partial_g(C b_h)\|_\infty = O(1/K_h)$. Thus $D_hs=(C b_h)_i+(C b_h)_j$ and $R_h$ are $O(1/K_h)$, also after one or two differentiations. All terms with an explicit divergent weight times either square therefore tend to zero, including their derivatives. This proves the assertion.

**Exact orthogonality.** If $T_{ef}(J)=0$ for every $e$ in the support of $a$ and $f$ in the support of $b$, these equalities persist at $J+sa+tb$ for all finite $s,t\ge0$. Indeed in coordinates whitened by $C_J^{1/2}$ the two families $C_J^{1/2}b_e$ span orthogonal spaces, and the updated inverse between the whitening factors is block diagonal. Consequently $R_e$ in the first family is independent of $t$, and conversely. The explicit $a_h R_h^2$ correction in $B_J$ has zero mixed increment. Hence

$$
 \Delta_{a,b}B_J=\int_0^1\!\int_0^1\sum_{e,f}a_e b_f^{\rm wt} F_{ef}(J+sa+tb)\,ds\,dt\ge0,
$$

where $b_f^{\rm wt}$ denotes the scalar entry of the increment $b$, not the incidence vector. Under the theorem's hypothesis there is a constant $c_J>0$ such that this is at least $c_J w$ for every such pair of increments. In fact all initially balanced Hessian entries are strictly positive in a common small neighborhood of $J$ by continuity and finiteness. Restrict the rectangle to $s\|a\|_1,t\|b\|_1\le\epsilon$ there, and use nonnegativity on its complement. If no balanced pairs exist, there are no such nonzero increments.

**Near orthogonality.** We prove that on any compact family in the theorem there are $\delta,\gamma>0$ such that

$$
 \Delta H_J/w\le\delta\quad\Longrightarrow\quad \Delta B_J/w\ge\gamma.
$$

Otherwise take a sequence with $\Delta H_J/w\to0$ and $\limsup\Delta B_J/w\le0$. Here $\Delta H_J\ge0$ by its entrywise nonnegative Hessian. Pass to subsequences with $J\to J_*$, each increment convergent coordinatewise in the compactification, and each norm converging in $[0,\infty]$. For each increment tending to zero also take a limit of its unit $\ell^1$ direction. Its **active set** is the support of that limiting direction; for each other increment use the support of its extended limit, including infinite entries.

Every cross pair of active indices is balanced at $J_*$. Indeed $\Delta H_J$ is nondecreasing separately in every increment coordinate, by the nonnegative Hessian. For active $e,f$ retain only increments of size $\epsilon r(a),\epsilon r(b)$ in these two coordinates, possible for all sufficiently small fixed $\epsilon>0$ eventually. If $T_{ef}(J_*)\ne0$, integration of $H_{ef}$ over this small rectangle bounds $\Delta H_J/w$ away from zero.

Now replace $J$ by $J_*$ and delete all inactive coordinates of both increments. This changes $\Delta B_J/w$ by $o(1)$. Explicitly, for each vanishing increment $a$ express its normalized difference on a function $U$ as

$$
 \int_0^1 \nabla U(x+sa)\cdot(a/\|a\|_1)\,ds.
$$

For two vanishing increments use the double integral of the Hessian. For a nonvanishing increment keep the ordinary difference and its denominator, which has a positive limit. In these formulas the extended arguments have the same limits before and after deletion, and normalized vanishing directions have the same limits. The continuity just proved and bounded convergence give the claim, with the new $w$ asymptotic to the old one. The modified increments are exactly orthogonal at $J_*$, so the preceding rectangle bound contradicts the assumed limsup. This proves the implication.

## 5. Conclusion

If $\Delta H_J/w>\delta$, its contribution dominates the uniformly bounded correction divided by $\beta$. Otherwise the correction is at least $\gamma w/\beta$ and the determinant contribution is nonnegative. In both cases $\Delta\log I_\beta\ge c' w/\beta$ for large enough $\beta$. Set $a=p/\beta$, $b=q/\beta$. Then $w\ge\beta^{-2}$ for $\beta\ge1$, so the exponentially small relative errors in Section 2 preserve the bound with a smaller constant. The full integrals are positive and their mixed log difference is exactly the log ratio in the theorem. Bilinearity finishes the proof.

For fixed monomials the quadratic coefficient of covariance is $d\sum_{e,f}p_e q_f T_{ef}^2/2$. If it vanishes then every cross pair is balanced, and the cubic coefficient is $\sum_{e,f}p_e q_f F_{ef}(J)$ by exact orthogonality and Section 4. Indeed the log ratio and covariance have the same leading coefficient since the separate moments tend to one. These two coefficient statements hold without strictness assumptions and extend by bilinearity to nonnegative polynomials when the quadratic coefficient vanishes for the cubic formula.

## References

- R. B. Griffiths, *Correlations in Ising Ferromagnets. I*, J. Math. Phys. **8**, 478–483 (1967), doi:10.1063/1.1705219; *II. External Magnetic Fields*, J. Math. Phys. **8**, 484–489 (1967), doi:10.1063/1.1705220.
- D. G. Kelly and S. Sherman, *General Griffiths' Inequalities on Correlations in Ising Ferromagnets*, J. Math. Phys. **9**, 466–484 (1968), doi:10.1063/1.1664600.
- J. Ginibre, *General Formulation of Griffiths' Inequalities*, Commun. Math. Phys. **16**, 310–328 (1970), doi:10.1007/BF01646537.
- H. Kunz, Ch.-Ed. Pfister, and P.-A. Vuillermot, *Inequalities for some classical spin vector models*, J. Phys. A: Math. Gen. **9**, 1673–1683 (1976), doi:10.1088/0305-4470/9/10/019.
- J. Bricmont, *The Gaussian inequality for multicomponent rotators*, J. Stat. Phys. **17**, 289–300 (1977), doi:10.1007/BF01014399.
- G. S. Sylvester, *The Ginibre inequality*, Commun. Math. Phys. **73**, 105–114 (1980), doi:10.1007/BF01198120.
