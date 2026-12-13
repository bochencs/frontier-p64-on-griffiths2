# Invariant GKS2 at low temperature

For fixed spin dimension $n\ge3$ and fixed strictly positive weights on **any finite complete graph**, one sufficiently low temperature works for **all** nonnegative-coefficient polynomials in the dot products, with no degree bound. The covariance is strictly positive if both observables contain a nonconstant term. The result also holds under a voltage criterion covering arbitrary positive weights on $K_{3,3}$, the four-rim wheel and the triangular prism. Observables may use missing edges.

[Proof.md](Proof.md) proves a quantitative moment-ratio bound. The key ingredients are a nonnegative cubic coefficient at every balanced bridge, uniform Laplace estimates even for powers much larger than the inverse temperature, and a compactness argument for nearly orthogonal perturbations. The threshold is existential and locally uniform in the weights. The argument does not settle intermediate temperatures or all connected supports.

Run the exact checks with standard Python 3.10 or later:

```sh
python3 -B verify.py
```

The checks use integers and rational arithmetic. They compare the bridge formula with a separate Wick calculation and test finite high-temperature expansions. The proof itself is analytic.

For the exploratory search, with NumPy and SciPy installed:

```sh
python3 -B scan.py
```

[log.md](log.md) gives the search domains, formulas and results. No negative covariance was certified.

## References

- R. B. Griffiths, *Correlations in Ising Ferromagnets. I–II*, J. Math. Phys. **8**, 478–489 (1967), doi:10.1063/1.1705219, doi:10.1063/1.1705220.
- D. G. Kelly and S. Sherman, *General Griffiths' Inequalities on Correlations in Ising Ferromagnets*, J. Math. Phys. **9**, 466–484 (1968), doi:10.1063/1.1664600.
- J. Ginibre, *General Formulation of Griffiths' Inequalities*, Commun. Math. Phys. **16**, 310–328 (1970), doi:10.1007/BF01646537.
- H. Kunz, Ch.-Ed. Pfister, and P.-A. Vuillermot, *Inequalities for some classical spin vector models*, J. Phys. A: Math. Gen. **9**, 1673–1683 (1976), doi:10.1088/0305-4470/9/10/019.
- J. Bricmont, *The Gaussian inequality for multicomponent rotators*, J. Stat. Phys. **17**, 289–300 (1977), doi:10.1007/BF01014399.
- G. S. Sylvester, *The Ginibre inequality*, Commun. Math. Phys. **73**, 105–114 (1980), doi:10.1007/BF01198120.
