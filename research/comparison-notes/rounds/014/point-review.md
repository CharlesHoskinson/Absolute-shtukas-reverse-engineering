# Pointwise first-jet audit of AHE29

**Verdict.** The proposed dichotomy holds for the stated enlarged class of linear sections, the fixed ambient derivative, and v/M ≤ n. The new minimum at the first Frobenius endpoint for M=5 is zero on the unit-relative jet. It is five for the monomial section of AHE29. The freedom to prescribe the section's first coefficient derivatives matters.

## Precise model and answer

Use AHE29 §§1–2 (3185b14c, arithmetic-hodge-extension/16) and AKS38 §§1–2 (main, grh-comparison/105). Work over the root DVR B with uniformizer r, r^M=p, M=p^n, n≥1, b=r^v and a a unit. The base variation keeps r,b fixed. Use their A, f=V^M−a, S=A/(f), T=A/(p^v f), E=A/(p^v). The kernel of T→S is fE via the injective multiplication map. Use the full exceptional chart. It is essential that V^M−a remains a nonzerodivisor on the reduced-base ambient Laurent algebra, before imposing the strict equation.

At one base point, write a first-order linear section on the monomial basis as σ+fQ(z). Here σ is the monomial section, and Q sends each basis vector independently to an E-valued coefficient. Expand in the fixed Laurent V and monic W coordinates. Allow arbitrary integral values Q₀ and independent first coefficient derivatives Q₁, whose contribution under p^h∂_z is p^h Q₁. Only vanishing of the commutator at the point is imposed. Equivalently lift the basis by σ+f(z)(Q₀+zQ₁) on an unscaled jet and evaluate the scaled derivative, when that jet exists. This is no claim that the section remains horizontal on a neighborhood. When using the ordinary displacement with a nonintegral unscaled derivative, the corresponding convention is a scaled base jet with section coefficient variations still restricted to p^h E.

Take c≠0, g=v_p(c), valuations normalized by v_p(p)=1. Put

    λ=p^h c/M,    ν=b p^h c/M²,    τ=g+v/M−2n,    t=v_p(ν)=h+τ.

Under v/M≤n the integral threshold is h_tan=max(0,ceil(−τ)), since λ/ν=M/b is integral. For integer h≥h_tan the pointwise section exists exactly when

    t ≥ min(v,h).

Thus the least h is h_tan if τ≥0, and max(h_tan,ceil(v−τ)) = h_hor otherwise. For c=0 the zero variation with constant monomial lift works at h=0. No necessity statement for v/M>n is proved here.

## Sufficiency and the meaning of cancellation

Write C=fC₀ for AHE29 (29.1). In E the coefficient C₀ is ν times an integral map. If t≥v then C₀=0. If t≥h, choose Q₀=0 and Q₁=−C₀/p^h using the integral representative from (29.1). At the point all correction terms except p^h Q₁ vanish. This choice even preserves the unit since C₀(1)=0. This is division of an explicit lift in B before reduction. It requires no inverse of p in E.

## Necessity without dividing a torsion module

Suppose t<min(v,h). Reduce the entire section modulo p^v first. The target becomes T/p^v T=E and the source S/p^v S=E/(f). There is still a section of this quotient. This avoids cancellation in T, where ν may annihilate nonzero elements.

In the monomial coordinates define the B-linear operator on the ambient variables

    D(V^i W^j) = (i(M/b) − jV/(1−bV)) V^i W^j.

This is compatible with W^M=1−bV, and the variable part of the derivative is νD. On the source, use the same image formula reduced modulo f for each basis element. For fixed Laurent representatives of Q₀ and Q₁, the freely chosen coefficient derivatives contribute multiples of p^h. The separate derivative of the coefficient −a in f contributes −p^h ca Q₀, a multiple of νr since p^h c/ν=M²/b has strictly positive valuation. This latter term need not be divisible by p^h for g<0. Equivalently the full product derivative is f times the sum of the derivative of Q and the weight p^h c Q. Dropping the weight before checking its valuation would be unjustified.

Writing ν as a unit times r^(Mt), the intertwining defect for D therefore vanishes modulo r after cancellation: p^h lies in νrB, and the relation p^v=0 also has strictly larger r-order than ν. Formally lift the equality to A and use flatness to cancel r^(Mt) modulo r^(Mt+1). In particular we do not cancel ν inside E as if it were a unit.

Over k=B/(r), D preserves W-degree because W^M=1, with free basis 1,W,…,W^(M−1) even though that algebra is nonreduced. On the source it descends since D(V^M−ā)=0 modulo r. Include the W-degree-one source and project to the W-degree-one target. Both maps commute with D, and the resulting k-linear map is still a section of

    k[V,V⁻¹] → k[V,V⁻¹]/(V^M−ā).

The operator on both sides is L=ℓV∂_V−V, ℓ the residue of M/b. Here ℓ=0 or 1. Every nonzero Laurent polynomial has its top degree raised by exactly one by L, precluding a nonzero finite-dimensional stable image. The source has dimension M, a contradiction. The argument allows mixing of all W degrees before projection.

### Alternative proof robust under completion

In characteristic p one has L^p−ℓ^(p−1)L = −V^p as operators for odd p. Indeed the commutator with multiplication by V is ℓV, hence the displayed left side commutes with V by the iterated commutator identity in characteristic p. It is multiplication by its value on 1. This polynomial has degree p, top coefficient −1 and zero constant term. It commutes with L, so for ℓ≠0 its derivative vanishes and it equals −V^p. For ℓ=0 the formula is immediate. The identity extends to continuous completions. Intertwining therefore implies intertwining multiplication by V^p and hence by V^M. On the source this acts by ā, while on the target V^M−ā is a nonzerodivisor. This also rules out the section on a formal completion retaining that regularity, without any appeal to a highest Laurent degree. It cannot be transferred unchanged to a square-zero quotient where the regularity fails.

## Exact table

Entries use the order root, first endpoint, second endpoint. For p=5 the contacts are (1,5,2), with unit-relative g=(0,1,0) and ordinary g=(−1,0,−1).

| M | Variation | h_tan | Monomial h_hor | Pointwise minimum |
|---|---|---|---|---|
| 5 | Unit-relative | (2,0,2) | (3,5,4) | (3,0,4) |
| 25 | Unit-relative | (4,3,4) | (5,8,6) | (5,8,6) |
| 5 | Ordinary | (3,1,3) | (4,6,5) | (4,6,5) |
| 25 | Ordinary | (5,4,5) | (6,9,7) | (6,9,7) |

The ordinary first endpoint for M=5 changes from τ=0 to τ=−1. Its new pointwise threshold is six, so adding one to every unit-relative pointwise entry would be incorrect. AKS38's square-zero multiplicative class costs (1,1,2) and (1,4,2) remain separate. The result concerns neither a multiplicative splitting nor a supported transfer.

A rational check independently scanned h between the tangent and monomial thresholds for every table entry. I also checked the characteristic-p operator identity on powers V^i for 0≤i<2p and every residue ℓ at p=3,5,7,11. These finite checks supplement the proof.
