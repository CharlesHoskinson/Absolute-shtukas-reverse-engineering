# Completing the moving-column resonance test

Use [Minors](Minors.md) and its period hypotheses, including d≥M=k+1, p>k+2 and p∤d. Here we compute the missing case d≡1 modulo p even where the [A164](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/research/kummer-frobenius/A32/odd-primes.md) first-column correction matters. In particular for all these depths, including the other residue cases, the bottom projection gap g=s'−s satisfies

    0 ≤ g ≤ 3.

For ν+g≤T=2d−M and ν<T this gives b=ν+g. For g>0 the analytic wedge after primitive division has order ≥T+1, as in Minors. Outside this range use the finite minor test. The inequality concerns the gap before adding the cyclotomic order.

## Formula

Suppose d≡1 modulo p and set r=ord_p(d−1). For n=M and n=M−1 separately let L_j be the Lagrange polynomials for the first n nodes 1,1/2,…,1/n. Put

    f_j=L_j(1/d),     δ_j=p^(p−2) η₀^(p−1) L_j(1/p),
    λ_n=p−1−n,        u_n=min(r,λ_n).

Set e_n=1 precisely when r=λ_n and f_n−δ_n f₁/(1+δ₁) vanishes modulo p^(r+1). Otherwise set e_n=0. Then

    B_n=min(n−1,u_n+e_n),
    s=d−M+B_M,     s'=d−M+1+B_(M−1).

To prove this, divide the moving column by its leading scalar. After the row scalings the first n entries agree with E(1/d) modulo p^(2d). The uncorrected node basis gives coefficients f_j and the correction to the first basis column has coefficients δ_j. Inverting this single column change gives exactly f_j−δ_j f₁/(1+δ₁) for the leading vector. Here f₁ is a unit, every other f_j has order r, and every δ_j has order λ_n by the product formula for L_j. Column one therefore has a unit coefficient. Errors of order 2d cannot affect the weighted minimum since the first coefficient already bounds it by n−1 after shifting by n.

If r≠λ_n the last coefficient has order u_n. At equality, at most one j≥2 has a leading cancellation. In fact writing P(x)=∏_{i=1}^n(x−1/i), the ratios f_j/δ_j for j≥2 have a common nonzero residue factor times 1/(1−1/j): use L_j(x)=P(x)/((x−1/j)P′(1/j)) and note that p(1/p−1/j) reduces to 1. These residues are pairwise distinct. Thus if the last cancels, the penultimate coefficient has order u_n, and the weighted minimum increases by one unless capped by column one. This proves the formula using the same projected basis as in Minors.

Since λ_(M−1)=λ_M+1, the value u_n increases by at most one on shortening the basis. Including e_n gives B_(M−1)≤B_M+2. This proves the bound on g. When r=λ_M+1 and λ_M+2≤M−2, a penultimate-size cancellation gives g=3 provided B_M=λ_M and B_(M−1)=λ_M+2. The next example verifies attainment without assuming an arbitrary bottom digit.

## Example

At k=6, p=11, M=7 the values λ_M,λ_(M−1) are 3,4. Take d=1+u·11⁴ with 1≤u≤10 and t=11^d. The residue f₆/11⁴ at n=6 is a nonzero constant times u while the correction residue is fixed and nonzero. Thus exactly one u gives e₆=1. Then B₇=3, B₆=5, and g=3. The bottom is primitive by the [AP48b test](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/26-fixed-cyclotomic-constants.md) as in [the minor audit](minors-review.md). This yields b=3. It is a local Tate example. No global realization is needed.

The unique multiplier is u=6 and d=87847. The [audit](node-review.md) also verifies the triple (60,11^87847−60,11^87847), giving an index factor 11³ at weight six under the common global assumptions. The auxiliary unit enters the critical test through a tenth power modulo 11, hence cannot change this example.

## A bound independent of k except through the cyclotomic order

For every d≥M under the hypotheses above,

    b ≤ 3 min(ν,d) + 3.

If ν≤T−3 then b=ν+g≤ν+3, and independently b≤3d−3 by the two-grade determinant in [AP66.2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/39-faithful-marked-quotient.md). Otherwise ν≥T−2≥d−2, so the same determinant gives the bound. This covers a zero bottom as ν infinite. Consequently on this set of good primes the constant part of the summed inverse loss is at most 9h/(k+1), since Σ d log p≤3h. The remaining term 3Σ min(ν,d)log p is not controlled here. There is no claim that this replaces the finer averaging estimates of CB66.
