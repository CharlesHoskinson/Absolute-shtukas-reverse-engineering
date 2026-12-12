# Round 6. Correspondences with one Frobenius reduction

**Result.** Passing from a self-map to two maps from an auxiliary curve still encounters a contact obstruction if their reductions differ by a single Frobenius power throughout the relevant disks. We prove an independent lower bound on the mismatch of the three marked fibers. At a mismatched disk where both generic contacts are positive, we give a linear lower bound on the denominator exponent of horizontal transport as jet precision increases.

The global bound concerns geometric degrees and the local bound concerns finite denominators. Neither is a real height inequality. They do not apply automatically to a reducible special fiber with different orientations on different components, to changed marks or to a higher mixed comparison.

## 1. An unconditional marked fiber inequality

Let C be a smooth connected projective curve over an algebraically closed field of characteristic zero. Let f,g be nonconstant rational functions of degrees d and Nd, N≥3 an integer. Write e_f(P,i) for the multiplicity of P in the fiber over i in {0,1,∞}, taking zero off that fiber. Define

    D_i = sum_P max(N e_f(P,i) − e_g(P,i), 0).

The sum is unchanged if the difference is reversed, since both weighted fibers have degree Nd. The total discrepancy satisfies

    (2N+1)(D_0+D_1+D_∞) ≥ 3Nd.                       (6.1)

Here and below we use the usual equality of degrees of zero and pole divisors on a proper curve, [Stacks, Tag 02RU](https://stacks.math.columbia.edu/tag/02RU). In particular all fibers have the same total multiplicity, by applying this to f−a. No arithmetic conjecture enters.

**Proof.** To study the fiber i, use a common fractional linear change sending it to 1 and the other two marks j,k to 0,∞. Denote the transformed functions by F,G. Let H=G/F^N. Its pole degree is at most D_j+D_k. At any point the pole contribution is bounded by the sum of the positive parts of N e_F(0)−e_G(0) and e_G(∞)−N e_F(∞), with the point suppressed. This argument allows different source and target supports.

If H is nonconstant, H−1 vanishes to order at least min(e_f(P,i),e_g(P,i)) at each common point of the i fibers, since G−1 and F^N−1 both vanish there to at least that order. Therefore

    Nd ≤ N sum_P min(e_f(P,i),e_g(P,i)) + D_i
       ≤ N(D_j+D_k)+D_i.

If H is constant then G=c F^N. For c≠1 the i fibers are disjoint. For c=1 their common points have identical multiplicities since X^N−1 has a simple zero at 1. In either case D_i≥(N−1)d, which suffices alone for (6.1) when N≥3. Otherwise sum the three inequalities to finish. No optimality is claimed.

Even for N=2, zero total discrepancy is impossible. Equalities of divisors would give g=a f^N and g−1=b(f−1)^N for nonzero constants. As f is transcendental over the constant field, differentiating the implied polynomial identity at 1 gives aN=0.

## 2. Local comparison on a disk where both projections ramify

Over a complete mixed-characteristic DVR O with fraction field K and uniformizer π, choose disk coordinate Y. Suppose source and target Tate parameters along the two projections have the form

    q_s = c_s Y^(2s) A² U,       q_t = c_t Y^(2t) B² V,

where s,t>0 are generic contact orders, c_s,c_t are nonzero constants, A,B in O[[Y]] have nonzero constant terms over K and nonzero reductions, and U,V are integral units. Denote the orders of the reductions of A,B by a,b and set

    m_s=s+a,   m_t=t+b,   r=a+b,   Δ=s m_t−t m_s=s b−t a.

For example, substitute the two cusp parameters Y^s A and Y^t B into the normalized Legendre expansions of [Round 4](../004/Result.md). Composition converges in the (π,Y) topology when these parameters have zero constant term. Both may have many additional zeros over the disk.

Use the pure Tate connections ∇ω=b_flat dlog q, ∇b_flat=0. The [reviewed matrix calculation](review.md) with residues 2s and 2t gives the horizontal comparison from target to source, after constant normalization, as

    [[1, h], [0, t/s]],     dh = dlog q_t − (t/s) dlog q_s.

Write θ=Y d/dY. Then

    E = s θB/B − t θA/A = (s θh − s θV/V + t θU/U)/2.        (6.2)

All ordinary series divisions in (6.2) are taken over K[[Y]]. For p≥5, if π^L clears h through degree n, L≥0, then it clears E to the same degree.

**Finite obstruction.** When Δ≠0, r>0 and every such L satisfies

    L ≥ floor(n/r) − v_π(Δ).                                (6.3)

The proof also holds for a jet satisfying (6.2) through degree n. Hence a single bounded horizontal comparison forces equality of the contact ratios t/s=m_t/m_s. For A=1, B=(1−(1−Y)^p)/Y, s=t=1, the lower bound on E is attained at every prefix by the leading log terms of [Round 5](../005/Result.md), after applying θ. The corresponding bound on h can have additional losses from division by the coefficient index.

**Proof of (6.3).** Work in the π-adic completion of O[[Y]][1/Y], whose negative Laurent coefficients tend to zero towards negative infinity. Reduction modulo any π^j has a finite negative tail. Coefficient extraction and θ are continuous there. For a series P of residual order u write P=Y^u W(1+πZ) with W the integral unit obtained from its terms of degree at least u and Z supported in degrees ≥−u. In this ring P is invertible. The constant coefficient of θP/P is u. Indeed θW/W has zero constant coefficient and the last contribution is θ log(1+πZ), with logarithm converging after allowing a fixed scalar denominator since j−v_π(j) tends to infinity. A logarithmic derivative here is calculated in the completed Laurent ring. Its constant coefficient can differ from that of the ordinary expansion at zero.

Put P=AB and Q=sA θB−tB θA. In the Laurent ring the constant coefficient of Q/P is Δ by the preceding identity. In the ordinary ring let E_n be the truncation of E. Then π^L(Q−P E_n) is integral and divisible by Y^(n+1). The series E_n has zero constant coefficient. In the expansion

    1/P = Y^(−r) W^(−1) sum_{j≥0} (−π Z)^j

the jth term has lowest possible degree −(j+1)r. Thus multiplying by the integral remainder of order n+1 gives no constant term for j<floor(n/r). Every later contribution is divisible by π^floor(n/r). The resulting constant coefficient is π^L Δ, proving (6.3). This avoids interchanging incompatible expansions of the inverse.

## 3. Consequence and geometric qualifications

Suppose on the generic curve above that the two maps reduce as g_bar=f_bar^N for N=p^l, l≥1, on the special disks of the marked fibers. Assume after finite extension each relevant generic point has a common smooth disk with local parameter centered at it, with the two marked parameters integral and nonzero after reduction, and that the normalized Tate presentations apply there. In particular the special orders satisfy m_t=N m_s. The degree hypothesis is retained explicitly. At a point where just one map hits a mark generically and the other is generically smooth, invertible regular horizontal comparison is already impossible if the residues are respectively nonzero nilpotent and zero. Indeed a horizontal matrix for two nilpotent log residues has invertible constant term if generically invertible: its determinant solves a regular scalar differential equation because the residue traces vanish. A nonzero determinant of positive order would have nonzero logarithmic residue. The constant matrix must therefore conjugate the two residues, a contradiction.

At a shared marked point the two marks agree because their reductions do. A bounded matrix forces t=Ns by (6.3). Thus a compatible bounded system would imply D_i=0 for all i, contradicting (6.1). More quantitatively, the positive deficits of total size at least 3Nd/(2N+1) occur entirely at unsupported points or disks where the normalized denominator requirement grows at least as in (6.3). The sum counts multiplicity. It need not count many distinct points.

The [independent internal review](review.md) flags the twist at the raw Legendre infinity cusp. A constant unramified extension alone does not remove it. A specified common ramified parameter change multiplying both generic and special orders by the same factor preserves their ratios. One must still check the actual uniform bounds in the resulting frames. The argument does not assert that an arbitrary cover admits these disk presentations, or that the original compact-support comparison supplies such a horizontal matrix. A natural remaining case is a correspondence with more than one special component, where opposite contact ratios may occur.

## 4. Verification

[Lean](../../formal/CuspBudget.lean) checks the pointwise overlap inequality, combination of the three scalar bounds including the constant alternatives, and impossibility of simultaneous power identities given injective polynomial evaluation. Build and axiom report covers these five declarations. The curve divisor arguments, the completed Laurent ring calculation and the geometric hypotheses remain outside Lean.

[Arithmetic checker](check.py) uses exact triangular division for E, independent of the Laurent expansion. [Run record source](check.py) gives 121,604 prefix comparisons on 1,204 disks with 17,151 positive bounds attained. A first run used ordinary division when a coefficient sum was empty. That error surfaced on the binomial test and was corrected by explicitly coercing the divisor to a rational number. These finite checks do not establish the theorem by themselves.
