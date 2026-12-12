# Round 12. Finiteness of simultaneous horizontal Hodge matches

**Result for the prescribed transport law.** Only finitely many primitive high-dyadic triples admit an interior integer lift matching the regular horizontal line in all active charts to four times the gap depth. This is ineffective finiteness. [Round 1](../001/Result.md) already excluded such lifts through H≤2^256 at the weaker midpoint depth. The weaker condition at arbitrary height remains open.

A [second argument](Height.md) proves that permitting denominators of any fixed polynomial growth still leaves only finitely many triples for exact horizontal matching. No implication from the master plan to a common horizontal rational line is assumed.

## From a local line to global integer polynomials

Use primitive L+R=H, gap product B=LRH stripped of all powers of 2 and 3, and the [Round 4](../004/Result.md) normalization. For each p≥5 dividing B there is one gap n divisible by p. Write d=v_p(n). The rows list (n,M,U,σ).

    L, H, u,   +1
    R, H, H−u, −1
    H, L, u,   +1

Set x=n/M and w=U/M. The assumption of depth e means w agrees with w_flat(x) modulo p^e. This uses a separate Tate parameter q at each place. Define

    Z=H+L−3u,    C=H²−HL+L²,    D=(H+L)(2H−L)(H−2L)/2.

In particular D is integral since at least one factor is even. The Legendre quantities T,c,h of Round 4 are 4σZ/M, 16C/M², 64σD/M³ by substitution. For the Tate scaling s there, put λ=−σMs/4, a unit. Then

    Z ≡ λE₂(q) mod p^e,    C=λ²E₄(q),    D=λ³E₆(q),    v_p(q)=2d.

The odd signs change together at R. E₂,E₄,E₆ are the normalized series with divisor-sum coefficients −24σ₁, 240σ₃, −504σ₅. This is the only geometric input into the polynomial argument.

## Four times the depth suffices

Use P=5Z³−3ZC−2D. The matched expression is λ³ times

    5E₂³−3E₂E₄−2E₆ = 51840 q² + O(q³).

Thus p^min(e,4d) divides P for integral u. Crucially [the elementary descent](Cubic.md) proves P≠0 for any interior grid point, since u=L would contradict d_H>1 dividing both H and u. Also |Z|≤2H, C≤H², |D|≤2H³, so |P|≤50H³. At all depths e_p together this gives

    ∑_(p|B) min(e_p,4d_p) log p ≤ 3 log H + log 50.

By the [fixed-place theorem](../001/Result.md), for any ε>0 one has B>H^(1−ε) eventually. The total missing precision relative to four times the gap depth therefore costs at least (1−4ε)log H−log 50 in log index. If e_p≥(3+δ)d_p for any fixed δ>0 at all active primes, choose ε with min(3+δ,4)(1−ε)>3. The last inequality becomes impossible for sufficiently large H. This proves finiteness, including the advertised 4d case. The same proof works after omitting an additional fixed finite set of primes.

For the normalized integral power chains of [Round 5](../005/Result.md), a chain of length 3d_p at precision ≥3d_p+1 supplies at least 3d_p+1 layers. This alone does not give a uniform δ for unbounded d_p. Length 4d_p−1 at precision ≥4d_p does, as does an infinite exact chain. The theorem concerns a single common original integer, with separate intermediate choices allowed.

## A shorter independent argument for exact matching

For Q=5C²+14Z²C−35Z⁴+16ZD the exact series after removing λ⁴ starts at 11612160 q³. Its leading coefficient is 2^12·3^4·5·7. All higher terms have valuation at least 8d, strictly above 6d+1. Thus at each active prime v_p(Q)=6d+1 if p=5 or 7 and 6d otherwise. When B>1, this alone proves nonvanishing. Consequently B⁶ gcd(B,35)≤685H⁴ for an exact interior integral match, another ineffective finiteness proof without descent. If B=1 use the fixed-place bound directly for finiteness. See [independent reading](review.md), where the letter P denotes this quartic.

## Verification and scope

[contact.py](contact.py) recovers the two series and checks 876 specializations including reflection, swapping and perturbation at depth 4d. [descent.py](descent.py) checks the residue exclusions, Bezout identity and 366538 rational abscissa candidates. Run both under Python 3 with assertions enabled. [The cubic audit](audit.md) rechecks the transformation, nonvanishing, local congruence and height cutoff argument. [FlatObstruction.lean](../../formal/FlatObstruction.lean) verifies nine algebraic implications, including the cleared descent formulas, linear-term series cancellation and the size implication. It does not certify the finite enumeration, Tate input or Subspace Theorem.

These are obstructions to one candidate for F0.7a-H and F0.5c-H. Neither the global Hodge norm inequality nor the impossibility of all integral comparison geometries follows. An effective list of exceptions, a geometric necessity argument or a construction avoiding the simultaneous condition remains open.
