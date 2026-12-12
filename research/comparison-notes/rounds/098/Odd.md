# An odd-degree obstruction even with unlimited new ramification away from marks

Local deduction awaiting independent review. Fix n≥1 and a real B≥2. There are infinitely many [sharp family](../096/Sharp.md) points for which every odd-degree extension E/F of degree k unramified at the marked places and every nonzero recomputed comparison satisfy

    s ≥ log B/(2k).

Thus at any fixed odd degree corrected excess is unbounded across points under this restriction, even if the budget for χ is unlimited. This contrasts with the [quadratic infimum](../097/Recompute.md) on the very same points.

Choose a prime ℓ>B congruent to 1 modulo 8 times the product of odd primes ≤B. By quadratic reciprocity every positive integer ≤B is a square modulo ℓ. Choose arbitrarily large primes p in a fixed nonzero nonsquare class modulo ℓ. Both progressions use Dirichlet's theorem. In choosing the odd b in [1,T] require b≡2T+ℓ modulo ℓ². This makes ℓ divide A exactly once. Of the M=T/(2ℓ²)+O(1) candidates, each odd prime q other than ℓ costs at most 2(M/q²+1) exclusions for squarefreeness of 2T±b, up to q≤√(3T). Excluding multiples of p costs at most M/p+1 more. The same convergent bound as in round 96 leaves a positive count as p grows with ℓ fixed.

Let J and Z be as in [Price](../097/Price.md). The relative discriminant J is uncorrected since all marks are unramified. Its ideal class is a square. Indeed, choose an integral F-basis of E in the sense of a vector space basis consisting of integers. The discriminant of its span generates J times the square of the index ideal, by local change of basis. Thus [Z]=[P]^k[J] implies Z P^(−k)=(t) H² for some fractional ideal H and scalar t in F.

Suppose NZ≤B. Both Z and P avoid the unique prime over ℓ. Adjust H to valuation zero there by a power of the principal ideal (√(−A)), absorbing its square into t. Then t is a local unit. Its norm reduces to a square modulo ℓ because conjugation acts trivially on the residue field. Taking norms in the ideal equality gives NZ/p^k a square modulo ℓ, impossible since NZ is a square and p^k is a nonsquare. Hence NZ>B and 2ks≥log NZ proves the claim.

Allowing marked ramification can change the discriminant class after correction. The following refinement keeps track of the removed factor.

## Allowing arbitrary ramification and measuring what was removed

In fact one can isolate a necessary exception even without the unramified hypothesis. Let M be the ideal norm down to F of the removed marked factor, the product of w^(e_w−1) over the marks upstairs. The full relative discriminant is JM, so [ZM]=[P]^k[JM]. Repeat the residue argument with ZM replacing Z. If NZ≤B and NM has no prime factor above B to an odd exponent, write NM as a square times an integer supported on primes ≤B. The prime ℓ might occur to even order in NM. Remove the corresponding even power of the unique prime above ℓ from ZM, preserving the square class, before applying the residue argument. The resulting ideal norm is now a unit square modulo ℓ, again impossible. Thus every odd-degree comparison satisfies at least one of

    2ks > log B,    some rational prime q>B occurs to odd order in NM.

In particular 2ks + log NM > log B. Restricting only the squarefree part of the removed norm already suffices. Ramification whose removed norm is a square cannot resolve the obstruction, regardless of its size. This includes extensions Galois of odd degree since then every e_w is odd. No bound is claimed on s alone when the second alternative occurs.
