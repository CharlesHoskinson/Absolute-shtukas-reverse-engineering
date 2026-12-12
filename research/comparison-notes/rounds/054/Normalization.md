# Comparing the digit loss before and after cubic descent

**Conditional on [SC3 §§5–6](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/210d3f6b29e9a9ea9c405e9a4d971d7fd49bd43b/research/independent/second-construction/central.md).** Let a good base prime away from 6N have positive three-point boundary order k. Set g=gcd(3,k), e=3/g. The boundary order upstairs is k/g by the relation 3D with the pulled-back boundary. The normalized logarithmic weight of the primes above it is 1/e times the base weight. For character one the loss on passing to the normalized lattice, measured in base log units, is

    L=(k/g − ceil(k/(gN)))/e.

This is the difference of the two lattices, so the identical inverse different in the two descents cancels. Restoring the factor three of the boundary map gives

    k−1 = 3L + (g−1) + g (ceil(k/(gN))−1).

Thus substituting the loss alone for the exponent in the SC4 pair condition would be incorrect. Even when N>k, k=3 yields loss zero and required exponent two. At fixed N the last term is unbounded as k grows. For k not divisible by three and N>k, 3L=k−1 exactly.

There is a direct three-point lattice interpretation over the rationals. Take coprime positive a+b=c, choose N greater than every valuation of abc, and on the good primes replace the SC4 exponents k−1 by 3L, keeping the full conditions at excluded primes. The three gap moduli still divide the gaps and are pairwise coprime. The index of the full lattice in this weakened lattice is exactly

    ∏_{p∤6N, p|abc, 3|v_p(abc)} p².

Indeed the constraints on u,v,u+v have independent moduli by the Chinese remainder theorem. The primitive diagonal is unchanged, so the step in the transverse slope difference drops by precisely this factor by the determinant argument of SC4. The factor is unbounded even if N grows. Take a=1, b=p³, c=p³+1 at primes p>3 and N a power of two greater than log₂ c. The p factor alone contributes p². This tests a proposed identification of lattice constraints. It does not contradict SC3's determinant estimate or supply the missing independent lower bound.

## Why this discrepancy still leaves interval rigidity intact

Consider pairwise conditions on an interval formed using just 3L at the good primes, for a common N≥2. For a pair at exact p-adic distance exponent two the weakened exponent is 2−ceil(2/N)=1. Thus consecutive pairs at distance p² still give the required SC4 congruences. The [interval proof](Result.md) applies if the omitted primes dividing 6N have total log weight o(√M) on an interval of length M. For example this holds for all powers of two N.

For an isolated further point n, each good prime p²≤(M+1)/2 gives at least two consecutive representatives of n modulo p² in the initial interval. Their differences from n cannot both be multiples of p³. This supplies one match at exact exponent two. Thus the same argument as [Sparse](Sparse.md) propagates the affine rule under the weakened condition if limsup log X /√M < 1/√2 and K=o(M). The Lipschitz bound is still an assumption. These pairwise tests define a candidate rule on many pairs. They do not construct a canonical derivative from the determinant.
