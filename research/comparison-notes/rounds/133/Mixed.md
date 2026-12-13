# Mixed transport through arbitrary polynomial degrees

The lower bound on the starting list survives both changes of direction and unbounded polynomial excursions. The [forward argument](../132/Excursions.md) discards high terms by projecting to a quotient. Right multiplication can bring them back. Instead of multiplying points of the quotient on the right, we use finite differences of polynomial tests under its left action.

## Statement

Use [the forward notation](../132/Excursions.md#statement). Work with upper unitriangular matrices of size s+1 over ℚ[X₁,…,Xᵤ]. Step w means column minus row w. The subgroup N has degrees <w in each entry, while K has no terms of degrees <w there. Factor uniquely as g=π(g)k with π(g) in N and k in K. Write g·x=π(gx) for x in N and o for the identity. This is a left action since π is right K-invariant.

Take any nonempty path of finite nonempty lists, uniform on indices with repetitions allowed. The starting list of size M lies in N. In the terminal list, conditional on all terms of degrees ≥w, the coefficients of degrees <w are independent and uniform on sets of size at least 2s. There is no degree bound on words or intermediate lists. Impose the following **formal** partial permutations.

* Forward A to B. Independently sample g in A and U in B. For each U choose a word in simple moves I+aE. At every occurrence with a(0)≠0 and preceding prefix F, require a matching on A by g ↦ gR(1), where R(t)=F(I+t bE)F⁻¹ and b is a polynomial with b(0)≠0, fixed for that occurrence and word. The expected sum of missed fractions over these occurrences is at most η≤1/(24s²).
* Reverse B to A. Independently sample U in B and g in A. For each g require a matching on B by U ↦ gU. The expected missed fractions sum to at most 1/8 on each consecutive reverse run.

Let ε>0 bound the first transition's loss in the applicable sense. Then

    log M ≥ D log(3/(8ε)),    D = ∑_{w=1}^s (s+1−w) binom(u+w−2,w−1).

The exponent in u is unchanged from [the bounded mixed-path result](../130/Reverse.md). The present loss and terminal assumptions are stronger. The forward direction allows nonconstant offsets having nonzero constant term. Pure monomial offsets on moves without constant term need no matching here. No claim is made for field-only matchings at unbounded degrees, leakage of actual packets, or the global degree inequality.

## Tests at all starting points

Weight each coefficient of a step-w entry of N by w. For a list A let p(A) be the largest probability of f(g·x)=0 over x in N and nonzero rational polynomials f on N of weighted degree at most s.

For fixed h the coordinate of step w of h·y equals that coordinate of y plus a polynomial of weight at most w−1. Indeed in hy this holds before splitting. In the recursive factorization subtract products of an N entry of step i and a K entry of step w−i. Inductively the latter has weight at most w−i−1 in y since the leading y term at that step is entirely low. This proves the assertion and the induction for the K entries. Consequently left substitution preserves nonzero tests, and

    Δₕ f(y) = f(h·y) − f(y)

has strictly smaller weighted degree whenever it is nonzero.

For the terminal list and fixed x, regarding the low coefficients of g as variables and fixing its other coefficients, π(gx) likewise has the identity as its leading weighted part. The same induction applies since the only term of weight w in (gx)ᵢⱼ comes from gᵢⱼ. Hence a nonzero test remains nonzero of ordinary degree at most s. The [box root bound](../132/Excursions.md#the-quotient-and-the-tests) gives p≤1/2.

For a reverse step of loss ρ one has p(B)≤p(A)+ρ. Indeed the matching compares f(U·x) with f(g·(U·x)). For every fixed U the latter vanishes with probability at most p(A).

## Reaching arbitrary points with corrections

For a forward step suppose p(B)≤5/8. For each U remove the constant terms by replacing a with a−c b where c=a(0)/b(0) at each required occurrence. The resulting word V lies in K. As in [the deletion identity](../132/Excursions.md#deleting-constants), U=T V where T is the product of R(c) in reverse occurrence order. We have T·o=U·o. We do **not** assume T·x=U·x for other x.

Fix any nonzero test q and point x. Independently draw 4s such blocks T₁,…,T₄ₛ from B. With probability at least 1/3 some ordered subproduct, possibly empty, sends x outside the zero set of q.

To prove this, start with q₀=q. At draw i, replace the current nonconstant polynomial h by Δₜ h for T=Tᵢ if h(T·o)≠h(o). Otherwise retain h. Keep constants unchanged. The replacement is nonzero and lowers weight by at least one. Conditional on any past with h nonconstant it occurs with probability at least 3/8, by applying p(B) to the nonzero test h−h(o) at o.

Let b be the probability the final polynomial is nonconstant. At every prior time the probability of being nonconstant is at least b. Expected degree therefore decreases by at least 3b/8 per draw, so 4s·3b/8≤s and b≤2/3. Every final polynomial is a linear combination of q pulled back by ordered subproducts, since substitution appends a factor on the right. A nonzero constant cannot vanish at x. This proves the assertion without requiring any one correction to work for all starting points.

## Charging the escapes

Fix a test f and x on A. For each fixed g with f(g·x)=0 apply the preceding assertion to q(y)=f(g·y). The random blocks are independent of g. Thus with probability at least one third conditional on that g, some ordered subproduct gives a nonzero value.

For a fixed sequence of blocks, expand their concatenation into individual factors R and allow a separate rational parameter at each occurrence. All ordered subproducts of blocks occur by setting skipped parameters to zero. Starting from f(g·x)=0 add the factors from right to left, requiring vanishing for every choice of suffix parameters. For a fixed suffix, as g varies along one matching chain the argument before projection is gR(t) times fixed matrices. It is affine in t. The projected test has degree at most s in t by the weighted recursion for π. If universal vanishing fails anywhere on the chain, fix a witnessing suffix. At most s positions can have satisfied the preceding condition. Each chain costs one unmatched index, so the [chain bound](../132/Excursions.md#deleting-constants) applies even with the fixed x on the right.

Averaging over blocks, whose expected total missed fraction is at most 4sη, gives

    Pr[f(g·x)=0] / 3 ≤ 4s²η,    hence p(A) ≤ 12s²η ≤ 1/2.

Reading the path backwards now bounds p by 5/8 everywhere. Each reverse run adds at most 1/8 and each forward transition restores 1/2.

## The first transition

Take 8ε/3<δ<1, the conclusion being trivial if this interval is empty. More than 5/8 of the sampled words or multipliers have each missed fraction at most δ. For a forward start every such R(1) lies in N by a matched pair. Hence all R(t) lie in N and π(U)=T. For a reverse start a matched pair likewise puts each good g in N.

Taking the coefficients of degree w−1 on step w is additive on N, since cross products have degree at most w−2. The good projections of U or g span this D-dimensional layer by the p bound at o applied to linear tests. Therefore the available matching translations span it as well. Choose D independent ones and apply [the line entropy estimate](../128/Offsets.md#why-the-dimension-costs-entropy) to get log M≥D log(1/δ). Let δ decrease to 8ε/3.

## How much matching is necessary?

All the same conclusions hold for matches in the truncated ring obtained by discarding monomials of total degree ≥s. This is a ring quotient, and π, the layer of degree w−1, and every terminal low coefficient are unchanged. A required offset still generates a free rational line because its simple entry has nonzero constant term. Thus every matching-chain argument works directly in the quotient. Equality after evaluation at a field point alone need not imply this truncated equality.

The condition b(0)≠0 matters when some moves are exempt. [A change of origin](../134/Origin.md) handles arbitrary nonzero offsets when every nonzero move is matched formally. Take s=u=1, so group multiplication is addition, and m≥25. Consider the two forward transitions

    {0}   →   {jX : 0≤j<m}   →   {a+kX : a∈{0,1}, 0≤k<24m}

with integer indices and one move per word. The first transition has no required offsets. In the second allow b=X even when a=1. Translation by X misses just 1/m of the middle list, and the terminal box has the required independence. Even an additional final left matching by each old element misses less than 1/24 in the new list. Taking ε=1/m would give M≥3m/8 although M=1. The counterexample concerns this relaxed matching rule. It does not assert that such offsets are arithmetically admissible in IR77.

[Lean](../../formal/OrbitDifference.lean) checks survival of vanishing under the updates and the expected-degree calculation given the drift inequalities. The [examples](check.py) test the noncommuting order, the need for subproducts, and the offset hypothesis. The full proof is a local deduction awaiting independent review.
