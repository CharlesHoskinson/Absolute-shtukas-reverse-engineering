# Round 1 — The cost is asymptotically unavoidable in the fixed-frame model

This note uses the [two-endpoint model](../../phase2/Report.md). It does not assume abc, an effective Subspace Theorem, or a claimed absolute-shtuka theorem. Two results have different scopes. The first applies asymptotically to all primitive triples for fixed excluded primes. The second is an effective finite exclusion on the high-dyadic grid. Neither establishes that arithmetic transport actually imposes the model.

## 1. Fixed-place lower bound

Let L+R=H be primitive and positive, L≤R. For any **fixed finite set** S of primes let B be LRH with the factors in S removed to full depth. For every ε>0 there are only finitely many such triples with B≤H^(1−ε).

Apply the classical [p-adic Subspace Theorem, Theorem 9.2, page 2](https://pub.math.leidenuniv.nl/~evertsejh/dio17-9.pdf) to (L,R) with the three forms X,Y,X+Y. At infinity choose X,Y. At each p in S choose two forms including the unique one whose value is divisible by p if it exists. Every pair is independent with determinant ±1. There are finitely many choices of these systems. The product in the theorem is exactly

    LR × product over p in S of |LRH|_p = B/H.

If B≤H^(1−ε), this is at most H^(−ε) ≤ max(L,R)^(−ε). Each exceptional proper rational subspace in dimension two contains at most one primitive positive pair. Taking a finite union gives the assertion. This is ineffective in the height cutoff. Letting S depend on the triple would invalidate this proof.

With S={2,3}, write r=rad(B). Both costs from Phase 2, log(Br) and log(B²/r), are at least log B. Their ratio to log H therefore has lower limit at least one on every unbounded sequence of primitive triples. Equivalently each cost is at least (1−ε)log H−C_ε. No common sublinear estimate for either prescription is possible. This is a lower bound on the price of restrictions, not a lower bound on real Hodge size.

## 2. Complete finite search far beyond direct enumeration

The inputs are exactly the interior AHE14 grid and the three extra simultaneous congruences in the phase 2 report. Gap n* means n stripped of powers of 2 and 3. Set B=L* R* H*. A survivor must have B<H by the derivative criterion already proved.

If H is prime to 6, this is impossible. If R is prime to 6, then R²>H because R≥H/2 and H≥16. The R congruence forces 2u=H+L since |2u−H−L|<2H and R²≥2H. But d(H)>1 divides both H and u, contradicting gcd(L,H)=1. Consequently R and H must each contain one of 2 and 3, in opposite order. L is prime to 6. If L²≥2H the L congruence forces 2u=L, also impossible since L is odd.

Write R=αb, H=βc, where α,β are in either order 2^a and 3^e with a≥4 and e≥1, and bc is prime to 6. Then B=Lbc, so B<H is exactly Lb<β. Hence the reduced fraction c/b approximates α/β with

    0 < b |αb−βc| < β.

The following proof explains why the algorithm needs only a bounded number of tests per Euclidean division.

### Approximation lemma

Let ξ=α/β and p/q be a positive reduced rational satisfying 0<q|qξ−p|<1. Then q<β. Use the ordinary Euclidean continued fraction and take the last convergent P/Q with Q≤q. Its successor has denominator Q'>q. Write P₀/Q₀ for the previous convergent, using 1/0 before the first. Put t equal to the complete quotient for the next step and a=floor(t), so Q'=aQ+Q₀. The determinant of successive convergents is ±1 by the recurrence. In particular

    ξ=(tP+P₀)/(tQ+Q₀),    |Qξ−P|=1/(tQ+Q₀) ≤ 1/Q'.

Write (p,q)=m(P,Q)+l(P₀,Q₀) in this unimodular basis. The integer |l|=|Qp−Pq| is below Q/q+q/Q'≤2. If l=0 we have the convergent itself. If l=−1 then mQ−Q₀≥Q, and |qξ−p|=(m+t)/(tQ+Q₀)≥1/Q, impossible. For l=1 the case m=0 is a previous convergent, otherwise 1≤m<a. Writing ρ=Q₀/Q,

    1 > (m+ρ)(t−m)/(t+ρ) ≥ m(a−m)/(a+2).

If both m and a−m were at least 3, then m(a−m)≥3(a−3)≥a+2. Thus one need only test m in {1,2,a−2,a−1} and the convergents. Equality or duplicate denominator cases pose no problem since the previous convergent was already tested.

### Exact last step

For each retained L,R,H the midpoint congruences fix u modulo L², b², c² respectively by division by 2. The effective moduli at 2 and 3 give two further coprime conditions. If the even member is H impose u≡0, otherwise u≡H, modulo 4 at a=4 or 8 at a>4. Similarly impose u≡0 or H modulo 3 according to which member is divisible by 3. The odd primes ≥5 already satisfy all reduced conditions by the midpoint congruences. The Chinese remainder theorem gives a single progression. There is an interior point precisely if its least strictly positive element is less than H.

[Exact implementation](residual.py) · Run record. The small independent brute-force comparison enumerates the oriented residual set through 1,024. The approximation test also compares to direct rational enumeration for all coprime numerators 1–89 and denominators 2–74. An initial test-set mismatch included same-side factors of 2 and 3 in the brute-force reference. Those triples have R prime to 6 and are excluded by the argument above. The test now checks the same orientation domain explicitly.

| log₂ height cap | Power pairs | Residual triples after orientation | After small-L filter | Surviving triples |
|---:|---:|---:|---:|---:|
| 22 | 247 | 265 | 192 | 0 |
| 64 | 2,440 | 5,149 | 3,819 | 0 |
| 128 | 10,000 | 35,935 | 26,832 | 0 |
| 256 | 40,733 | 269,082 | 201,126 | 0 |

These are candidate counts at each cap, not counts of every primitive triple. The reductions cover the entire specified domain. This search supplies no asymptotic exclusion for B<H and no assertion about real sizes of excluded lifts under the original reduced conditions.

## Next questions

The remaining asymptotic range is H^(1−o(1))≤B<H. A uniform improvement would have to use the simultaneous residue restrictions, not just the fixed-place estimate. On the geometric side, seek a transport law that retains genuine variation but avoids a common unscaled integral section. Before attempting a lower bound, identify its induced lattice and prove the finite and real terms use the same object.

[Internal review](review.md) reproduced all four counts, checked the continued fraction argument, and tested the full small-height model through 2,048. This is not an external expert review or a Lean verification.
