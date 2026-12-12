# Round 8. Removing both square exceptions and testing a whole Hodge progression

**Result.** The two square exceptions in the conductor-sensitive part of [Brox AHE25](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/13-growing-shadow-and-compact-cm-separation.md) cannot occur on its grid. We give a stronger modulus, an enlarged region for the full-size bound and a rational interval test using the full residue class. The last test needs no evaluation of an elliptic integral at the input triple. This is a restricted real lower bound. The missing uniform estimate has not been proved.

## 1. Arithmetic input and elimination of the exceptions

Use the [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) grid. Let L+R=H be primitive and positive, with the even member divisible by 16, and t=L/H in I=[1/8,1/4]. Let d_G be the effective moduli, M=d_L d_H d_R, and let u be any integer satisfying d_L d_H | u and d_R d_H | H−u. These conditions define one class modulo M. Put

    K = L²−6LH+H²,     J = 4u−H−L,     A = max(8 d_L d_H, 2 d_R).

We use K here for the quadratic form, not the elliptic integral. The two identities

    J²−K = 8(2u²−u(H+L)+LH) = 8(H²−(H−u)(2u+H−L)),
    J²+K = 2(R²+4u(2u−H−L))

give 8 d_L d_H | J²−K and 2 d_R | J²+K. In the second formula, 2u−H−L=2(u−H)+R. In fact the moduli can use gcd(L,u) gcd(H,u) and gcd(R,H−u) in place of d_L d_H and d_R for a specified lift. These are the factors of the intersection gcd in [AHE20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/10-disjoint-pole-and-secondary-intersection.md).

If J²=K then d_R divides H². If J²=−K then d_H divides R². Both are impossible because gcd(H,R)=1 and d_R,d_H>1. This proof also works outside I whenever R,H>1 and the same grid holds. No parity cases are needed. Thus J²≥A−|K| without a square exception. Also J cannot vanish since d_H would divide L.

## 2. A real estimate using only one fixed anchor

Write g=1−E(t)/K_ell(t), w=π/(4 K_ell(t) K_ell(1−t)), f=g+w as in AHE14. The physical size of a lift is S(u)=|f−u/H|/w, with 1/w≥π. We take from AHE25 the exact CM identity at t₀=3−2√2,

    4f(t₀)=1+t₀.

Let t₁=3+2√2. For t≠t₀ define c(t)=(4(f(t)−f(t₀))/(t−t₀)−1)/(t₁−t). Since K=H²(t−t₀)(t−t₁),

    S(u) ≥ π |HJ+c(t) K|/(4H²).                            (8.1)

On I one has 1/4 ≤ c(t) ≤ 1/2. Here are details to make the constants reproducible. Put q=f−t, D=t(1−t). AHE14 gives 0<q<1/2−t,

    f'=1/2+(q²+w²)/(2D),      w'=q w/D.

The two arithmetic-geometric means with initial pairs (1,√t) and (1,√(1−t)) have product πw. Initial geometric and arithmetic means give D^(1/4)/π ≤ w ≤ (1+√2+1/2)/(4π) < 1/4. Using D≥7/64 and q≤3/8 first gives f'<3/2, so |q'|≤1/2. Since q(t₀)<0.122 and |t−t₀|<0.079, this improves q to less than 1/6. Hence f'<1 and 4f'−1<11/4. On the other hand 4f'−1≥1+2/(π²√D)>1.46 because D≤3/16 and π²<10. Divide the secant bound by 5.5<t₁−t<5.71. This proves the interval.

**Enlarged uniform subfamily.** If |K|≤A/4 then |J|≥√(3A/4) and A≤2H². Therefore

    |HJ+cK| ≥ H√A (√3/2−√2/8) ≥ H√A/2,
    min_u S(u) ≥ π√A/(8H) ≥ π M^(1/4)/(4H).                (8.2)

The last inequality uses A≥4√M. The condition is at least eight times as wide in |K| as the earlier max(d_L d_H,d_R)/16 test with the moduli held fixed. When M≥H^β this gives the exponent δ=2−β/2 in log S≥−δ h_F−O(1), since h_F=(log H)/2+O(1) on I. We do not assert this polynomial conductor hypothesis in general. The stronger individual gcd version follows in exactly the same way, since the enlarged A is still at most 2H². In particular, writing u/H=P/Q in lowest terms, that version uses A≥8d_L H/Q. Under its proximity condition and Q≤H^θ for θ<1 it gives S(u)≥(π/√8) H^(-(1+θ)/2), an individual saving with δ=1+θ. Applying a lift-dependent estimate to the minimum requires it for the minimizing lift.

## 3. A rational test with no proximity cutoff

Take any u₀ in the class and J₀=4u₀−H−L. For any proved bounds a≤c(t)≤b put

    B = distance of HJ₀+(a+b)K/2 to 4HM times the integers,
    W = max(0,B−(b−a)|K|/2).

Then min_u S(u) ≥ π W/(4H²). Indeed HJ ranges over HJ₀+4HM times the integers. Apply the triangle inequality in (8.1) before taking the minimum. This test uses rational arithmetic given rational a,b. Whenever W≥C H^(1+ε) with fixed C,ε>0 it gives δ=2−2ε, without a separate assumption on K or Q. A positive W alone excludes exact splitting. The lower bound on W is an arithmetic restriction. In particular the test could return zero on an infinite sequence.

A simpler sufficient condition uses m=min_u |J|. If |K|≤Hm then min S≥π m/(8H). This follows from (8.1) and c≤1/2. The hypothesis of (8.2) implies this condition by the same A≤2H² estimate.

## 4. A tighter rational interval on [0.149,0.2]

All terminating decimals in the following bounds are rational. On this smaller interval take b=0.36 and

    a = (1.796+1.5(0.1715−t))/(5.829−t)   for t<t₀,
    a = 0.28                               for t>t₀.

The sign of K distinguishes these cases. To prove the bounds, 0.17157<t₀<0.17158 gives 0.1213<q(t₀)<0.1214. Four outward-rounded AGM iterations at these two endpoints, using 3.14<π<22/7, give 0.2049<w(t₀)<0.206 and w(0.149)>0.19. The [exact calculation](band.py) uses monotonicity of each mean in its own argument. Thus f'(t₀)>0.699 using D(t₀)<0.1422. The formula

    f'' = q(f'−1)/D − (1−2t)q²/(2D²) + (2f−1)w²/(2D²)

shows f''<0 throughout I. On [0.149,t₀], q<0.133 by |q'|≤1/2, D>0.126 and w≤w(t₀), giving f'<0.75. This upper bound extends to 0.2 by concavity. Consequently c≤2/(5.828−0.2)<0.36.

For 0.149≤t≤t₀, q>0.12, D<0.143, f<0.293 and w>0.19. Substitution gives

    −f'' ≥ 0.12·0.25/0.143 + (0.656·0.12²+0.414·0.19²)/(2·0.143²) > 0.75.

Integrating from the anchor gives secant slope at least 0.699+0.375(t₀−t). This proves the first lower endpoint. To the right of t₀, q>0.1, w>0.2 and D≤0.16. Hence 4f'−1≥1.625 and t₁−t<5.66, sufficient for the second endpoint.

## 5. Evidence and limits

[Integer checks](check.py) · [output source](check.py) · [rational interval test](band.py) · [output source](band.py) · [certificates](certificates.tsv). The table gives the lower bound divided by π as an exact numerator and denominator. The lift counts are additional archive metadata. Only the shape and moduli enter the certificate.

The [existing enumeration](../../Grid.md) through H=2^22 contains 186 triples in I with interior lifts, 229 lifts in total, and 82 triples with a subunit lift. On these 186 triples the original conductor proximity condition and (8.2) alone cover none. The conservative 2|K|≤Hm test in the archived code covers 147. The sharpened |K|≤Hm criterion from the review covers 163, the interval [1/4,1/2] covers 183, and the refined interval covers all 186 including all three missed triples. For each triple the check compares the certificate multiplied by 22/7 against the archived lower endpoints. Together with AHE14 exterior exclusion this is a second positive test on this finite domain. This is a retrospective calibration on the same data. It is not independent validation of the choice of subinterval or an asymptotic theorem about coverage.

For a separate check on all 79,808 eligible triples in I through H=4096, without filtering on existence of interior lifts, 90 have |K| a square. The original proximity test covers 877 triples, the enlarged condition 28,086, and the coarse interval certifies all 79,808. Many have only exterior lifts.

[Lean](../../formal/CMSeparation.lean) checks both polynomial identities, Bezout cancellation, both square exclusions and the midpoint-radius implication. Build and axioms. The geometric inputs, analytic bounds and enumeration remain outside Lean. The [independent internal review](review.md) checked the arguments and the initial 186 certificates. The fresh sample below was added separately.

## 6. Out-of-sample check through 2^26

We fixed the two formula files before extending the search. The [new enumeration](enumerate.cpp) reproduced all 229 compact interior lifts at H≤2^22 as an exact set. For 2^22<H≤2^26 it found 723 lifts on 541 additional triples, including 235 triples with a subunit lift. The fixed rational estimate certified **534 of these 541**. It returned zero for seven triples. The independent interval evaluation found strictly positive physical minima in all seven. This failure of the sufficient test does not imply a zero size.

| New height range | Triples | Lifts | Subunit triples | Unresolved by the rational test |
|---|---:|---:|---:|---:|
| (2^22, 2^23] | 73 | 111 | 39 | 0 |
| (2^23, 2^24] | 110 | 140 | 44 | 1 |
| (2^24, 2^25] | 143 | 181 | 52 | 1 |
| (2^25, 2^26] | 215 | 291 | 100 | 5 |

In each dyadic block the sieve forms the actual moduli. Its list of left gaps contains every L with H/8≤L≤H/4, ordered by d_L. An interior j requires d_L+d_R≤D=H/d_H, so stopping at d_L≥D is safe. The CRT solution j=d_L k has k congruent to D times the inverse of d_L modulo d_R. Enumerating positive representatives with j<D is exhaustive. Heights are at most 2^26, and the products of moduli in the CRT computation use 64-bit integers. [All rows](compact.tsv) · [cross-check](holdout.py) · [exceptions and interval bounds at scale 10^50 source](holdout.py). To reproduce, compile enumerate.cpp with C++17 and optimization, direct stdout to compact.tsv and run python3 -B holdout.py in this directory. The test uses the same input Hodge formula and archived interval implementation. It is a fresh sample, not an independent geometric proof.
