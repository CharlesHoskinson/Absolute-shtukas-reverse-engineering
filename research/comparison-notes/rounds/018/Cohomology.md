# Exact cohomology annihilators for the AP181 exterior cone

Use [AP181 §§1, 2, 4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/114-total-cartier-log-support-correction.md) on its p-completed ambient Laurent chart A over the root base B. Let C_q be the cofiber of the comparison of derived exterior powers of index q. Write

    M=p^n,  r^M=p,  b=r^v,  f=V^M−a,
    e=Mv,  N=Mn,  l=min(v,N),  H=2N−l.

Thus b^M=p^v=r^e and M=r^N as scalars. The letter H here denotes a root valuation. We use the rectangular monic chart where A/(f) is finite free of positive rank over B. In particular r is regular on A and A/(f), and f is regular modulo every positive power of r. The latter also follows by induction from monicity modulo r.

## Result

The zeroth exterior comparison is the identity. For q≥1 the following are the exact A-annihilator ideals of the individual cohomology modules. Rows outside the indicated ranges give zero modules.

| Cohomological degree | Range | Annihilator |
|---|---|---|
| −q | q≥1 | (r^e) |
| −q+1 | q≥2 | (r^a, r^e f), where a=min(e(q−1),e+H) |
| −q+2 | q≥3 | (r^c, r^l f), where c=min(e(q−2),H) |
| −q+3 | q≥4 | (r^l,f) |

Consequently the entire cohomology has annihilator (r^e) for q=1 and **(r^a, r^e f)** for q≥2. The corresponding exact base ideal is (r^e) for q=1 and (r^a) for q≥2. In particular the smallest integer power exponent h such that p^h kills all cohomology is v for q=1 and

    h = ceil(a/M) = min((q−1)v, v + ceil(2n−min(v/M,n)))

for q≥2. The growth stops once e(q−2)≥H. These are bounds on cohomology, with no assertion about a nullhomotopy of multiplication on the entire cone.

## Triangular change of basis

Call the differential columns of the strict complex x and y. In the dV,dW,dlog basis they are

    x=(r^N u,0,−f),    y=(r^v,r^N w,0),

where u=V^(M−1) and w=W^(M−1) are units. The total columns are r^e x and y. We can choose a common forms basis and triangular relation changes so the strict columns become

    x=(r^H,f,0),    y=(0,0,r^l).

Indeed if v≤N take the third basis vector dV+r^(N−v)w dW. Subtract r^(N−v)u times the second relation from the first strict relation. The residual ordinary form is −r^(2N−v)uw dW. Absorb the unit and the log sign into the other two basis vectors. If v>N take the third basis vector r^(v−N)dV+w dW and use u dV and −dlog as the others. No relation subtraction is needed in this case.

When the strict relation subtraction uses a coefficient α, do the corresponding total subtraction with coefficient r^e α. The comparison therefore remains diag(r^e,1) on relations and the identity on forms. This compatibility is needed to split the cone, rather than just the strict differential. The value 2N−v in the first case retains the second-root cross term.

## Splitting the quotient complex

Use the degreewise quotient of the free complexes in AP181 §4 and index degrees by h=cohomological degree+q. The divided-power differential lowers the relevant divided-power index by one with coefficient one. Group the terms by total weight i belonging to the first relation and its two associated forms, counting each form once. Any term with first relation index zero has already cancelled. For m>0 put R_m=A/(r^(em)), and put R_m=0 for m≤0. Define U_i in h-degrees 0,1,2 by

    R_i  →  R_(i−1)^2  →  R_(i−2),
      z  ↦  (r^H z, f z),      (u₁,u₂) ↦ r^H u₂ − f u₁.

Maps include reduction to the displayed precision. For i=q the summand is U_q. For 1≤i<q the other relation has positive total weight q−i and a single associated form. Its divided-power complex is exactly K=[A → A] with differential r^l in h-degrees 0 and 1, independent of q−i. Thus up to the usual tensor signs the remaining summands are U_i ⊗ K. The summand i=0 cancels entirely. This splitting is over A and does not require deriving a residue-field reduction.

Multiplication by r^l is homotopic to zero on K and on every paired summand. For later use the two-column complex gives

    0 → H^(h−1)(U_i)/r^l → H^h(U_i ⊗ K) → H^h(U_i)[r^l] → 0.

All superscripts in this display refer to the h-index. The homotopy is important since the short exact sequence alone need not bound the exponent by r^l.

## The unpaired summand

The bottom kernel of U_i is r^(e(i−1))R_i ≅ A/(r^e) by regularity of f modulo r powers. The top cokernel for i≥3 is A/(f,r^min(H,e(i−2))). It remains to compute the middle cohomology for i≥2.

Set m=i−1, T=em, D=e(m−1), and b₀=max(0,D−H). Work in (A/r^T)². Cycles obey r^H u₂−f u₁=0 modulo r^D. Boundaries are all multiples of (r^H,f), since the preceding reduction is surjective. The following generate the cycle module modulo boundaries:

    r^D (A/r^T)²,      z=(0,r^b₀).

For H≥D, regularity of f forces u₁ divisible by r^D, with u₂ arbitrary. For H<D it first forces u₁ divisible by r^H. Subtracting a boundary to set u₁=0 leaves u₂ divisible by r^(D−H). This also covers the vacuous cycle condition D=0 by the first case.

Write a_i=T−b₀=min(T,e+H). The first generators are killed by r^e and z by r^a_i. Moreover r^e f kills z since the multiple r^(e+b₀)(r^H,f) has first component zero modulo r^T. This proves the upper ideal (r^a_i,r^e f).

For sharpness apply the determinant map (u₁,u₂) ↦ r^H u₂−f u₁ modulo r^T to the class of (r^D,0). This detects −r^D f, whose annihilator is (r^e). A second test maps the second coordinate modulo (f,r^T), well-defined on cohomology. It sends z to r^b₀ with annihilator (f,r^a_i) since r is regular modulo f. Intersecting the two necessary ideals yields exactly (r^a_i,r^e f), using regularity of f modulo r^e. In particular the second test witnesses the full claimed base exponent on a single class.

## Assembling the degrees and contracting to the base

Paired summands cannot enlarge the exponent in the first two rows since l≤e. For h=2 and q≥3 the paired summand with i=2 contains H¹(U₂)/r^l. Its annihilator is exactly (r^l). Indeed the determinant map on H¹(U₂) followed by reduction modulo r^l sends the class of (1,0) to −f, regular modulo r^l. Intersecting (r^l) with the unpaired top ideal (f,r^c) gives (r^c,r^l f) since c≥l. In h=3 the paired contributions are H²(U_i)/r^l, equal to A/(f,r^l) for i≥3 and zero otherwise. These calculations prove the table. The second-row ideal is contained in the other present ideals, so it already annihilates all cohomology when q≥2.

Contracting (f,r^a) to the base gives precisely (r^a) by faithful freeness of A/(f) over B. This supplies the sharp base lower bound without treating A as a DVR or assuming a choice of a root in B. The same argument applies on the stated monic flat atlas. A localization removing the strict support can lose this lower bound.

## Exterior degree two and endpoint examples

For q=2 the cohomology is particularly explicit:

    H^(−2) = A/(r^e) ⊕ A/(r^l),
    H^(−1) = coker[A/(r^e) → (A/(r^e))²,  1 ↦ (r^H,f)] ⊕ A/(r^l).

The direct summands come from U₂ and U₁ ⊗ K. No other degree survives. Both annihilators are exactly (p^v), despite the term A/(p^(2v)) at the bottom. This computation is compatible with the larger range of degrees after derived base change at the closed point in AP181.

For p=5, M=5 and contacts v=1,5,2, the smallest p-exponents for q=2 are respectively 1,5,2. For q=3 they are 2,6,4, and for q≥4 they are 3,6,4. The distinction between r-exponents and integral p-exponents matters. For instance v=1 gives e=5 and H=9, so the eventual exact base ideal is (r^14), with smallest annihilating p-power p³.
