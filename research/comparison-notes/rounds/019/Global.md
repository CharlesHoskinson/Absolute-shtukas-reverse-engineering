# Extending the AP181 comparison around the exceptional divisor

**Result.** On the two full blowup charts with the original second unit root, the map of the two specified log structures does not extend over the node. The **relative cotangent-complex map** nevertheless has an explicit extension when v≤N=Mn, including all six AT-1 row-one cases at 5. For this extension the least r-exponent annihilating the exterior comparison cone globally in the derived category of sheaves is

    min(qD, D+2N),      D=Mv,   q≥1.

The affine answer was min(qD,D+2N−v) in this range. The increase is a gluing obstruction. When v>N even the degree-zero cotangent map cannot extend. Here global means on the indicated modification over the root base, before taking derived global sections. No assertion of an extension to a comparison of log sites or supported gauges is intended.

## Charts and failure of the log arrow

Use [AP177 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md) on the raw affine open where 1−Z is invertible, p-completed, with the actual equation W^M=1−Z of [AP181 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/114-total-cartier-log-support-correction.md). Let B be the p-flat complete root base with r^M=p, M=p^n, b=r^v and a a unit. Use both charts

    U: Z=bV,                  U′: Zs=b,                  s=1/V on the overlap.
    f=V^M−a,                  g=1−a s^M,                g=s^M f.
    F=Z^M−b^M a=b^M f=Z^M g.

Include V=0 on U. All presentations used on the AP181 Laurent chart extend there by the same regular equations, with f a unit at V=0. The base has log generator r. Compare the single total Cartier log structure for F to the single strict Cartier log structure given by f,g, both with this base log. Do not add the exceptional divisor as an independent log generator.

On U the total generator maps to the strict one plus Mv copies of the base generator. At the point Z=s=r=0 the strict generator g is a unit. A putative image of F would have structure function a unit times r^i. For i=0 this is impossible at the node. For i>0 reduce modulo r and restrict to the branch s=0. Then F=Z^M is nonzero, whereas r^i is zero. This also works after faithfully flat localization at the node. Hence there is no such log morphism over the identity.

There is a stronger obstruction when v>N. On the overlap the relative image of dlog F must be dlog f=dlog g−M ds/s. Near s=0 the strict structure is ordinary relative to the logged base. Put w=W^(M−1)dW. The ordinary relations eliminate dZ=−M w and leave Z ds−sM w=0. Restrict to Z=b=0 and project onto ds. This is well defined since the remaining relation there only involves w. The coefficient of dlog g is regular at s=0, but −M/s has a nonzero pole over B/(b) when v>N. The free W basis (or evaluation W=1 on this branch) preserves the obstruction. Thus no extension on H⁰ can give the specified overlap map in that case.

## A global linear comparison for v≤N

Put L=2N−v. Use the ordinary root relation to eliminate dZ on U′. Write

    e=dV+(M/b)w,                e′=ds−(M/b)s² w,
    l=dlog f on U,              l=dlog g−r^L s w on U′.

The fractions M/b and M²/Z=(M²/b)s are integral in their indicated uses. Use l as a common free basis symbol for the strict model, and dlog F as its counterpart in the total model. On U the ordinary relation is b e. Subtracting (M/b)V^(M−1) times this relation from the strict log relation gives the following normalized first columns in the common (w,l) plane:

    U:   x=−r^L V^(M−1) w−f l,
    U′:  x′=−r^L s w−g l.

Indeed the second relation on U′ is Z e′. In dg−g dlog g substitute ds=e′+(M/b)s² w and subtract the e′ component using the multiple −a(M/Z)s^(M−1) of the second relation. The resulting coefficient of w is −r^L(a s^(M+1)+gs)=−r^L s. For the total column use dF−F dlog F. Its normalized value is b^M x on U and Z^M x′ on U′ with the total basis symbol. The form comparison in these frames is the identity. The first relation comparison is b^M or Z^M respectively, and the second relation comparison is the identity.

Here are details of descent of these models. On the overlap e′=−s² e and Z e′=−s b e. The normalized strict relation transforms by x′=s^M x, while the normalized total column is unchanged. Thus one can glue the two complexes by these diagonal transitions and the common w,l frames. For the strict model the usual transition of log differentials differs from this choice by

    dlog g−r^L s w−dlog f = (M/s)e′ = (M/b) Z e′.

The discrepancy is a boundary with an integral coefficient. On the two-term complexes a homotopy sending that form to (M/b) times the second relation generator (with the sign of the transition difference) gives the correction. It agrees on relation generators as well, because the target differential on the overlap is injective by regularity of b and f. The e′ transition is obtained by differentiating s=1/V and eliminating dZ, with no extra term. The total symbol comes from the same F. Thus these are models of the actual relative complexes, with a homotopy replacing the strict transition on the two-open cover. Equivalently, each complex resolves its degree-zero module by the regular columns, and the stated transitions induce the ordinary transitions on that module. The comparison on U is AP181 and away from the exceptional locus it is the ordinary total-to-strict identification in these coordinates.

## Global upper bounds

The two normalized relation lines split the complexes globally into a first block with forms w,l and a second block with form e or e′. Use the divided-power exterior basis from AP181 §4. The termwise quotient represents the cone since the comparison is injective termwise. A term of first relation index j>0 has modulus b^(Mj) on U and Z^(Mj) on U′. Each is killed by r^(qD), using b=Zs. All terms with j=0 cancel.

For the second bound, take the global functional u on the forms with

    u(w)=−Z/a,         u(l)=r^(L+v)/a,        u(e)=u(e′)=0.

Then u(x)=r^(L+v) on U and u(x′)=s^M r^(L+v) on U′. Contract by u, raise the first divided-power index by one without a numerical multiplier, and multiply by b^M or Z^M in the respective charts. This glues since the raised strict generator on U′ transforms by s^M and Z^M s^M=b^M. It respects the quotient moduli. As in [Round 18](../018/Result.md), the second differential anticommutes with this homotopy and the first gives b^M u(x)=Z^M u(x′)=r^(D+2N). At j=1 the missing first lowering causes no contribution since this scalar vanishes modulo the first modulus. This proves the upper bound on all blocks.

## Sharpness by comparing local nullhomotopies

Project to the block of first weight q, with no second relation or second form. Use form degrees h before shifting by −q and the **free** cone convention

    Cone^h = Strict^h ⊕ Total^(h+1),       d(y,z)=(d_str y+F_q z,−d_tot z),

where F_q denotes the exterior comparison. In particular Cone^(−1)=Total^0 has the global frame from the qth divided power of the total equation. The two coordinates of Total¹ also have global frames, from the total generator and w,l. On U the comparison on form degree h is r^((q−h)D), and the total differential wedges by r^D x. These assertions also hold with the early truncation at q=1.

Suppose multiplication by r^A is zero globally. On each affine chart take a homotopy to zero. They may be chosen so their difference on the overlap is a Hom differential of degree −2 data. Indeed the bounded locally free cone computes its internal derived Hom by the ordinary Hom complex. The two-affine Čech resolution of that complex computes global derived Hom, so this is exactly the double-complex equation for a global boundary. The same argument on the p-completed affine charts uses finite free terms and surjective reductions of sections on the affines and their affine intersection.

Write the local degree-zero-to-minus-one homotopy row on U as (P,Q_w,Q_l) acting on Strict⁰ and Total¹. The lowest homotopy equation is

    r^A = r^(qD) P − r^D (Q_w x_w + Q_l x_l).                     (1)

In particular A≥D. The case q=1 is settled. For q≥2 the two Q_w entries on the charts agree modulo b on the overlap. To see this, the only contribution of a degree −2 coboundary to that row on Total¹ factors through its outgoing cone differential, since Cone^(−2)=0. On U this differential has entries from r^((q−1)D) and r^D x, all divisible by b. There are no denominators on the overlap. This argument does not require strict equality of the local homotopies.

Consequently Q_w modulo b restricts to a global function on Z=b=0, the full exceptional projective line over (B/b)[W]/(W^M−1). On U its restriction must be independent of V. Explicitly the polynomial in V agrees on the Laurent overlap with a polynomial in s=V^(−1), forcing just the constant coefficient even over this nonreduced base. Retaining V=0 is essential.

Reduce (1) modulo f, then divide by r^D using the free strict rectangle on U. This gives

    r^(A−D) ≡ r^L V^(M−1) Q_w   modulo r^((q−1)D) in A_U/(f).

If (q−1)D≤L this already forces A≥qD. Otherwise it first gives A≥D+L. Put m=min(v,(q−1)D−L)>0. Dividing by r^L and using V^M=a forces

    Q_w ≡ r^(A−D−L) V/a    modulo (f,r^m).

The left side is independent of V modulo r^m, whereas the right side is purely of V-degree one in the free V,W rectangle. Thus A−D−L≥m. This proves the matching lower bound min(qD,D+L+v). The argument tests a derived nullhomotopy, not merely annihilation on ordinary cohomology sheaves.

For example at M=5, v=2, q=2 the local r-exponent is 18 and the global one is 20. At M=5, v=5, q=2 they are 30 and 35. In p-exponents take ceilings after division by M. The proof concerns this explicit extension around the exceptional curve. It does not supply the missing log morphism or a map on simultaneous marked cups.
