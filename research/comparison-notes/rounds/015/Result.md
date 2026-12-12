# Round 15. Exact integral cost of mixing the total Cartier components

## The pointwise theorem

Use [the first-jet model of Round 14](../014/Result.md), with [AKS38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md) and [AHE29](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md). Work over the root DVR O with uniformizer r, r^M=p, M=p^n, odd p and n≥1. Assume b=r^v, 0<v≤Mn. Scale the prescribed derivative by p^h for h≥0 and write

    λ=p^h c/M,   ν=b p^h c/M²,   t=v_p(ν)=h+g+v/M−2n,   g=v_p(c).

We assume c nonzero and t≥0 so that the derivation is integral. The section is linear over the base, preserves 1 and may vary freely to first order. Its derivative defect is the commutator evaluated at the point. Measure its image by length over O. The following minimum holds both for the full total ring T and for its quotient T₁ by f², f=V^M−a.

* If t≥min(h,v), the minimum is zero.
* Otherwise the minimum is exactly

      (M/p) · M(v−t).

In the second case an attaining image is a direct sum of M/p copies of O/(r^(M(v−t))). Every section has at least that many full-length cyclic factors in its defect image. Thus the reduction of rank by mixing different W powers survives the entire integral thickness. This is a statement about the additive section, not a multiplicative splitting.

## Lower bound and normalization

The zero case follows from the monomial or moving section in Round 14. Suppose t<min(h,v). Use kernel coordinates fE with E the Laurent exceptional ring modulo p^v. All defect terms are divisible by ν. Divide them in the coefficient modules, retaining exactly O'=O/(r^(M(v−t))). This is the coordinate identification of νE with E reduced to that precision. It does not invert a nonunit in T. Likewise for the strict kernel S/(p^v) after passing to T₁. Reduction modulo r now has rank at least M/p by the [Round 14 rank proof](../014/Rank.md). A unit minor in T₁ forces at least M/p independent full-length columns, and hence the same lower bound in T. The upper bound will use a correction over the full E.

## Integral block equation

Write σ for the monomial lift. In the W^j summand of S write A_j for the normalized variable derivative on the rectangular basis over O', with the W symbol removed. On a monomial V^i it acts by

    A_j(V^i)=i(M/b)V^i−j V^(i+1)/(1−bV)   reduced using V^M=a.

For the target W^d in the exceptional coordinate write B_d for the operator on Laurent polynomials

    B_d=(M/b)V∂_V−d V/(1−bV)+M²/b.

The scalar M²/b is the normalized derivative of f. In particular these are O'-linear operators on *coefficient vectors at the point*. Choose the first derivatives of the correction coefficients to be zero. A change by fX from j to d adds exactly B_d X−X A_j to the normalized defect. Lift the finitely many Laurent coefficients arbitrarily to constants on the first jet. This freedom is why the argument does not automatically give a section on a disk.

By the geometric series identity of Round 14, the initial normalized defect has diagonal blocks y_d e_d and off-diagonal blocks zero, with

    y_d=(1−bV)^(−1),     e_j(V^i)=−j b^(M−1−i)/(1−b^M a).

All denominators are units, and (1−bV)^(−1) is a finite series modulo p^v. The symbol y_d selects output component d, not a derivative of the input coefficient.

## Packing by polynomial projectors

Partition the nonzero indices j=1,...,M−1 by floor(j/p). There are M/p groups. Each contains at most one representative of each residue modulo p. Leave degree zero untouched. Within one group, the characteristic polynomials χ_j of A_j are pairwise comaximal in O'[X]. Indeed modulo r put ℓ equal to the residue of M/b, either zero or one. The Round 14 calculation, including j divisible by p, gives

    (A_j^p−ℓ^(p−1)A_j)^(M/p)=−j ā I.

For j divisible by p the operator is diagonal with entries ℓi and the left side is zero. Distinct residues cannot have any common eigenvalue over the algebraic closure. Thus the reduced characteristic polynomials are coprime. Lifting a Bezout relation gives 1 plus a polynomial with nilpotent coefficients, a unit over O'.

For each output d in the group choose a polynomial P_d equal to one modulo χ_d and zero modulo all other χ_j in that group. By Cayley–Hamilton, P_d(A_j)=[j=d]I. Put Y_{dj}=y_d e_j. The desired new defect on this block is

    P_d(B_d)Y_{dj}.

Its difference from the initial block equals P_d(B_d)Y_{dj}−Y_{dj}P_d(A_j). If P_d(X)=Σ c_k X^k, this is B_d X_{dj}−X_{dj} A_j for the explicit correction

    X_{dj}=Σ_{k≥1} c_k Σ_{i=0}^{k−1} B_d^(k−1−i) Y_{dj} A_j^i.

The identity follows by telescoping. No projection property of P_d(B_d) is required. In particular the argument needs neither finite rank nor invertibility of B_d. The corrected defect of the whole group is the single column (P_d(B_d)y_d)_d times the single row (e_j)_j. Hence its image is cyclic. All other blocks remain zero. With M/p groups the asserted bound follows, and the unit minor from the lower bound gives equality and the prescribed elementary divisors. All corrections avoid the degree-zero input, so the lift preserves 1.

## Disk comparison at the original endpoints

[The disk proof](Disk.md) attains the minimum at every order by one section in the strict range. [The power endpoint](Boundary.md) has a different rule. For p=5 and the lowest integral tangent scaling in each column, the minimum image lengths over the root DVR are as follows for jet order k≥1.

| M | Root | Power endpoint | Other endpoint |
|---|---:|---:|---:|
| 5 | 4k | 0 for k<5, then 25k | 8k |
| 25 | 120k | 600k | 240k |

These are lengths of coherent commutator images. Conversion to a normalized log index uses the root ramification factor. There is no deduction that this length is a required degree loss on the higher supported object.

## Reproduction

[check.py](check.py) runs under Python with NumPy. The [output source](check.py) covers 760 integral selector matrices using two sample units a=1,2 and the actual tangent table parameters. It computes over O/(r^q) by reducing r^M=5 with separate coefficient moduli. It implements the [selector](review.md) whose iteration doubles the precision. It checks the projector identities on the strict inputs, independently of the proof of existence of the section. [Disk audit](disk-review.md) and [boundary audit](boundary-review.md) address the moving coefficient cases.

[CartierPacking.lean](../../formal/CartierPacking.lean) proves the linear telescope by induction and three scalar steps in the disk and jet arguments. The full choice of polynomials, curvature identities, and integral module calculations are not formalized by this file.
