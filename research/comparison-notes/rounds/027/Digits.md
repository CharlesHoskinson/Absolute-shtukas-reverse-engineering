# The mod-eight identity with the two odd free rows

Use the AT-1 curve, pure dual L, primal T and set S of [CB93](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/79-exact-stable-rank-and-coupled-tail.md). Let U_n consist of global dual classes modulo 2^n whose localization at every place of S admits an integral lift at that precision. Write M for their three dyadic pairings in the order η,H′,Z′ of [CB76](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/55-actual-marked-evaluation-at-two.md), and R_v for the odd free coordinate of [Projection](Projection.md). These are independent of the choices of local lifts since finite reduction has kernel 2^n times integral H¹. Integral torsion pairs to zero. Then

    n=1,2       M=0,   R₃=R₇=0                  modulo 2^n,
    n=3         M=(R₃,R₃,R₇)=4(u,u,v)          modulo 8.

For a residual odd pair e₁χ_a+e₃χ_b the bits are u=ord₇(a)+ord₁₇(a) and v=ord₂(ab)+ord₃(ab) modulo two. Both bits are independent on U₃. The argument requires no global integral lift of the given octic class.

## Synchronizing only the residual

Put B_f=ker[H²(G_S,L)→⊕ H²(ℚ_v,L)]. By CB93 and compact/discrete duality its group type is C₁₆⊕C₈⊕C₂². The coefficient sequence gives U_n as the inverse image of B_f[2^n] under the global connecting map. Its mod-two image has dimension

    7 + dim over 𝔽₂ of 2^(n−1) B_f[2^n].

Indeed the residual connecting map on this image has exactly the displayed image by naturality, and its kernel is the residual integral image of dimension seven. This gives dimensions 11,9,9 for n=1,2,3. [AP137](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/79-synchronized-integral-local-reductions.md) supplies a single global modulus-32 lift for each residual of I₅, locally integral through modulus eight. Since I₅ has dimension nine it exhausts the residual images at levels two and three. This is equality of residual spaces only.

At n=1 use the eleven global classes in [Residual](Residual.md). At odd places and infinity they have torsion lifts. Their dyadic reductions lie in the odd plane, which lifts integrally by [CB74](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/53-marked-dyadic-quotient-and-c25.md). Hence these eleven independent classes exhaust U₁ by the dimension just proved. The three mod-two primal marks are supported on pure fourth powers, annihilated by the odd plane. All odd free coordinates vanish because the local lifts are torsion.

For n=2,3 subtract from the given class a synchronized representative of the same residual. The difference comes by coefficient inclusion from some class at level n−1. That predecessor is in U_(n−1) since the integral connecting map on coefficient inclusion is unchanged at every place. The evaluations of the difference are twice those of the predecessor. Thus it suffices inductively to calculate on the synchronized representatives, without assuming equality of full local or global reduction images.

## Calculation on the synchronized representatives

Choose the Frobenius fixing compatible half-nome roots at each odd place. The coordinate is evaluation of the dual Frobenius value on the fourth power of the top vector. Its fourth power agrees modulo eight with x⁴ at 3 and y⁴ at 7 in the CB80 frame. This follows from the toric-first swap at 3 and identity at 7 and invariance of fourth powers under changing a lift by twice a vector. For the four norm generators [CB80](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/64-canonical-digits-and-supported-relations.md) gives the pure characters after dividing by four. Here are the two relevant characters and the resulting bits.

| residual (a,b) | x⁴ | y⁴ | R₃/4 | R₇/4 | M/4 |
|---|---|---|---|---|---|
| (1,−1190) | 1 | 10 | 0 | 1 | 001 |
| (−34,1) | 15 | 10 | 1 | 1 | 111 |
| (1,−714) | 1 | 1 | 0 | 0 | 000 |
| (−510,1) | 15 | 1 | 1 | 0 | 110 |

For the ramified character 15 at 3, divide by the half-nome, whose leading term is 96/3440. The residue of 15·3440/96 is 2 modulo 3 and hence nonsquare. At 7 the unramified character 10 has residue 3, also nonsquare. The marked column uses the CB80 formula above, independently of the odd Frobenius computation. On the five torsion residuals take actual integral torsion representatives, giving zero throughout. These nine rows span I₅. The synchronized evaluations are all divisible by four, proving the mod-four step, and the table proves the mod-eight step. A exact check verified the two residue tests and both valuation bits on the four norm rows.

Consequently for n≤3 a dyadic primal combination rη+sH′+tZ′ has its evaluation on U_n canceled by the two odd free coordinates with coefficients −(r+s) at 3 and −t at 7. This describes a finite pairing identity for locally integral global dual classes. It does not alone construct an integral primal class or impose the same identity on unrestricted finite dual classes.
