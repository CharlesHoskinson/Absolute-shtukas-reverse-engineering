# Audit of the supported factorization and Hodge projection

**Verdict.** [Result.md](Result.md) proves the stated vanishing on the specified split ordinary chart, using [AP177 §§1–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md) for the oriented Cartier maps, proper base change and projective formula, and [AP176 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/109-ordinary-weighted-cup-overlap-obstruction.md) for the multiplicative Hodge comparison. The argument retains derived finite coefficients. It does not establish vanishing of a syntomic supported class or construct a lift through a different support.

## Root normalization and regular pullback

Since $T_i^M=u_i^2$, the unit $U=T_i^{(M+1)/2}/u_i$ satisfies $U^2=T_i$ and $U^M=u_i$. For odd $M$, $A^M=\epsilon u_i^\ell$ and $A^4=T_i^{2\ell}$. Hence $V=AS$ gives exactly the bottom $S^4$ in [AP171](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md). In the transition $T_{25}^5=T_5$, the ratio $U_{25}^5/U_5=T_{25}^{50}/u_i^4$ is one. There is no choice of a sign at the bottom. The scalar multiplicity belongs to a finite tensor operation over the derived coefficient ring. For example at $j=1,\ell=1$ the coefficient 32 acts on the section $[S^4]_M$ by the power 128.

The incidence equation on this open is the original blowup equation after the projective automorphism $V=AS$. Its first-chart ring is the localization of $B'[S]$ at $1-cS$. The pullback of the other equation is the monic $S^M-1$, regular also after localization. Outside the first chart that divisor has no points. In the reverse order, the incidence equation on $H$ is monic in $Z$. Thus the two Koszul factors intersect without higher Tor, and $D$ is the actual derived pullback with $Z=cS$. The opens used are legitimate because $1-c^M$ is invertible. The generator on $W$ of the strict divisor changes by a unit $A^M$ under this reparametrization. The oriented immersion is unchanged, since the Cartier section and its line are transported together. No derivative of a coordinate-dependent unit occurs in this geometric base-change assertion.

One scope detail is useful. $\mu_M$ is not smooth over $\mathbf Z_5$. Obtain its Gysin from the universal divisor $S^M-a'=0$ with invertible parameter $a'$ by setting $a'=1$. Monicity gives the required derived pullback. Its further pullbacks to $P$ and $W$ are the regular intersections just checked. Thus the use of this Gysin is within the same regular universal Cartier construction as AP177. Smoothness of the specialized divisor is unnecessary.

## Support and multiplication

Write $K_Y$ for the proper pushed unit of $Y$ on $P$ and $U_D=P-D$. The relevant equality must be checked **before** precomposition by the class of the row. For the two closed immersions, proper base change and the projection formula identify $K_W\otimes K_H$ with $K_D$. With the common Cartier twists understood, the composite out of this tensor is either the tensor of the two Gysins or the Gysin on $W$ of its pulled-back divisor followed by the incidence Gysin. Indeed first tensor the $H$ arrow by $K_W$ and use the projection formula to identify this with the pushforward of the pulled-back arrow. Then apply the $W$ arrow. This uses derived-cartesian pullback, not a rule for arbitrary intersections.

For any target $L$, restriction of $K_D$ to $U_D$ is zero. By adjunction the mapping spectrum from $K_D$ to the direct image of $L|_{U_D}$ is zero. Therefore the lift of the specified composite to the fiber of restriction is unique up to contractible choice with its underlying map fixed. This proves agreement with the supported product, including the null on the overlap of the two opens. Merely knowing that the resulting cohomology class restricts to zero would not imply this uniqueness. After precomposing by the pulled-back universal section one may enlarge support to $P_C$, then multiply by $K_M(1-Z)$ extending on $X$. This support order justifies using the product formula on the open fiber without assuming an identification with the log fiber.

## Degrees and coefficient boundary

Use pairs (cohomological degree, Tate weight), writing the Thom shift explicitly.

| class or operation | pair |
|---|---|
| $[S^4]_M^{\otimes j}$ | $(0,j)$ |
| $\tau_j$ | $(2,j+1)$ |
| incidence class $w$ | $(2,1)$ |
| $K_M(1-Z)$ | $(1,1)$ |
| product before integration | $(5,j+3)$ |
| after integration | $(3,j+2)$ |
| integral Bockstein after integration | $(4,j+2)$ |

These agree with starting on $D$ in degree one, weight $j+1$, and applying one net Cartier shift. The two Gysin factors have even degree. The displayed ordering introduces no extra sign.

On the universal projective line and its complementary open, the absolute cotangent over the integers after completion is a line. Indeed $L_{\mathbf Z_5/\mathbf Z}$ reduces to zero by flat base change to $\mathbf F_5$, hence its derived completion vanishes. Equivalently make the calculation over $\mathbf Z$ before completion. For $j\ge1$ both vertices of the supported Hodge comparison for $\tau_j$ are zero complexes because the exterior degree is $j+1\ge2$. In particular no hidden lower-degree term of the fiber or finite coefficient Tor term survives. Restriction and multiplication preserve the zero class. This step must precede singular base change. The corresponding exterior powers on the target may be nonzero.

The ordinary integral Hodge projection induces a map of the multiplication-by-$M$ triangles, also on the support fibers. Hence the integral projection of the connecting class is zero when the finite projection is zero. This argument does not need an integral lift of the finite bottom section. It avoids imposing a Leibniz rule on two arbitrary finite factors.

## Integration and limitations

For $d=j+3$, the unintegrated class is a sum of a pullback in degree 5 and weight $d$ and a hyperplane product with a pullback in degree 3 and weight $d-1$. Both terms have support pulled back from $C$ after enlargement. The syntomic projective bundle splitting is natural for the open restriction. In Hodge degree $d$ the cotangent on the product splits as the pulled-back absolute base complex plus a relative line. The two summands after pushing forward arise from $R\pi_*\mathcal O=\mathcal O$ and $R\pi_*\Omega^1_{P/X}=\mathcal O[-1]$. The latter shifts the degree by another one in addition to the difference in exterior grading. Thus the Hodge coordinates have precisely the same two shifts. On the two standard charts the relative differential quotient has the sole Laurent generator $dS/S$, the image of the hyperplane transition class up to sign. Consequently the image of a projective class detects both coordinate images. This argument applies to each open vertex and hence to their fiber. Exact finite cones and derived completion preserve the splitting.

Integration sends the hyperplane to one, while integration of the pullback term is multiplication by the integral of the unit by projection formula. Even if one retains that latter operation, it contributes zero on the Hodge image. The same argument works for the integral Bockstein first if desired. This proof never assumes general commutation of the Hodge projection with singular proper pushforward. Its conclusion is local on the stated splitting atlas and the chosen affine $X$. Enlarging back to a larger ambient space requires the corresponding open-support excision, and descending individual bottom terms would require their compatibility with changes of splitting. Neither follows merely from the total trace.

**Finite check.** An in-memory capped calculation reduced formal exponents by $T_i^M=u_i^2$ for both precisions, $1\le\ell\le2M+1$ and $0\le j\le4$. All 310 wrap and symmetric-coefficient checks agreed. This is a check on normalization only.
