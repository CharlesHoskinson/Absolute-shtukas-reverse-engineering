# Four Frobenius lifts and four offset bits

**Proposed reduction, pending review.** Combine the [assembly](../167/Assembly.md) and the [rational sums](../168/Norms.md). For the frame choices below the proposed bit of the strict pairing is
$$
 \boxed{\eta(F_5)+\eta(F_{43})+\eta(F_{7_-}I_{7_-})+\eta(F_{17_-})
 +[l_2]_2+[m_2]_2+[m_5]_2+[m_{43}]_2.}
$$
Here $[x]_i$ is bit $i$ starting at zero. The offsets $l,m$ are those of $\lambda^{-1},\mu$ in the assembly, measured against the indicated marked roots. $F,I$ are arithmetic Frobenius and inertia over the quadratic field. In particular $F_{7_-}I_{7_-}$ is a specific lift of Frobenius. The order of multiplication matters.

Use least representatives in $[0,15]$ for $G$ and $\Psi$ separately in the [normalization](../164/Signs.md)
$$
 H_0=-\widetilde G+\widetilde\Psi+16\eta\bmod32.
$$
All terms must use compatible embeddings and the same global solution. The formula leaves the four offsets and the global sum to evaluate.

## The character carry

For $\Psi=\psi_{17}+4\phi+8\chi_{-7}$ the least representatives on the [six words](../165/Words.md) in order $5,43,7_-,7_+,17_-,17_+$ are
$$
 7,\ 10,\ 1,\ 6,\ 2,\ 6.
$$
They sum to 32. Thus $U=\sum_g\eta(g)$ modulo two. At 17 the uniformizer $t=17u$ has Artin word $FI^8$, so $\psi_{17}(F)=8-\log_3 u$ with the logarithm in the residue field. Inertia takes the logarithm of the chosen residue generator.

For the [quartic character](../163/Correction.md) write $B=a+b\sqrt3$ and $c=93+3x$ so $N(B)=3c^2$. At $7_-$ divide $B,c$ by $t$ before taking residues since Frobenius fixes the chosen square root of $t$. At the other places both are units. In every case 3 is nonsquare in the residue field. Compare $B^{(p+1)/2}$ with $c\sqrt3$. Equality gives Frobenius exponent one and the opposite sign gives three. [The calculation](carry.py) also raises $T$ to the $p$th power modulo $T^4-2aT^2+3c^2$ and checks the same sign via $bT^{p+1}=\pm c(T^2-a)$. Only $7_-$ has nonzero quartic inertia, with exponent two.

## Removing the even powers

For $g=F^v I^k$ set $g'=F^{v\bmod2} I^{k\bmod2}$. Compute $\eta(g)+\eta(g')$ without a choice of global high bits. For each generator take the scalar coordinate to be $\widetilde\Psi-\widetilde G$. Multiply triples by
$$
 (g,b,h)(g',b',h')=(gg',b+\rho(g)b',h+h'-t(g)b').
$$
This uses the [contraction](../162/Contraction.md) and $b=\beta(g)$. It is associative by the cocycle law. A change of either generator lift by 16 changes the scalar of a word by 16 times its corresponding exponent. Thus the difference between the two words is independent of these choices. Subtract $\widetilde\Psi-\widetilde G$ at each endpoint and divide the two residuals by 16. Their sum is the desired difference. The [replay](check.py) checks the tame relation, recomputes the endpoint witness directly from the Kummer phases, and checks the residues modulo 16. At 5 and 43 use relative inertia, twice the exponent in rational matrix coordinates for each unit of relative exponent.

Write $u_p=\lfloor s_p/2\rfloor$ for scale $s_p=1,3$, $o_p$ for orientation and $L=[s_5o_5]_3=[s_{43}o_{43}]_3$. The differences are

| Place | $g'$ | $\eta(g)+\eta(g')$ |
|---|---|---|
| 5 | $F$ | $1+[m_5]_2+L$ |
| 43 | $F$ | $1$ |
| $7_-$ | $FI$ | $u_7$ |
| $7_+$ | identity | $1+u_7$ |
| $17_-$ | $F$ | $[l_{17}]_2+[l_{17}]_3$ |
| $17_+$ | identity | $1+[s_{17}o_{17}]_3+[l_{17}]_3$ |

The last two differences sum to $[o_{17}]_3$ on the retained frames.

## The sign above seven

At the split primes let $\omega$ be the local eighth root, $i_t=\omega^2$, and $H(w)=(1+w)/(1-w)$. On the toric component the nodal parametrization is $x=H^2$, $y=\sigma H(x-1)$ with $\sigma=(-1)^{u_p}$. Indeed $B_4$ has parameter $t^{s_p/2}$, approaching the first branch for scale one and the inverse branch for scale three after translation by the Tate period $t^2$. The sign is fixed by $y(B_4)=x(B_4)(x(B_4)-1)$. Therefore
$$
 f_1(A_8)\sim\frac{2\sigma\omega}{1-\omega^2}
 =\sigma i_t(\omega+\omega^{-1}).
$$
Since $i_g=\sigma i_t$ on these frames, $h_-=i_g f_1(A_8)$ has leading term $-(\omega+\omega^{-1})$. Transport by the marked lower generator gives $h_+=\sqrt\mu/h_-$ by [IR2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md). Relative to the leading square roots used by IR3 the offsets are $0,1$ at 7 and $1,0$ at 17. Reversing the sign changes the difference at $7_+$ only.

## Choosing the scales

In [A210](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md) write the marked-to-Tate matrix as $B_0D_s h$ with $D_s=\operatorname{diag}(1,s)$ and $h$ in the elliptic image. Composing the Tate identification with negation replaces the matrix by its negative. For the opposite scale $s'$ the factor $D_{s'}^{-1}(-D_s)=\operatorname{diag}(-1,-s/s')$ lies in the image because its last entry is one modulo four. This uses the full inverse image at level 64. It extends to higher precision by successive squaring of lifts of $1+32M$ modulo 64. Conjugate the embedding by a global lift of the inverse of the resulting right factor. This changes the frame and all its root data together. It does not allow a sign change at fixed offsets.

Use scale three at 43 and one elsewhere. By the universal Tate pairing argument of [IR3.4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/research/independent/04-local-artin-evaluation.md), the determinant of the transition times the orientation is common modulo 32. This also applies at two over the splitting field, by evaluating the Tate series in characteristic zero with positive valuation of the parameter. The determinants have negative sign at 2, 3, 5, 43 and positive sign at 7, 17. Hence
$$
 o_2=o_3=o_5=3o_{43}=-o_7=-o_{17}=J\bmod32,\quad J\in\{7,15,23,31\}.
$$
Substitution in the assembly and the difference table gives the boxed expression for every $J$. The scale argument and the compatibility of the actual offsets with the global cochain require review.

Run the Python replay with the CP-IR01, CP-IR02 and CP-IR03 directories in order. Run the carry calculation with CP-IR03 alone. [Lean](../../formal/WordReduction.lean) checks the scalar associativity identity, parity cancellation and final arithmetic.
