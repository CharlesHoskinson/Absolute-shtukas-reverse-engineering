# Assembling the strict pairing modulo 64

[The two rational sums](../168/Norms.md) gives a proposed evaluation of the rational part below.

**Conditional on the [six-word reduction](../165/Words.md) and the [projection correction](../166/Rational.md).** The known local terms sum to a multiple of 32 for either common ramified label. We give the quotient modulo two, retaining the root choices. The unknown part separates into one quadratic sum and two rational sums. No numerical value of the pairing is claimed.

## Rational character

Write $f=F_0+4D\bmod8$ for the [A43 primitive](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md), with $D=\Theta+\xi$ and $F_0$ the base-five log of the signed upper left entry modulo 32. Put $t_3=e_3(\rho-1)/4$. Then $q=4f-t_3V\bmod32$ is a local character since $d(4f)=-t_3\cup X$ and $dV=X$. The contribution of $4e_3\kappa_4(30)$ in units of $1/64$ is $2q(\mathrm{rec}(30))$. Indeed lifting the coefficient to precision 32 gives defect $t_3$ after division by 16 in the primal row convention. Contracting with the local primitive subtracts $t_3V$ from the global primitive $4f$, with the same sign as in IR3. As a check,
$$
 2q-16P_3=8f-\beta_3\pmod{32}.
$$
The right side is global and closed since $X=2\beta$. Thus the lower precision recovers the binary IR3 term by reciprocity.

Use arithmetic reciprocity. At 2 choose lifts $a,b,d$ of the Artin images of $-1,1/5,2$ with [A210](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md) radical triples $(-1,0,0),(5,1,0),(1,0,1)$. The last two coordinates record translations on radicals of 2 and 5. Their parities follow from the Hilbert symbols. To see that the lifts can be adjusted, start with arbitrary lifts with these parities. The commutators of the first with the other two have translations $-2v_b-4v_a,-2v_d$, where $v$ denotes the translation vector. After division by two they form a basis modulo two. Thus commutators correct any even error at the required precision while preserving the Artin images.

For characters of exponent 32 the word for 30 is $a b^{28} d$ since $15\cdot5^{28}=-1\bmod128$. For the binary terms only the sign and valuation and the parity of the base-five exponent matter. The third A210 generator has zero coefficient throughout. The additional signs $D$ must be evaluated on the actual lifts. The triples alone need not specify them.

## Local calculation

For each quadratic word $g$ let $G_g$ be the least lift in $[0,15]$ of $(F(g)+\beta_4(g))/2\bmod16$, with $F$ the aligned IR2c primitive. At each rational prime put
$$
 A_p=\sum_{g\mid p}(2G_g-t(g)V_g)+
 \sum_h w_p(30)_h(8F_0(h)-2t_3(h)V_p)+32(B_p+\epsilon_p)\pmod{64}.
$$
Here $h$ runs over the rational generators and $w$ gives the Artin exponents. The binary term is $B_p=\sum_j P_j(w_p(x_j))$ for $x=(119/43,2,-1190,-6020)$ and $j=1,\ldots,4$. Only $\epsilon_{17}$ can be nonzero and equals the frame scale divided by two rounded down. The quadratic sum is empty at 2 and 3. Infinity gives zero.

Use the [IR3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/research/independent/04-local-artin-evaluation.md) reduced offsets, setting the last three to zero, and the [marked choices at three](../164/Signs.md). Write $s$ for the scale (1 or 3), $u=\lfloor s/2\rfloor$, $o$ for the orientation, and $l,m$ for the offsets of $\lambda^{-1},\mu$. Let $[x]_i$ be bit $i$ starting with bit zero. Set $h=[so]_3$ locally. At 5 and 43 use the same $L=h$ since $so\bmod16$ is matched. In the table $A_p=c_p+32b_p$ with binary addition in the last column.

| Prime | $c_p$ | $b_p$ |
|---|---|---|
| 2 | 16 | $[l]_2+[m]_2+h$ |
| 3 | 24 | $1+[o]_3$ |
| 5 | $18-16L$ | $u+[o]_4$ |
| 7 | 28 | $[o]_3+u[l]_3$ |
| 17 | 16 | $h$ |
| 43 | $26-16L$ | $[o]_4+[m]_2+(1-u)[l]_3+u[o]_3$ |

The [finite replay](check.py) substitutes every retained input into the displayed expression. It checks changes of $V$ on generators of the homogeneous system preserving the specified residual slots, including free columns. It uses $\beta_4(g)=(dV_g)_4/2+16P_4(g)\bmod32$ and transports the second split vector modulo 64. Both choices of the auxiliary sign in IR3 at the split places give the same table. The entries are for the stated representatives only. Changing roots requires transporting the unknown terms too.

## Three remaining sums

By the [normalization of the primitive](../164/Signs.md), $H_0+G=\Psi\bmod16$. The sum of $\Psi$ on the six words vanishes modulo 16 by reciprocity applied to the adjusted argument, a local 32nd power at 2 and 3 and positive at the real places. Thus
$$
 U=\frac{\sum_g(H_0(g)+G_g)}{16}\pmod2
$$
is defined. This includes the carry from summing the lifted character values. The rational sums are
$$
 R_{15}=D(a)+D(F_3)+D(F_5),\qquad
 R_2=D(d)+D(I_3)+D(I_5)+D(I_{43}).
$$
Here $F_p,I_p$ denote Frobenius and inertia. These are sums of generator values because $q$ is a character. We do not apply a character law to $D$. The parity vectors of the Artin words for 15 and 2 in the order $a,d,F_3,I_3,F_5,I_5,I_{43}$ are $1010100,0101011$. All other coefficients are even. Each sum survives changing $D$ by a global quadratic character unramified outside $S$. Conversely the replay evaluates the seven rational squareclass generators and checks that their span is the whole subspace cut out by these two parity conditions.

Since $\sum c_p=128-32L$, the proposed bit is
$$
 \boxed{L+\sum_p b_p+U+R_{15}+R_2\pmod2}.
$$
This isolates the arithmetic still needed. Independent review of the cochain identifications and compatibility of the chosen local lifts is outstanding.

Run the replay with Python 3 and the pinned CP-IR01, CP-IR02 and CP-IR03 directories in that order. [Lean](../../formal/LocalAssembly.lean) checks the residual congruence, the sum of the constants and the parity implication.
