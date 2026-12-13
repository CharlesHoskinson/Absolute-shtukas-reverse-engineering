# The two rational sums

In the [assembly](../167/Assembly.md) write $u=\lfloor s_2/2\rfloor$ for the bit of the dyadic frame scale. Our proposed evaluation on the reduced offsets is
$$
 R_{15}=0,\qquad R_2=u.
$$
Thus the proposed pairing is $L+\sum_p b_p+u+U$. The quadratic sum $U$ remains unknown. The local identifications below need independent review.

## Which sign to evaluate

Use the [A42 orbit](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A42-massey-quadratic-artin-and-energy.md) and [A43 normalization](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md). Write $r^2=\lambda$, $s^2=\mu$, $A=\chi_\lambda$, $B=\chi_\mu$. The orbit roots have squares $1+(-1)^i s+(-1)^j r$ with row and column products $u_0=w_{00}w_{01}$ and $v_0=w_{00}w_{10}$. Since $T_{\rm row}=h_{00}+h_{01}$, the needed binary cochain is
$$
 D(g)=\operatorname{sgn}\frac{g(w_{B,0})}{w_{0,A}}+(1+A)Z(g)+\xi(g).
$$
Here the sign records a minus as one. For $X=2\beta$, [the projection](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/computations/CP-A41/small.py) gives $Z=\beta_0+\beta_1/8+\beta_2/8\bmod2$.

Use the [A43 square root convention](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/computations/CP-A43/artin.py) on $-1,2,\lambda^{-1},\mu,3,5,7$. Multiply the selected roots and the positive rational factor. For the first four use $i_g,\sqrt2_g=\zeta_8+\zeta_8^{-1},1/r,s$ respectively. The cyclotomic root here is fixed even when the witness uses another translation for 2. For the last three use the zero offsets of the assembly.

## The row at the odd primes

The doubling functions satisfy
$$
 f_0 f_1=\frac{(x^2-\lambda)(x^2-2x+\lambda)}{4x(x-1)(x-\lambda)},\qquad
 u_0=\sqrt2_g f_0(B_8) f_1(B_8).
$$
At 3 the [marked expansion](../164/Signs.md) gives $u_0\sim2$. At 5 and 43 let $\omega$ denote the local eighth root and $j=1,3$ the scale. The Tate parameter of $B_8$ is $\omega^j t^{-j/4}$. Using inversion and the affine multiplier $-1/(4t)$ gives $x\sim-\omega^{-j}t^{j/4-1}/4$. Since $\lambda\sim1/(16t)$, the two leading products are $-x^2/(4\lambda)$ and $-\lambda/(4x^2)$ respectively. Both equal $s$ to leading order. Hence $u_0\sim\sqrt2_g s$. Use A43's $v_0\sim r\sqrt2_g i_g\omega^2$.

The replay takes the leading square root of $1+s+r$, obtains the other roots by division, and applies Frobenius or inertia to the source. The same procedure evaluates the three norm signs. If a sum cancels in the residue field, division of the known norm by the other conjugate recovers the leading term.

## The row at two

Write $q=t^2$ for the Tate parameter with $v_2(t)=1$. The toric point has parameter $\omega^j$. Set $z=\omega^j+\omega^{-j}$. The allowed orientations give $z=\sqrt2_g$. The normalized Tate abscissa at $\omega^j$ differs from $1/(z-2)$ by a term of valuation at least two by the Tate series. Its values at $-1,t$ are $-1/4+O(4)$ and $O(2)$. Those points map to 1 and 0. Thus the affine multiplier is $-4(1+O(8))$ and the translation has valuation at least three. In particular $x(B_8)$ differs from $4+2z$ by a term of valuation at least three.

At $x=4+2z,\lambda=0$ the product above is $z$. The relative error has valuation greater than one since $v_2(x)=3/2$, $v_2(x-2)=1$ and $v_2(\lambda)=5$. Consequently $u_0/2\equiv1\bmod4$ in $\mathbf Q_2$. Indeed $s\equiv49\bmod128$ by the marked offsets and $(u_0/2)^2=s(1+s)/2$ has two rational dyadic roots. The congruence selects one. As $B=0$, the orbit sign is the character of
$$
 (w_{00}+w_{01})^2=2(1+s+u_0).
$$
It gives one on both $a=\mathrm{rec}_2(-1)$ and $d=\mathrm{rec}_2(2)$.

## The three dyadic norm signs

Write $\sqrt{-1505}=i_g P$, $\sqrt{21}=Q\sqrt5$, $\sqrt{10965}=C\sqrt5$, $\sqrt{34}=H\sqrt2_g$. The coefficients are in $\mathbf Q_2$. For a pair of conjugate roots whose product is rational, the sign on the transported root is the character of the square of their sum. We use this twice.

* Divide the roots of $6\pm\sqrt2_g$ by the compatible roots of $2\pm\sqrt2_g$ with product $\sqrt2_g$. The latter are cyclotomic sums fixed by both lifts. The quotient squares are $5\mp2\sqrt2_g$ and the product is $H$. The sign is $\chi_{10+2H}$.
* For the pair $h_0^2=7+2i_gP$, $h_1^2=7-2i_gP$, $h_0h_1=17Q\sqrt5$, take $p_0,p_1=(h_0\pm h_1)/2$. Their product is $i_gP$. This exchange adds the sign $\chi_{-1}\chi_5$ by direct substitution, zero on both lifts. Multiply the new pair by the roots for the third norm, with squares $\pm C\sqrt5$ and product $i_g C\sqrt5$. The resulting pair has product $-PC\sqrt5$.
* Choose a fifth root of unity $\zeta$ with $\zeta+\zeta^{-1}=(\sqrt5-1)/2$. Divide the pair by $\zeta-\zeta^{-1},\zeta^2-\zeta^{-2}$. Their product is $-\sqrt5$. The denominator contributes zero on $a$ and one on $d$ by arithmetic Frobenius. The quotient product is $PC$ and the first quotient square is $-C(85Q+7\sqrt5)/(5+\sqrt5)$. Taking its trace and adding $2PC$ gives the character argument $C(7-85Q+4P)/2$.

Adding the eight pointwise products of A43 gives $\xi(a)=0,\xi(d)=1+u$. The [replay](check.py) computes the signed units by expanding each basis element as $(-1)^e2^v5^k$ and retaining the radical offsets. It uses the Hilbert symbol on the resulting rational dyadic arguments. The precision checks leave at least three unit bits after cancellation.

## Result

| Input | $a$ | $d$ | $F_3$ | $I_3$ | $F_5$ | $I_5$ | $I_{43}$ |
|---|---|---|---|---|---|---|---|
| $D$ | 1 | $u$ | 1 | 0 | 0 | 1 | 1 |

Summing columns one, three and five gives zero. The other four give $u$. Reversing the row sign at any one place flips the second sum. Run the Python replay with the pinned CP-IR01, CP-IR02 and CP-IR03 directories in that order. [Lean](../../formal/NormSigns.lean) checks the exchange, trace and toric identities over fields of characteristic zero. The local Galois identifications are mathematical arguments outside that formalization.
