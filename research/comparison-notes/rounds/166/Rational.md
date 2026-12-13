# The quartic term changes the second coordinate

The earlier [transfer](../161/Transfer.md) dropped a term in the comparison with [IR16.15](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c1f533ad73416ab7078748f0f92f315f0ea1efa0/research/independent/17-projected-lift.md). Its second binary correction must be $8e_2\chi_{30\mu}$. After the [change of argument](../165/Words.md), this becomes $8e_2\chi_2$ since $30\mu(119/129)=2(119/43)^2$. The other coordinates are unchanged.

## Derivation

Write $a=\kappa_4(30)$, $U=U_0+U_1$, $z=-4J+8(U+B)$. The trace computation gives
$$
 2(U+B)=2m^2-m+S_8+J\pmod4.
$$
Thus $6z=8((3m^2-m)/2+S_8)+4m^2+16J-4m$ modulo 32. But IR16.5 gives $Y_3^*=m+4a+8jB$. Substituting it in IR16.15 and using IR16.12 gives
$$
 6(Y_2^*-z)=-16a\pmod{32},\qquad Y_2^*=z+8a\pmod{16}.
$$
The odd factor three is invertible after dividing by two. Only $a\bmod2=\chi_{30}$ survives. The [Lean proof](../../formal/RationalTerms.lean) checks uniqueness and substitution with $a$ represented by a binary value plus twice an integer and the extra parameter $b=0$. The old phase check used $4m$ in place of $4Y_3^*$, so it could not detect this error.

## A local check that detects the omission

Fix a marked IR3 frame and root offsets at 5 or 43. Use the notation of the six-word calculation. Fix $P_1,\ldots,P_4$ on rational Frobenius to $1000$. Solving $2\beta-dV=32P$ modulo 64 in those slots, with ordinary strictness in slot zero, gives precisely $1000,1001,1100,1101$ on rational inertia.

Let $t_3(h)=e_3(\rho(h)-1)/4$. Write $w_p(x)$ for the rational tame word of $x$ and $g$ for the quadratic word, with rational inertia exponents $-124,520$ respectively. The proposed part depending on $V$ is
$$
 -t(g)V-2\sum_{h=f,i} w_p(30)_h t_3(h)V
 +32\sum_{j=1}^4 P_j(w_p(x_j))\pmod{64},
 \quad x=(119/43,2,-1190,-6020).
$$
The second term comes from the local character with primitive correction $-t_3V$ for the quartic term. The last sum uses the corrected binary arguments.

At 5 with scale 1, orientation 7 and offsets $(1,2,1,0,0,0)$, take $V=(0,31,37,47,12)$ and add 16 to slot one. The old argument 15 gives 42 and 10. The corrected argument gives 42 twice. The [replay](check.py) checks each admissible pattern and a generating set for its homogeneous solutions, including free columns. Linearity within a pattern gives independence of the chosen solution. The same value occurs across patterns for each fixed input. Substituting 15 restores a difference of 32 at both primes.

Run `python3 -B check.py PATH/CP-IR01 PATH/CP-IR02 PATH/CP-IR03 PATH/CP-IR16` with the same pinned directories as the six-word calculation. This checks the coordinate arithmetic and local dependence. The global primitive, the assembled numerical invariant and independent review remain open.
