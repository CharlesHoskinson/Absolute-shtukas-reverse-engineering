# Why a sum of scalar transfers fails at precision sixteen

**Proposed obstruction, pending review.** On the marked AT-1 fibre, no finite sum of the scalar transfers below can give the prescribed residual class at precision sixteen. Arbitrary corrections reducing to zero are allowed. At precision eight [IR2a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md) gives exactly such a presentation. The difference is the requirement that the coefficient stay fixed modulo sixteen.

Take $\lambda=96/215$, $\mu=1-\lambda$, $S=\{2,3,5,7,17,43\}$ with infinity understood. Use [IR16](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c1f533ad73416ab7078748f0f92f315f0ea1efa0/research/independent/17-projected-lift.md)'s dual lattice $L$. A summand is
$$
\operatorname{Cor}_{F/\mathbf Q}(v\kappa_{16}(\alpha)),
$$
where $F$ is a number field, $\alpha\in F^\times$ has even valuations outside $S$ and the row $v$ is fixed by $G_F$ modulo sixteen under right multiplication by $\rho(g)=\det(g)\operatorname{Sym}^4(g)$. This is the equivariance condition for mapping the cyclotomic coefficient into $L/16$. Work over the absolute Galois group, so only the parity restriction is needed on the scalar. This includes the usual unramified Kummer inputs.

## The separating character

Modulo two the marked action is trivial. By Kummer functoriality the summand reduces to $\bar v\chi_x$ for $x=N_{F/\mathbf Q}\alpha$. Write a residual class as five rational squareclasses $(q_0,\ldots,q_4)$ and test
$$
\Psi=\psi(q_1q_3),\qquad \psi(x)=[x<0]+v_7(x)\pmod2.
$$
The value on our summand is $(v_1+v_3)\psi(x)$. By IR16.3 and [A255](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f777d80ccf8636f25ef046a02a8b0325d388bf1/checkpoints/CP-A48-IR17-audit-next-fine-boundary-and-energy.md#L137) the target reduces to $e_3\chi_\mu$, with value one. We show every summand has value zero.

## Which fields must occur?

Assume $v_1+v_3$ odd. For a marked matrix $(a,b;c,d)$ use the binary functions
$$
 A=c/2=\chi_\lambda,\quad B=b/2=\chi_\mu,\quad
 C=(\det g-1)/2=\chi_{-1},\quad E=((\det g)^2-1)/8=\chi_2,\quad j=(d-1)/4+E.
$$
The stabilizer of the row satisfies one entire line of the table. The last line represents two cases, each with a single fixed $\eta$.

| Conditions throughout the stabilizer | Square roots in $F$ (radicands) | Vanishing masks |
|---|---|---|
| $A=B=0$ | $\lambda,\mu$ | 78, 95 |
| $C=0$ | $-1$ | 16, 1 |
| $A=C$ | $-\lambda$ | 16, 1 |
| $A=E=0$ | $\lambda,2$ | 78, 31, 64 |
| $A=0,\ B=C,\ c/4=j=\eta C$ | $\lambda,-\mu$ and the field below | 4, 28, 1, 8 |

Here is the finite proof of coverage in [check.py](check.py). Range over all odd $a$, even $b,c$ and $d=1\bmod4$ modulo sixteen. Column $k$ uses the coefficients of $(a+cX)^{4-k}(b+dX)^k$ times the determinant. Since $\rho-I$ is even, rows need only be taken modulo eight. Scale the unique odd entry among slots 1 and 3 to one. For each resulting row intersect the sets of valid lines over **all** matrices killing the row difference $v(\rho-I)$. Each intersection is nonempty. This uses no surjectivity assumption on the marked image.

For the last line put $r=x(A_4)$, $s^2=\mu$, $u^2=-r$, $h^2=1-r$. On $A=0$ the signs on $u,h$ are $c/4,j$ by [IR2, row contraction](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md#L166) (our $u$ squares to IR2's $u$). Thus $U=i^\eta u$, $H=i^\eta h$ and $is$ belong to $F$. The squares of $H,is/H$ are $1+U^2,U^2-1$ in some order, since their product is $-\mu$ and $U^4=\lambda$. Hence $F$ contains the field of the [reciprocity argument at five](../159/Norm.md), up to conjugation. By norm transitivity the intermediate norm still has even valuations away from $S$, so $v_5(x)$ is even.

## How to read the masks

Use the basis $(-1,2,3,5,7,17,43)$ of signed squareclasses supported on $S$, least significant bit first. A mask evaluates by binary dot product against the bits of $x$. If $\sqrt t\in F$, then $x$ is a norm from the quadratic field, so each Hilbert symbol $(x,t)_p$ is trivial. Evaluating its exponent on the basis gives these masks.

| $(t,p)$ | mask |
|---|---|
| $(\lambda,2),(\mu,43)$ | 78, 95 |
| $(-1,7),(-\lambda,7)$ | 16 each |
| $(\lambda,43),(2,43)$ | 31, 64 |
| $(-\mu,3),(-\mu,17)$ | 4, 28 |

Mask 1 is positivity for a norm through an imaginary quadratic field. Mask 8 is the valuation at five just proved. In each line of the first table the masks XOR to 17, precisely $\psi$. Linearity proves the assertion for sums.

Run `uv run --no-project --with numpy python check.py` here to check the stabilizers and symbols. [Lean](../../formal/MixedTransfer.lean) verifies the final linear implication only. The marked inputs and reciprocity argument require review. This leaves open transfers with nonconstant coefficients and scalars whose odd valuations outside $S$ cancel only after summation. It does not evaluate $\Delta_{16}$.
