# A reciprocity obstruction at five for the modified A265 transfer

[CP-A50, A265](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/90b1031bc68bd6a997325c56457c421f8938c187/checkpoints/CP-A50-terminal-readings-and-one-remaining-bit.md) proposes replacing the coefficient $e_3$ by $e_3+4e_4$. This removes the local residue-degree obstruction at 43. The modified field has a different obstruction.

**Proposed theorem, pending independent review.** Put
$$
 u^4=96/215,\quad a^2=1+u^2,\quad c^2=u^2-1,\quad
 K=\mathbf Q(u,a,c),\qquad S=\{2,3,5,7,17,43\}.
$$
If $\alpha\in K^\times$ has even valuations away from $S$, then
$$
 v_5(N_{K/\mathbf Q}\alpha)\equiv0\pmod2.
$$
In particular no such norm represents $\mu=119/215$ modulo squares. This includes all $S$-units. Under A265's stabilizer identification the residual coefficient is $e_3$, so corestriction of a scalar Kummer class gives $e_3$ times the norm character modulo two. Even sums of these modified transfers with zero-residual corrections cannot supply $e_3\chi_\mu$. The same parity applies to transfers through overfields by norm transitivity. This does not evaluate $\Delta_{16}$ or exclude combinations with other residual coefficients.

## A quadratic character

Take
$$
 D=-5(6+11u^2+2a)=-5(11a^2+2a-5).
$$
We show that its local squareclass is trivial over every prime of $S$ except five, where it is the unramified nonsquare class. Away from $S$ it has even valuation.

At five and 43, $u^{-1}$ satisfies an Eisenstein quartic. Both $a/u$ and $c/u$ are already in the local quartic by Hensel lifting $1\pm u^{-2}$. Thus the residue degrees are one. At five the unit $Du^2$ reduces to $-11\cdot96/43=3\bmod5$, a nonsquare. At 43 the unit $D/u^2$ reduces to $-55=17^2\bmod43$.

At three $u$ reduces to zero and $a$ to $\pm1$. The two possible residues of $D$ are $1,2$, both squares since $c^2$ reduces to $-1$. At seven and 17, $u^4$ reduces to one, so $a^2$ reduces to zero or two. At seven the possible residues of $D$ are $4,4,1$ for $a=0,3,-3$. At 17 they are $8,8,9$ for $a=0,6,-6$. All are nonzero squares.

Outside $S$, $a$ is integral. The resultant in $a$ of $215(a^2-1)^2-96$ and $D$ is $2^{12}5^4 31^2$. At 31 the first polynomial has four distinct roots $\pm9,\pm13$ modulo 31. Only $-9$ annuls $D$. By Hensel lifting and the product formula for the resultant, the valuation at that lift in $\mathbf Q_{31}$ is two. Extension preserves evenness.

## The dyadic calculation

Use $v(2)=1$ and write $r=u^2$, $z=r/4$, so $z^2=6/215$ and $v(z)=1/2$. A unit differing from a square unit by a term of valuation greater than two is a square by Hensel's lemma. In particular $1-r$ is square, so $c^2=r-1$ makes $-1$ square as well.

The two signs of $a$ give the same class. Omitting the square factor 25, the product is
$$
 32+128r+121r^2=\frac{64\cdot17^2}{215}
 \left(1+\frac{430r}{17^2}\right).
$$
Here $-215\equiv1\pmod8$ and $v(430r)>2$.

Choose the root with $v(a-1)>1$, and test $D_-=-5(6+11r-2a)$. Put $b=1+2z-2z^2+4z^3-10z^4$. Then
$$
 b^2-(1+4z)=100z^8-80z^7+56z^6-56z^5
$$
has valuation greater than four. Since $v(a+b)=1$, replacing $a$ by $b$ in $D_-/4$ costs an error of valuation greater than two. After substitution the difference from $-(1+z)^2$ is
$$
 -4-48z-4z^2+10z^3-25z^4.
$$
The terms $-4$ and $-25z^4$ cancel modulo eight since $z^4=36/215^2$. The other terms have valuation greater than two. Thus $D_-/4$ is a square unit.

## Reciprocity

There are no real places since $(ac)^2=-119/215$. In the Hilbert product formula for $(D,\alpha)$ every place away from $S$ contributes one because both valuations are even there and the residue characteristic is odd. At the places over five the unramified character contributes $(-1)^{v_{\mathfrak p}(\alpha)}$ with normalized integer valuation. Every other factor is one. Since all residue degrees over five are one, the product is $(-1)^{v_5(N\alpha)}$, proving the assertion.

[Elementary checks](check.py) use SymPy. [Lean](../../formal/NormFive.lean) checks the polynomial identities. An optional [PARI/GP check](local.gp) constructs the degree-16 field and tests both signs directly with ideal factorization and local symbols. Run `gp -f -q -s 1024M local.gp`. No class-group computation or GRH assumption is needed in the proof or replay.
