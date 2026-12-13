# When reusing the Fourier counter cancels its height

[Fresh indices](../143/Fresh.md) prevent cancellation. What if the return path uses **the very same** indices? For the [IR60 cyclic counter](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L187-L205), under the control assumptions below, there is a test using only the middle operation. Compare its values at equal counter sums.

## Statement

Use the [Fourier notation](../142/Fourier.md) with $M\ge2$, $\nu\ge1$, $N=M\nu$, $n=N-1$. Work over a number field containing the nodes $\mu_M$ and the multiplier $\theta\ne0$. Assume $\theta^M\ne1$. Put $F=\Phi\operatorname{diag}(\theta^j)\Phi^{-1}$. The counter $c$ has one coordinate in $\mathbf Z/L$ per node, with $L\ge3$. At node $a$ let $P$ decrement coordinate $a$ by one without changing jet order. Up to a common scalar the forward counter is $T=F^{-1}PF$, with identities on unused indices suppressed.

Between the two traversals let $U$ preserve counter, node and jet order. At $(c,a,h)$ let it act by a matrix $U_{c,a}$ on the remaining indices, **independent of $h$**. Assume $U$ is nonzero. Put $B=T^{-1}UT$ and use [projective entry height](../143/Fresh.md).

* If $U_{c,a}=V_{\sum c}$ for some matrices indexed by sums modulo $L$, then $B$ acts by $V_{\sum c-1}$. The Fourier factors cancel exactly.
* Otherwise
$$
 h_E(B)\ \ge\ \min\{2(N-2\nu+1),\ 2N-M\}\,h(\theta)
             - O(\nu\log(2M)).
$$

The implied constant is absolute, independent of the middle matrices and the size of the counter set. For large $M$ and multiplier height bounded below this forces order $N h(\theta)$. It need not be a positive bound at small height. The first case describes cancellation of the Fourier factors, without asserting that the middle matrices are small.

## Variation across nodes

Write $W_c=F U_c F^{-1}$, where $U_c$ is block diagonal by node with the same old matrix at each jet order of that node. If $U_{c,a}$ varies with $a$, then $W_c$ has a nonzero block from some node $a$ to a distinct node $b$.

Indeed, fix a pair of old indices on which the entries vary and denote the resulting scalars by $u_a$. If the corresponding conjugate were block diagonal with jet blocks $W_b$, the intertwining relation would give
$$
 W_b F_{ba}=u_a F_{ba}
$$
for every $a,b$. Each $F_{ba}$ is invertible. A polynomial of degree below $N$ supported in the jets at $a$ vanishes to order $\nu$ at the other $M-1$ nodes. Zero output at $b$ forces another zero of order $\nu$ at $\theta b$, a distinct point. This accounts for $N$ zeros with multiplicity. Consequently $W_b=u_a I$ for all $a$, a contradiction.

In $B=F^{-1}P^{-1}WPF$ the block from counter $c+e_a$ to $c+e_b$ isolates that transition. The difference $e_b-e_a$ determines the ordered pair because $1$ and $-1$ are distinct modulo $L$. Fixing the old indices gives a submatrix
$$
 B_0=F^{-1}\iota_b Z\pi_a F
$$
with $Z\ne0$ of size $\nu$ by $\nu$. Here $\pi_a$ selects the jets at $a$ and $\iota_b$ inserts jets at $b$. No other path contributes.

### Recovering the middle block from either end

Write $D=\operatorname{diag}(\theta^i)$ and
$$
 A=\Phi^{-1}B_0\Phi=D^{-1}(\Phi^{-1}\iota_b)Z(\pi_a\Phi)D .
$$
Use either interval of monomial indices $I_-=[0,\nu-1]$ or $I_+=[N-\nu,N-1]$. On either interval the selected rows of $\Phi^{-1}\iota_b$ and the selected columns of $\pi_a\Phi$ are invertible square matrices. Their inverses are integral at every finite place, and their archimedean row norms are at most $\exp(O(\nu\log(2M)))$.

For the columns, a polynomial supported on an interval starting at $k$ is $X^k q(X)$, $\deg q<\nu$. Divide its jets by $a^k(1+V)^k$ modulo $V^\nu$, then substitute $V=X/a-1$. The binomials of negative integral exponent through order $\nu-1$ have size at most $\binom{N+\nu}{\nu}\le(e(M+1))^\nu$.

For the rows, the polynomial with jets supported at $b$ is $G_b^\nu q$ where
$$
 G_b=(X^M-1)/(X-b),\qquad \deg q<\nu .
$$
From its lowest $\nu$ coefficients recover $q$ by multiplying modulo $X^\nu$ by $(b-X)^\nu(1-X^M)^{-\nu}$. This is integral with coefficient sum at most $2^\nu 4^\nu$ after truncation. Reconstruct the polynomial and take jets at $b$. The coefficient sum of $G_b$ is $M$ at infinity and the jet binomials obey the same bound as above. For the highest coefficients reverse the polynomial via $X^n f(1/X)$, which replaces $b$ by $b^{-1}$, and reverse back before taking jets. These procedures prove the inverse bounds directly.

At places with $|\theta|_v>1$, use rows $I_-$ and columns $I_+$. Undoing the two diagonal factors to recover $Z$ costs at most $|\theta|_v^{-(N-2\nu+1)}$ before the bounded inverses. At other places use rows $I_+$ and columns $I_-$, at cost at most $|\theta|_v^{N-2\nu+1}$. Sum logs with normalized weights. By the product formula,
$$
 h_E(A)\ge h_E(Z)+2(N-2\nu+1)h(\theta)-O(\nu\log(2M)).
$$
Finally $h_E(Z)\ge0$ and $h_E(A)\le h_E(B)+O(\nu\log(2M))$ by the [Hermite basis estimates](../142/Fourier.md#size-and-scope) and the row bound on the $N$ by $N$ submatrix. This charges no counter-size factor.

## Variation across counters only

Suppose $U_{c,a}=V_c$. Now $F$ commutes with the middle operation before the counter permutations. On the counter $c$, the output block is $F^{-1}\operatorname{diag}_a(V_{c-e_a})F$, with repetitions over jets. If the matrices inside agree for every $c$, then $V$ is invariant under all $e_a-e_b$. These generate the kernel of coordinate summation, proving the first case of the statement.

Otherwise select an old entry giving nonconstant weights $v_a$ for one such block. Put $E=\Phi^{-1}\operatorname{diag}_a(v_a)\Phi$ with the same jet repetitions. Choose $1\le r<M$ with $s_r=M^{-1}\sum_a v_a a^{-r}\ne0$. By the [Fourier coefficient formula](../142/Fourier.md#isolating-a-power) and monomial reversal,
$$
 E_{N-M+r,0}=s_r\binom{-r/M}{\nu-1},\qquad
 E_{r-1,n}=s_r\binom{-(M-r)/M}{\nu-1}.
$$
The second equality uses inverse nodes and frequency $M-r$, so the **same** sum occurs for arbitrary algebraic weights. Passing to $D^{-1}ED$, the ratio of the second entry to the first is $\theta^{2N-M}$ times the ratio of binomials. Each binomial has height $O(\nu\log(2M))$ by the denominator estimate in [IR60 (11)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L173-L185), and absolute value at most one at infinity. Taking heights proves the second lower bound.

## Applying the test

If the middle map is a common old matrix $A_0$ conjugated by offset permutations $Q_{c,a}$, take $U_{c,a}=Q_{c,a}^{-1}A_0 Q_{c,a}$. The exceptional case is equivalent to $A_0$ commuting with every $Q_{c,a}Q_{d,b}^{-1}$ for equal counter sums. Exterior row and column permutations are harmless. This reduces one reused layer to a symmetry check on the actual completed permutations. It does not prove that a specific full tower fails this check. Middle operations mixing the labels or acting differently at different jet orders require a separate argument.

[Lean](../../formal/CounterReuse.lean) and [Natural Lean](../../natural/Reading/CounterReuse.lean) check ordered-jump uniqueness and the scalar intertwining implication. [Exact tests](check.py) check both endpoint inverses, the full two-node counter, both types of variation and cancellation. The general height argument awaits independent review.
