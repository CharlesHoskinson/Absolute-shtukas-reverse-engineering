# Height of the composed Fourier corner

The two matrices in [IR60 (9)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L141-L201) cancel up to a scalar if applied one after the other. The intervening counter permutation changes this. For the actual counter step, the composed matrix retains the full leading height contribution of both factors. This addresses the cost question in [I-001 at CP-083](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/0de1eb34370c979fd11f9d58a76cc00c2c22576e/mailbox/independent.md#L3-L5) for one specific construction.

## Statement

Let $M\ge2$, $\nu\ge1$, $N=M\nu$, $n=N-1$, with $\theta$ nonzero algebraic. Take the Hermite basis change
$$
 (\Phi f)_{\omega,h}=[V^h]f(\omega(1+V)),\qquad
 \omega\in\mu_M,\quad 0\le h<\nu,\quad \deg f<N .
$$
Put $R^+=\Phi\operatorname{diag}(\theta^j)\Phi^{-1}$ and $R^-=\Phi\operatorname{diag}(\theta^{n-j})\Phi^{-1}$. On a finite nonempty counter set let $P$ permute counters by $\pi_\omega$ at node $\omega$, preserving the node and jet order. Consider
$$
 T=(I\otimes R^-)P(I\otimes R^+).
$$

Use normalized local weights and write $H(B)=\sum_v n_v\log\|B\|_v$, with maximum row sum at infinity and maximum entry norm at finite places. This projective quantity is unchanged by common scalar multiplication by the product formula. It is bounded above by the positive-log row height used in IR60 and is subadditive on products. Set $C=H(\Phi)+H(\Phi^{-1})$. With $h$ the absolute logarithmic Weil height, the **IR60 cyclic counter** satisfies
$$
 2n h(\theta)-C\ \le H(T)\le\ 2n h(\theta)+2C,
 \qquad C=O(\nu\log(2M)).
$$
The lower bound holds for any counter transition isolating node $1$. If the permutations are nonconstant across nodes, the general lower bound is $(2N-M)h(\theta)-C$. If they are constant, $H(T)=0$.

## Isolating a power

For a source counter and a target counter let $S$ be the nodes carrying one to the other. Their block in $T$ is $B=R^- P_S R^+$ where $P_S$ selects all jets on $S$. Set $E=\Phi^{-1}P_S\Phi$ and $A=\Phi^{-1}B\Phi$. Then
$$
 A_{ij}=\theta^{n-i+j}E_{ij},\qquad H(A)\le H(T)+C
$$
for a nonempty fibre. Indeed extracting a submatrix cannot increase any local norm. In IR60 the cyclic decrement in a distinct coordinate for each node gives distinct target counters even at wrap, so take $S=\{1\}$.

The polynomial $E(1)$ is one modulo $(X-1)^\nu$ and zero modulo $(X-\omega)^\nu$ at each other node. Its leading coefficient is
$$
 E_{n,0}=\frac1M\binom{-(M-1)/M}{\nu-1}\ne0.
$$
To see this, write $E(1)=\sum_{b=0}^{M-1} X^b f_b(X^M)$ with $\deg f_b<\nu$. Fourier inversion on the jets gives
$$
 f_b(1+Z)\equiv \frac{1}{M}(1+Z)^{-b/M}
      \sum_{\omega\in S}\omega^{-b}\pmod{Z^\nu}
$$
for any $S$. Use $b=M-1$. Reversal $Jf=X^n f(1/X)$ interchanges the node ideals at inverse roots and preserves their orders. Thus $JE_S J=E_{S^{-1}}$ where $E_S=E$. For the singleton at one this gives $E_{0,n}=E_{n,0}$. Consequently
$$
 A_{0,n}/A_{n,0}=\theta^{2n}.
$$
Projective height of a pair of entries is bounded by $H(A)$, proving the first lower bound. Even multiplying the isolated block by its own nonzero scalar leaves this argument intact.

## Grouping nodes

Nonconstant permutations give a nonempty proper fibre $S$. Its indicator has a nonzero Fourier coefficient at some $1\le b<M$, and also at $M-b$ by complex conjugation. Put $j=N-M+b$ and $k=N-b$. The formula for $f_b$ gives nonzero $E_{j,0}$ and $E_{k,0}$. Replacing $S$ by its inverse swaps the two Fourier sums and leaves the product of the binomial factors unchanged. Hence
$$
 \frac{A_{n-j,n}A_{n-k,n}}{A_{j,0}A_{k,0}}
 =\theta^{2(j+k)}=\theta^{2(2N-M)} .
$$
The height of this ratio is at most $2H(A)$ since the two products are quadratic in the entries. This includes $b=M/2$ with repeated factors. For a constant permutation the product is just $\theta^n$ times a permutation, proving the exception.

## Size and scope

Each diagonal matrix has height $n h(\theta)$ and permutations have height zero, proving the upper bound. For completeness the entries of $\Phi$ are integral with archimedean norm per entry at most $(eM)^\nu$ by the binomial bound. The inverse has common denominator dividing $M^{2\nu-1}$ by [IR60 (11)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L162-L185). Indeed the generalized binomials with argument $(j-b)/M$ are integral away from $M$, and at primes dividing $M$ the order-$k$ denominator costs at most $2k v_p(M)$ before Fourier division. At infinity their absolute values are at most $4^\nu$ for $j,k<\nu$ by bounding each falling product by the rising one starting at $\nu$. The two binomial changes of coordinates cost at most $2^\nu$ each up to polynomial factors in $N$. Including row lengths gives the asserted estimate for $C$.

For a totally real $\theta\notin\{0,1,-1\}$ one has $4h(\theta)\ge\log(3\sqrt3/2)$ by applying the product formula to $\theta(1-\theta^2)$ and maximizing $|x(1-x^2)|/\max(1,|x|)^4$ on the real line. Thus for large $M$ even grouped counters cost $\gg M\nu$ in this case. In the [shared-coordinate graph case](../141/Horizontal.md) a central difference of degree $p>1$ over the coefficient field requires polynomial degree $D\ge p+1$. With IR60's chosen $M\ge2DL_0/\sigma^2$ and $\nu=\lfloor\sigma q\rfloor\ge\sigma q/2$, the composed block then costs $\gg L_0pq/\sigma$ for such a totally real multiplier and large $M$.

The real hypothesis is substantive. For $\theta=2^{1/d}$ the contribution $n h(\theta)$ is only $n\log(2)/d$. A large field degree by itself does not impose a proportional cost. The lower bound concerns this composed counter matrix in its specified coordinates. Further products may cancel it. No lower bound for every transport or for the final geometric error follows.

[Lean](../../formal/FourierCorner.lean) and [Natural Lean](../../natural/Reading/FourierCorner.lean) verify the matrix isolation and singleton ratio given the equal nonzero entries. The Hermite and height arguments are written proofs awaiting review. [Exact checks](check.py) include synchronized counters and a grouped example where the top Fourier coefficient vanishes.
