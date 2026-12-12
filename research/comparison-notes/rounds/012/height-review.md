# Internal review of the auxiliary height argument

**Verdict.** I found no mathematical obstruction to [Height.md](Height.md) under the stated Round 4 regular horizontal line hypothesis. The conclusion concerns a single rational value in the specified charts. The proof does not require the cubic descent, a real grid interval or an unproved assertion that the global comparison selects these lines.

**Editorial repairs.** The reference to `Result.md` did not resolve in this directory at review time. Include the definitions and chart signs below or link a completed note. Say “as $H\to\infty$ through exact matches” instead of “along any unbounded sequence” if the latter is intended as eventual dominance by sequence index. An unbounded sequence may revisit a small triple indefinitely. For instance $L=R=1,H=2,u=1$ has no tested primes. Also specify the order of choices as below.

## Normalization and local integrality

Set $Z=H+L-3u$, $C=H^2-HL+L^2$, $D=(H+L)(2H-L)(H-2L)/2$. The numerator of $D$ is even by reduction modulo 2. For gaps $L,R,H$ respectively take $(M,X,w_0,\epsilon)$ equal to
$$
(H,L/H,u/H,1),\qquad(H,R/H,(H-u)/H,-1),\qquad(L,H/L,u/L,1).
$$
Here $w_0$ denotes the chart coordinate of the candidate. Direct expansion gives
$$
Z=\epsilon M(1+X-3w_0),\qquad C=M^2c(X)/16,\qquad D=\epsilon M^3h(X)/64.
$$
In [Round 4](../004/Result.md) the flat coordinate satisfies $4(1+X-3w_{\rm flat})=-s E_2$, $c=s^2 E_4$, $h=-s^3 E_6$. Hence $\lambda=-\epsilon Ms/4$ gives exactly the three weights. In particular the reflection at $R$ changes both odd weights. Primitivity makes $M$ a unit at the tested prime, $s(0)=-4$, and $q=X^2/256+O(X^3)$ gives valuation $2d$. A congruence on $w_0$ has identical precision on $Z$ because $3M$ is a unit. Positive precision forces $u$ integral at that place, excluding $p\mid v$.

## Lambert expansion and independence

I get the following explicit Lambert sums $S_k=\sum_{n\ge1}n^k/(e^{nt}-1)$ up to errors smaller than every positive power of $t$.
$$
S_1=\pi^2/(6t^2)-1/(2t)+1/24,\quad
S_3=\pi^4/(15t^4)-1/240,\quad
S_5=8\pi^6/(63t^6)+1/504.
$$
Indeed $g_k(-x)=g_k(x)+x^k$ for odd $k$. Only its $k$th odd derivative contributes, with value $-k!/2$. The sign of the lower endpoint correction therefore gives $+B_{k+1}/(2(k+1))$. Euler–Maclaurin through order $2J$ after rescaling leaves $O_J(t^{2J-1-k})$ by the finite integral of $|g_k^{(2J)}|$. For each desired exponent take $J$ large enough. Multipliers $-24,240,-504$ cancel the constants after adding 1 and give the three leading terms in Height.md. The correction for $E_2/W^2$ is $3t/\pi^2$, nonzero.

A weighted identity gives a polynomial vanishing to infinite order after this substitution. Reduction by the monic $D^2-C^3$ preserves weight, including a homogeneous quotient of weight $w-6$ if nonzero. In the remainder the exponent of $D$ is zero or one and determined by the parity of $w-\deg_Z$ for each monomial. Each $Z$ coefficient therefore has at most one monomial in $C,D$, and evaluating at $(1,-1)$ kills none. The remainder must vanish. Cancellation of $E_6^2-E_4^3=-1728q+O(q^2)$ is valid in the formal domain, so a nonzero identity of minimal weight is impossible. This uses no independence statement at a fixed numerical value of $q$.

## Quantifiers and the height comparison

Fix $A>0$ and choose $N$ with $m=N(N+2)>6NA$. For example $N=\lceil6A\rceil$ works. Fix one integral nonzero kernel vector, hence $F,r,b$, before choosing any triple. The lowest possible $Z$ exponent in the proposed rectangle is $N$, so it consists entirely of polynomial monomials. Independence proves termination of the search for $r$ and $b$. Choose $K=2r+1$. This precision depends only on $A$ once the vector is chosen. For each fixed finite exceptional set the eventual height cutoff may also depend on that set.

At a tested prime the true evaluation is $\lambda^w q^r(b+q\cdot\mathbf Z_p)$ in coset notation. Perturbing $Z$ by $p^{Kd}\mathbf Z_p$ changes it by at most that ideal. Thus all primes give divisibility by $p^{2rd}$, and those away from $b$ give exact order. Equality at $K=2r$ is not justified by this argument. Apply [Round 1 §1](../001/Result.md) **once** with the fixed exceptional set enlarged by $2,3$ and all primes dividing $b$. The stripped product $B'$ eventually exceeds $H^{1/2}$ and divides $B$. This ensures a prime of exact order and rules out zero, even if some other local evaluations vanish. The fixed-place theorem applies in either ordering by symmetry.

Each monomial of $v^wF$ is integral upon substitution. From $0<L<H$ one gets $|vZ|\le5T$, $|v^2 C|\le T^2$, $|v^3 D|\le2T^3$. One may take $C_F=\sum |f_{kij}|5^k2^j$ for coefficients of $Z^k C^i D^j$. Consequently
$$
H^r < (B')^{2r} \le B^{2r} \le |v^w F(Z,C,D)|\le C_F H^{Aw}
$$
under the height cap. This is impossible eventually since $r\ge m>Aw$. For $0<u<H$ take $A=P+1$ to obtain $v>H^P$ for every fixed $P>0$ beyond its own cutoff. No simultaneous cutoff in $P$ follows.

## Finite adversarial check

I generated the first $(N+1)^2$ coefficients of the displayed rectangular monomials by truncated convolution of the three divisor-sum expansions, then performed modular elimination at the prime 1000003. For $N=1,2,3,4,5,6$ the square matrices had ranks $4,9,16,25,36,49$ respectively. This proves $r=m$ for these six rectangles over the rationals. General equality is unnecessary and untested. The capped check ran in memory and produced no files.
