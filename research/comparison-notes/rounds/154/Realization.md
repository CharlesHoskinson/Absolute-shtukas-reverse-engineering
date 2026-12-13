# Which denominators realize a small Hodge lift?

[Round 051](../051/Result.md) restricts the denominators on a rational curve with one incompatible point. The converse gives a way to test the coefficient-one inequality on an entire family. This is a proposed deduction pending review.

## From a single admissible parameter to a progression

Use the one-point chart of round 051 over the rationals. Move the incompatible parameter to infinity and permute vertices for the algebra so that
$$
 T=A/C,\qquad P=U/C,\qquad A+B=C,\qquad
 \deg A=\deg B=d,\quad \deg C=d-m<d.
$$
Assume the polynomial divisibilities of [round 053](../053/Result.md) and $(U/A)(\infty)=d/m$. In particular $U$ has degree $d$. Assume there is one finite rational parameter with nonzero gaps satisfying the primitive high-dyadic grid. Return to the original vertex order for the real shape and size.

Define $E$ to consist of odd primes dividing the numerator of $d/m$ in lowest terms, together with two if $v_2(d/m)\ge3$. Suppose $E$ is nonempty. There exist fixed positive integers $b_0,M$, both coprime to all primes in $E$, such that for **every**
$$
 b=b_0\prod_{p\in E}p^{n_p}
$$
with all exponents sufficiently large, a residue class of $a$ modulo $M\prod_{p\in E}p$ gives reduced parameters $a/b$ satisfying the grid whenever the original real gaps have the required signs and the lift is interior.

To see this, homogenize the four entries to degree $d$ and clear coefficients together. At a prime divide by the local gcd of the first two gap entries. This normalization differs from global primitive normalization only by a unit. Outside a fixed finite set containing two and $E$, the resultant of the first two forms is a unit. For a unit denominator the three gap collisions force respectively $U,U-A$ to vanish on $A=0$, $C-U,U-A$ on $B=0$, and $U,C-U$ on $C=0$, modulo the prime. This follows by clearing the fixed radical divisibilities. Thus all local tests hold there.

At a prime of $E$, take $a$ a unit. As the denominator valuation grows, $C/A$ tends to zero and $U/A$ tends to $d/m$. The normalized $A$ is a unit, the gap $C$ becomes arbitrarily deep and the lift meets precisely the required collision congruence, including divisibility by eight at two. Conversely outside $E$ arbitrarily deep denominators fail this test. At good primes with $d/m$ a unit and leading coefficients units, even one denominator factor fails. Hence all admissible denominators have bounded part outside $E$, as in round 051.

Include the seed denominator primes in the finite set. At each remaining bad prime outside $E$ keep the seed denominator valuation, forming $b_0$. Require $a$ sufficiently close locally to the seed parameter times $b$. These are congruences on integral numerators because the valuations were preserved. Their precisions can be chosen independently of $b$. The normalized gap valuations at the seed are finite, so integrality and collision congruences persist by continuity, including the distinction between dyadic depth four and higher depth. Preserve the numerator unit whenever the denominator has positive valuation. The Chinese remainder theorem now gives the stated class. Permutations preserve the tests since they permute endpoint differences up to signs.

## The number of lifts near a zero

Fix an interior real zero $\alpha$ of order $r$ of $f(t(x))-z(x)$ in the original coordinates. In a small neighborhood we have $H\asymp b^d$ by the resultant bound and $S_{\rm lift}\asymp |x-\alpha|^r$ by analyticity. In every progression above one can choose $1\le |a-b\alpha|\ll1$. This realizes
$$
 S_{\rm lift}\asymp b^{-r}\asymp H^{-r/d}.
$$

More precisely, let $h=|E|$. For fixed $K>0$ and $0<\kappa<r/d$, the number of distinct specified triples in this neighborhood with $H\le X$ and $S_{\rm lift}\le K H^{-\kappa}$ is
$$
 \asymp X^{1/d-\kappa/r}(\log X)^{h-1}.
$$
Indeed the interval for $a$ has length comparable to $b^{1-d\kappa/r}$, and the progression has bounded step. In a fixed sufficiently wide multiplicative band ending at a small constant times $X^{1/d}$ there are order $(\log X)^{h-1}$ such denominators. Choose the first $h-1$ exponents freely up to a sufficiently small multiple of $\log X$ and adjust the last one. For the upper bound each dyadic band has at most this many by the same last-exponent argument and the bounded outside part. Sum geometrically. Fibers have size at most $d$.

At $\kappa=r/d$ the upper bound is $O((\log X)^h)$ and is attained in order for sufficiently large fixed $K$ by taking all exponents in a box. This gives no lower bound on the minimum by itself.

## A conductor test on the realized sequences

Use the [coefficient-one question](../122/Radical.md). Write $s$ for the log minimum and $N$ for the conductor. Along any sequence above with $1\le |a-b\alpha|\ll1$, the following are equivalent with errors measured as $b\to\infty$.

* $s+\max(0,\log N-2h_F)\ge-o(\log b)$.
* $\log N\ge(d+r)\log b-o(\log b)$.

Indeed $2h_F=d\log b+O(1)$ on the compact shape interval and $s\le-r\log b+O(1)$. The first inequality therefore forces the second. Conversely the second makes the [grid step](../059/Hodge.md) $4N$ much larger than $H$, so the displayed lift uniquely minimizes and $s=-r\log b+O(1)$. This proves the reverse implication.

Let $D$ be the sum of the degrees of the three affine squarefree gap parts. Their homogenized product at $(a,b)$ has absolute value comparable to $b^D$ because no gap vanishes at $\alpha$. Up to fixed factors its radical equals $N$ by the resultant bound, fixed denominator support and bounded dyadic correction. Hence $D<d+r$ would refute coefficient one. For $D=d+r$ the test is exactly that the value divided by its radical be $b^{o(1)}$. At algebraic zeros round 053 gives $D\ge d+r$ via the Wronskian. A transcendental double zero with $D=d+1$ would therefore be particularly significant. Existence of such a zero is open here.

## Cubic example

In the [IR30 family](../050/Result.md) take $b=3^n$, $a$ prime to three with $a\equiv b-16\pmod{32}$ and $|a|<b$. Set $V=(b-a)/2$, $W=(b+a)/2$, $J=V^2-VW+W^2$. Then
$$
 L=W^3,\quad R=V^3,\quad H=bJ,\quad u=WJ,\quad L-u=VWa.
$$
The factors $V,W$ are coprime, $8\mid V$ and $3\mid J$, giving the grid directly. At $a/b=0$ the shape and lift have derivatives $3/2$ and $1/2$. Since $f'(1/2)>1/2$, the zero is simple. Thus the count near the midpoint is of order $X^{1/3-\kappa}$ below the threshold and of order $\log X$ at the threshold for large $K$. Here $D=4$. The [finite checks](check.py) also test a forbidden denominator prime. [Lean](../../formal/ContactCost.lean) checks only the integer comparison underlying the positive-part argument.
