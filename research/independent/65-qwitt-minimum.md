# IR63 — Exact minima, torsion units and direct line comparisons in the q-Witt tower

**F0.7, F0.7a, BN-01, BN-02.** We retain the global q-Witt lattices and Parseval metric of [the slope note](64-qwitt-slopes.md) and [the simultaneous bound](64a-qwitt-simultaneous.md). The present estimate is for individual lines. The proof uses the actual Frobenius incidence at neighboring divisors of the level, including the missing components of a vector. It gives the exact first minimum without marks and a classification of all vectors attaining it. It also gives the exact norm obstruction of [Chapter 34](../../manuscript/34-trace-norm-obstruction.md) for a direct map from the new dual in the specified cases. Independent review is pending.

## 1. Statement

Let $F$ be any number field of degree $d$, $N\ge1$ a level, and $\Gamma$ a nonzero integral ideal in $F$. Put $R=d^{-1}\log\mathrm N\Gamma$, $\epsilon_v=\operatorname{ord}_v(\Gamma)$ and

$$
\theta_p=\frac1d\sum_{v\mid p} f_v\min(e_v,(p-1)\epsilon_v),\qquad
 B_N=\prod_{p\mid N}
       \min\left(1,\sqrt{1-1/p}\ p^{(1-\theta_p)/p}\right).
$$

Here $0\le\theta_p\le1$. In this note $B_N$ denotes a product. Use $\lambda_1$ for the least nonzero Euclidean length in an integral lattice over $\mathbf Z$.

**Theorem 1.** With the actual marked ideal $\mathscr J_N$ of rank $dN$,

$$
\lambda_1(\mathscr J_N)\ge\sqrt d\, e^R B_N,           \tag{1}
$$

where

$$
-\log B_N\le\frac12\sum_{p\mid N}\theta_p\log\frac p{p-1}
         \le\frac12\log\log(3+\delta_F+R)+O(1).                   \tag{2}
$$

In particular

$$
\lambda_1(\mathscr M_N)=\sqrt d
 \quad\text{for every }F,N,
 \qquad
 \lambda_1(\mathscr J_N)=g\prod_{p\mid\gcd(g,N)}\sqrt{1-1/p}
 \quad\text{if } F=\mathbf Q,\ \Gamma=(g).                        \tag{3}
$$

The second equality allows any positive integer $g$. Section 11 computes all Euclidean successive minima of both lattices for the rational field. The logarithmic order in (2) is attained for $F=\mathbf Q$ and $N=g=\prod_{p\le x}p$ by Mertens' product theorem and the prime number theorem.

For an ordinary finite scalar extension $E/\mathbf Q$, put $d_0=\min_i[K_i:E]$ where $F\otimes_{\mathbf Q}E=\prod_i K_i$. In particular $d_0\ge\max(1,d/[E:\mathbf Q])$. Any line $L$ in $\mathscr J_N\otimes E$ with the induced lattices and metrics satisfies

$$
-\widehat{\deg}L\ge R+\log B_N
                       +\tfrac12\log d_0.    \tag{4}
$$

The slope bound of the simultaneous note remains available for large extensions.

Write $\mu(F)$ for the roots of unity of $F$. Define $\tau_N(u)$ by its component at a primitive $m$-th root, $m\mid N$, to be $u^{N/m}$. For $u\in\mathcal O_F$ this belongs to $\mathscr M_N$. Indeed at $p^j\parallel N$ and a fixed prime-to-$p$ conductor $n\mid N/p^j$, the $p$-layers are the local Teichmüller lift of $u^{N/(p^j n)}$.

**Theorem 2.** All shortest vectors of $\mathscr M_N$ having full primitive support are

$$
\pm q^a\tau_N(u),\qquad u\in\mu(F).           \tag{5}
$$

They are exactly the torsion units of the order. All shortest vectors, including those with missing components, are obtained from (5) by multiplying by any subset of the following factors whenever they exist, with at most one factor for each prime.

* If $3\mid N$ and $\rho\in F$ is a primitive third root of unity, use $1-\tau_N(\rho)q^{N/3}$.
* If $4\mid N$ and $i\in F$ satisfies $i^2=-1$, use $1-\tau_N(i)q^{N/4}$.
* If $N=2n$ with $n$ odd and $b\in F$ satisfies $b^2/2\in\mu(F)$, use the factor whose odd primitive components vanish and whose components at $2t$, $t\mid n$, are

$$
z_{2t}=\chi_2(n/t)\frac{b^{n/t}}{2^{(n/t-1)/2}},
           \qquad \chi_2(h)=(-1)^{(h^2-1)/8}\quad(h\text{ odd}).     \tag{6}
$$

For instance $F=\mathbf Q(\sqrt2)$ and $N=2$ give the vector with zero component at $1$ and value $\sqrt2$ at $-1$. The first two exceptional factors can also vanish at some embeddings of a present primitive component. This is possible because $F\otimes_{\mathbf Q}\mathbf Q(\zeta_m)$ need not be a field. We account for these zeros using coefficient differences in §3.

## 2. A missing neighbor forces divisibility

Write $z_m$ for the primitive component of $z\in\mathscr J_N$ in $\Gamma\otimes O_m$ and $S=\{m\mid N:z_m\ne0\}$. This is support on whole rational cyclotomic components. For $p^j\parallel N$ and $m=p^r n\in S$, let $u_p(m)$ be the number of consecutive missing higher components in

$$
p^{r+1}n,\ p^{r+2}n,\ldots,p^j n
$$

before the first present one, or the full number $j-r$ if all are missing. Let $l_p(m)=1$ when $r>0$ and $m/p\notin S$, and zero otherwise.

At any $p$-adic embedding choosing a place $v$ on $F$ and a primitive $m$-th root $\zeta$ for $q$, with valuation normalized by $v_p(p)=1$, one has

$$
v_p\big(z_m(\zeta)\big)\ge
 \frac{\epsilon_v}{e_v}+u_p(m)
       +l_p(m)\left(\frac{1+\epsilon_v/e_v}{p}
                                   -\frac{\epsilon_v}{e_v}\right)_+ .
                                                                    \tag{7}
$$

As usual a zero value has infinite valuation. The same holds for a vector integral locally after ordinary scalar extension, with support defined by the nonzero full components over the extension.

Indeed use the primitive $n$ factor of the prime-to-$p$ group ring and project to level $r+u_p(m)$. The missing highest layers, by the strict $V_p$ sequence, allow division by $p^{u_p(m)}$ on all remaining layers, leaving an element at level $r$ in the same marked ideal. If $l_p(m)=1$ its next lower layer vanishes. For a top lift consisting of terms $q^a\tau_r(y)$ the $p$-th power of the top value agrees modulo $p\Gamma_v$ with the next value at the $p$-th power of the root. This follows by binomial expansion and the Teichmüller ghosts. Lower $V_p$ terms contribute multiples of $p\Gamma_v$ at that next layer. With an auxiliary $n$-factor, write its coefficients as polynomials with $\mathbf Z_p$ coefficients in the prime-to-$p$ root of unity. Raising the root to the $p$-th power on that factor just permutes the primitive $n$ roots. Equivalently the next value is taken at the $p$-th powers of both root coordinates. Its vanishing forces valuation at least $(1+\epsilon_v/e_v)/p$ on the divided top. This proves (7).

After scalar extension, write a local integral element in a $\mathbf Z_p$-basis of the extending integer ring. Vanishing of a whole component in the tensor product implies its vanishing in each coefficient, by linear independence over $\mathbf Q_p$. Apply (7) to each coefficient. The chosen basis consists of integral elements, so summation preserves the bound. This avoids applying a Frobenius congruence with arbitrary extended scalars.

## 3. The primitive norm with local conditions

For a line represented by a nonzero $z$ over $E$, let $\mathfrak a=\{a\in E:az\in\mathscr J_N\otimes\mathcal O_E\}$. Put $h=[E:\mathbf Q]$ and $a_0=h^{-1}\log\mathrm N\mathfrak a$. For a rational integral vector one may take $\mathfrak a=\mathbf Z$ even when the vector is not primitive. At a finite place of $E$ multiply $z$ by a local generator of $\mathfrak a$ before imposing local conditions. At an infinite embedding $\nu$ of $E$, let $S_{m,\nu}(z_m)$ be the sum of squares over the field embeddings and primitive $m$-th roots, without normalization. Put

$$
C_p=\min\left(\frac p{p-1},p^{2(1-\theta_p)/p}\right).
$$

**Lemma 1.** At a present component $m$ one has

$$
\left(\prod_{\nu} S_{m,\nu}(z_m)\right)^{1/h}
 \ge d_0 e^{2(R-a_0)}\varphi(m)
              \prod_{p\mid N}p^{2u_p(m)} C_p^{l_p(m)}.             \tag{8}
$$

**Proof.** By the actual $V_p$ argument in §2 the divisions by the rational factors $p^{u_p(m)}$ are integral in the primitive coefficient lattice at $p$ and leave the valuation gains due to $l_p(m)$. They are units at all other primes. Divide them out for now. Thus we work in $\Gamma\otimes O_m$ after local scaling, with an additional condition at every prime selected by $l_p(m)=1$. This condition on every value is the extra summand in (7). Its mean over the $d$ embeddings of $F$ at $p$ is

$$
\frac1d\sum_{v\mid p}e_v f_v
      \left(\frac{1+\epsilon_v/e_v}{p}-\frac{\epsilon_v}{e_v}\right)_+
                   =\frac{1-\theta_p}{p}.                        \tag{9}
$$

We prove the estimate for such primitive elements by removing one prime from the conductor at a time. Additional valuation conditions at primes already removed will still apply to all values. At $m=1$ the vector is in $F\otimes E$. A nonzero vector has at least $d_0$ nonzero entries at the embeddings of $F$ for any fixed embedding of $E$. Indeed every nonzero field factor $K_i$ contributes $[K_i:E]$ of them. Each $K_i$ contains a copy of $F$, so its degree over $E$ is at least $d/h$. For any one nonzero entry the product formula in a common normal field gives a logarithmic mean at infinity of at least

$$
R-a_0+\sum_{p\ \mathrm{selected}}\frac{1-\theta_p}{p}\log p .
$$

Here each field embedding runs through all places over $p$ with proportions $e_v f_v/d$, giving (9), while the finite local scalings contribute $-a_0$. Conjugating all entries together permutes the field embeddings. The geometric mean of the sums of squared absolute values is at least the sum of the corresponding geometric means, by Hölder's inequality. This proves the claimed base bound, even with the uncapped factors $p^{2(1-\theta_p)/p}$ at all remaining selected primes.

For the induction let $m=p^r n$ with $p\nmid n$ and $r>0$. Write the primitive element as

$$
\sum_{a=0}^{p^{r-1}-1}\sum_{b=0}^{p-1}
         c_{a,b} q_p^{a+b p^{r-1}},\qquad c_{a,p-1}=0
$$

in the primitive $p^r$ factor. The coefficients lie in the $n$ factor and are integral there after local scaling, in the indicated field ideal, by the power basis. Conditions at primes $l\ne p$ pass to every coefficient and every coefficient difference. In fact extraction of the coefficients at $l$ uses the trace-dual power basis of $O_{p^r}$, integral at $l$ since the discriminant has no $l$-part. The sum in this trace involves only the primitive $p^r$ roots, leaving the field embedding fixed. At each $\nu$ the exact norm identity is

$$
S_{m,\nu}=p^{r-1}\sum_a\sum_{b<c}
                     S_{n,\nu}(c_{a,b}-c_{a,c}).                  \tag{10}
$$

This follows by summing the primitive conjugates. Distinct $a$ are orthogonal. Within one $a$ the diagonal Gram entry is $p^{r-1}(p-1)$ and the off-diagonal entry is $-p^{r-1}$.

There are at least $p-1$ nonzero differences. If there are at least $p$, induction on each difference and Hölder's inequality give a factor at least $p/(p-1)$ beyond $\varphi(p^r)$, enough for $C_p$ even if the condition at $p$ is discarded. If there are exactly $p-1$, only one $a$ occurs and all but one of its $p$ coefficients agree. This follows by counting the unordered unequal pairs in a nonconstant list of length $p$. Using $\sum_{b=0}^{p-1}q_p^{bp^{r-1}}=0$, the element is a single monomial times one coefficient difference. The valuation condition at $p$, if present, now holds also for the difference and can be retained as a condition outside the smaller conductor. Its uncapped payment at the base is at least $C_p$. This proves the induction. Restoring the rational factors gives (8). $\square$

The proof treats possible common subfields of $F$ and $\mathbf Q(\zeta_m)$ without a linear disjointness assumption. Simply counting all $d\varphi(m)$ entries as nonzero for rational vectors would fail.

## 4. A product inequality for the support

On the divisor set of $N$ put the product probability weights $\varphi(m)/N$. For every nonempty $S$,

$$
\sum_{m\in S}\frac{\varphi(m)}N
             \prod_{p\mid N}p^{2u_p(m)} C_p^{l_p(m)}
       \ge \prod_{p\mid N}(1-1/p)C_p=B_N^2 .                      \tag{11}
$$

To see this first fix all exponents except that at $p$ and consider one nonempty fiber of the support. Its probability weights in this coordinate are $\varphi(p^r)/p^j$. If its largest exponent $r$ is below $j$, the single term at $r$ with its factor $p^{2(j-r)}$ is at least one, since it is $p^j$ for $r=0$ and $(1-1/p)p^{j-r}$ otherwise. If the largest exponent is $j$, let $b,\ldots,j$ be the maximal consecutive run ending there. When $b=0$ the sum is one. When $b>0$, summing only this run with the extra factor $C_p$ at $b$ gives

$$
1-p^{b-1-j}+(p-1)p^{b-1-j}(C_p-1)\ge (1-1/p)C_p
$$

because $1\le C_p\le p/(p-1)$. This proves the one-coordinate bound.

When projecting $S$ away from a coordinate, each other coordinate's fiber at a surviving tuple can only enlarge. Its factors $u_l$ and $l_l$ can only decrease. Thus we may replace all the other factors inside the sum by their values on the projection, take the proven bound in the forgotten coordinate and repeat. This proves (11).

Apply Hölder's inequality across the components in (2) of the slope note, then use (8) and (11). The result is

$$
\left(\prod_\nu\|z\|_{N,\nu}^2\right)^{1/h}
                \ge d_0 e^{2(R-a_0)} B_N^2 .
$$

This is (1) for rational integral vectors and (4) for a line since $-\widehat{\deg}L=a_0+h^{-1}\sum_\nu\log\|z\|_{N,\nu}$.

To check (2), $\log p/p\ge\tfrac12\log(p/(p-1))$ for every prime. There is equality at two and strict inequality for larger primes by $\log(1+t)\le t$. It follows that the loss per prime is at most $\theta_p\log(p/(p-1))/2$. Also $\sum_p\theta_p\log p\le\delta_F+R$, by $\min(e_v,(p-1)\epsilon_v)\le e_v-1+\epsilon_v$. Split at $3+\delta_F+R$, using Mertens' product theorem below and $\log(p/(p-1))\le1/(p-1)$ above. For no marks the vector $1$ realizes (3). For $F=\mathbf Q$ take the vector equal to $g$ on the components with $v_p(m)=v_p(N)$ for every $p\mid\gcd(g,N)$, and zero elsewhere. At those primes the marked ideal splits by §6 of the slope note. At any remaining prime the symbol restriction is on prime-to-that-prime components, which split integrally, and the constant is integral in the required ideal. The squared length is $g^2\prod_{p\mid\gcd(g,N)}(1-1/p)$. This proves Theorem 1.

## 5. Equality and the shape of the support

Assume now $\Gamma=\mathcal O_F$, $E=\mathbf Q$ and $z$ is a shortest integral vector. Then $C_p=p/(p-1)$ and equality holds throughout (8) and (11). We first isolate the restrictions from the support.

In the one-coordinate argument a nonempty fiber cannot have largest exponent below $j$. For odd $p$ this gives a strict excess already at the top. For $p=2$ the only possible equality from that term would be $r=j-1\ge1$, but either the previous exponent is present or the factor at $r$ is $C_2>1$. Both give strict excess. Every nonempty fiber must then be a consecutive run ending at $j$, since the run alone contributes one in (11). Moreover the support is a product of its projections on single coordinates. Indeed keep a chosen coordinate to the last step of the projection argument. For every present tuple, equality forces its factor in that coordinate to be exactly the factor on the one-coordinate projection. Otherwise a strict decrease occurs in a sum of positive terms. If a fiber had a larger starting exponent than the projection, the factor there would change from $C_p$ to one. Hence all nonempty fibers in that coordinate coincide with the projection, as claimed.

Suppose a coordinate starts at $b>0$. Consider a component with this exponent and any fixed set of present exponents at the other primes. Its values all have valuation at least $1/p$ by (7). If $b<j$ the component with exponent $b+1$ has no additional condition at $p$. Reduce that higher component by the induction in §3, removing the $p$ factor first. Equality forces exactly $p-1$ nonzero differences, hence a single $q_p$-monomial times a coefficient, as no $p$ gain was required. At least one value of that coefficient is a $p$-adic unit. To see this, if all values have positive valuation at $p$, trace-dual extraction at the other primes preserves positive valuation at $p$. A nonzero field coefficient at the end of the induction would pay a strictly positive additional logarithmic norm at $p$ by the product formula. This is impossible in equality. The adjacent congruence in §2 now contradicts positive valuation on the component at $b$. Thus every prime either has full support in its coordinate or occurs only at the highest exponent. Call the latter primes exceptional for $z$.

In the primitive norm induction at an exceptional $p$, equality with just $p-1$ nonzero differences is impossible for $p>2$ because $p^{2/p}>p/(p-1)$. Hence for such $p$ there must be exactly $p$ nonzero differences. For $p\ge5$ a nonconstant list of length $p$ with more than $p-1$ unequal pairs has at least $2(p-2)>p$. Two nonconstant lists would give at least $2(p-1)>p$. Thus only $2,3$ can be exceptional. For $p=3$ there is exactly one list with all three coefficients distinct, so up to a monomial the element in this direction is

$$
c+d' q_3^{3^{r-1}},
$$

where $c,d',c-d'$ all attain equality in the smaller norm problem. For $p=2$ the alternatives are one or two nonzero power-basis coefficients.

## 6. Classification of the primitive top

In $z_N$ every nonexceptional prime can be removed as a monomial by (10). Coefficients and their differences after removing a prime retain the required incidence at each other prime. Indeed at the other prime the removed cyclotomic factor is a separate integral tensor factor, and coefficient extraction is linear on this factor. If a lower layer was absent it remains absent. Thus we can work on the exceptional factors alone with the true adjacent incidence. At the end an overall monomial in the separate root coordinates is a power of $q$ by the Chinese remainder theorem.

If no factors remain, the element is a unit with all conjugates of absolute value one, hence a root of unity by Kronecker's theorem. For an exceptional $3$ alone, the three coefficients $c,d',c-d'$ above are roots of unity. Hence $d'/c$ is a primitive sixth root, since the two unit values differ by a unit value. The element is, up to a root of unity and a monomial, $1-\rho q_3^{3^{r-1}}$ for a primitive cube root $\rho\in F$.

Suppose $2$ is exceptional with exponent $j$. Retain also the exceptional $3$ component, if any, of exponent $l$. Denote its integer ring factor by $O_{3^l}$, allowing $l=0$. Remove the $2$ factor first in the norm induction.

**One nonzero coefficient at two.** This coefficient $c$ has all $2$-adic values of valuation at least $1/2$. When $l=0$ equality gives $\sum_\sigma|\sigma c|^2=2d$. Thus $c^2/2$ is integral and all its conjugates have modulus one by the product formula and the equality condition in the arithmetic-geometric mean, so $c^2/2\in\mu(F)$. If $l>0$, write $c$ up to a monomial as $y+z' q_3^{3^{l-1}}$. The coefficients $y,z',y-z'$ have the same $2$-adic lower bound by unramified coefficient extraction. Their squared norms are each $2d$ by equality. Their squares divided by two are therefore roots of unity. The ratio $z'/y$ is again a primitive sixth root by absolute values. In either case we have the stated top factor with a scalar $b$ such that $b^2/2\in\mu(F)$.

This alternative forces $j=1$. Indeed the vanishing lower $2$-layer forces $\tau_{j-1}(b^2)\in2W_{j-1}(\mathcal O_{F_v})$ for each $v\mid2$ by the actual top incidence of §4 in the simultaneous note. Here one can remove the total monomial and use the coefficient of $1$ in the $3$-factor when it is present. The valuations $v_2(b^2)=1$ are insufficient at $j>1$ by [QE Lemma 2](57-qwitt-euler.md).

**Two nonzero coefficients at two.** We have $j\ge2$ and up to a monomial the top is $c+q_2^w d'$ with $0<w<2^{j-1}$. Each of $c,d'$ is a root of unity for $l=0$, or one of the minimal $3$-factor elements computed above for $l>0$. Project the zero adjacent incidence to its highest remaining $2$-layer modulo two. In the $3$-factor let $c^{[2]},d'^{[2]}$ mean squaring the field coefficients in a power-basis expansion modulo two, leaving the root variable fixed. Then

$$
c^{[2]}+q_2^w d'^{[2]}=0
           \quad\bmod (2,\Phi_{2^{j-1}}(q_2)).
$$

The two coefficients are nonzero there by their displayed monomial or binomial forms. Since $\Phi_{2^{j-1}}=1+q_2^{2^{j-2}}$, the free power basis forces $w=2^{j-2}$ and $c^{[2]}=d'^{[2]}$ modulo two. Applying the automorphism $q_3\mapsto q_3^2$ gives $c^2\equiv d'^2\bmod2$.

We justify that $d'=\lambda c$ for some $\lambda\in F$ with $\lambda^4=1$. At every embedding a nonzero value of $c$ or $d'$ is a $2$-adic unit, since the non-monomial factors can have only the prime three in their norm. Thus their zero sets agree. If $l>0$, express each up to a monomial and a scalar as $1-\rho q_3^{3^{l-1}}$. Equality of zero sets forces the same $\rho$. The ratio on the nonzero set is therefore a root of unity times a monomial. Its square is congruent to one modulo two. A root of unity with this congruence on its square has order dividing four, by the valuation of $1-\zeta_{2^t}$ and injectivity of prime-to-two roots on reduction. At fixed field embedding the allowed primitive $3^l$ roots have a fixed value of their $3^{l-1}$-st power and range over its whole fiber. Ratios between the monomial values are both of odd order and of order dividing four. Hence the monomial is constant on this fiber, with exponent divisible by $3^{l-1}$. Its value there is a power of the fixed cube root in $F$. This proves the assertion, including $l=0$ where the ratio was already a field root.

If $\lambda=\pm1$ the full adjacent incidence is nonzero. Indeed multiplying the lift of $c$ after coefficientwise squaring by $1+q_2^{2^{j-2}}=\Phi_{2^{j-1}}$ gives $V_2$ of the lift with fourth powers, nonzero modulo two by strictness of $V_2$ and the nonzero coefficient of a field root of unity. In the binomial case first remove its monomial and use the independent powers $1,q_3^{3^{l-1}}$. Therefore $\lambda^2=-1$, as in the stated exceptional factor at four.

Under the identification of the separate root coordinates with $q$, the primitive third and fourth root monomials used in this calculation can differ from $q^{N/3}$ or $q^{N/4}$ by inversion. Inverting the third-root variable replaces $\rho$ by its inverse up to a root and a monomial. Inverting the fourth-root variable replaces $i$ by $-i$. Thus the computed primitive top is the top of a vector of the form asserted in Theorem 2.

## 7. Existence of the exceptional vectors and uniqueness below the top

The factors at three and four are in $\mathscr M_N$ by the ring operations and the Teichmüller construction. The factor at three vanishes identically on a component exactly when $3\mid N/m$. Indeed then both $\rho^{N/m}$ and $q^{N/3}$ equal one. On the other components the factor has values zero and values of modulus $\sqrt3$, each on half the primitive roots at fixed field embedding. Its average squared modulus there is $3/2$. The factor at four similarly vanishes identically when $2\mid N/m$. If $N/m$ is twice an odd integer then both $i^{N/m}$ and $q^{N/4}$ equal $-1$. If $4\mid N/m$ both equal one. On the remaining components its average squared modulus is two, from zero and values of modulus two.

For the factor (6) put $u=b^2/2\in\mu(F)$, so $b$ is integral. Its nonzero coefficients have the form $\chi_2(h)b u^{(h-1)/2}$ and have modulus $\sqrt2$ at every infinite embedding. At two the primitive top coefficients square into $2\mathcal O_F$, so the zero lower components are integral by the first incidence map. At any odd $p^j\parallel N$ and a fixed prime-to-$p$ component with even conductor, write $y$ for its value at the highest $p$ exponent. At $k$ levels below that exponent the value is

$$
a_k y^{p^k},\qquad
          a_k=\chi_2(p)^k 2^{-(p^k-1)/2}\in\mathbf Z_p^\times .
$$

Here $\chi_2$ is multiplicative by its defining formula. One has $a_k\equiv a_{k-1}\pmod{p^k}$ since the ratio is $(\chi_2(p)2^{-(p-1)/2})^{p^{k-1}}$, using the supplementary law for two and binomial expansion. A sequence of scalar values with these congruences lies in the ordinary group ring $R_{p^j}\otimes\mathbf Z_p$. Indeed start with $a_0$ and add $V_p^k$ of the constant $(a_k-a_{k-1})/p^k$ at level $j-k$. Multiplying this element by $\tau_j(y)$ proves integrality. Odd prime-to-$p$ conductors have zero values throughout. This verifies all required places for (6).

Multiplication of these factors is allowed because $\mathscr M_N$ is an order. At a fixed field embedding the roots in distinct prime coordinates are independently distributed. Each exceptional $p$ retains the proportion $1-1/p$ of the roots and on it contributes mean square $p/(p-1)$. The factors (5) have absolute value one. Therefore the proposed vectors have squared length $d$ and precisely the asserted primitive support.

Finally suppose a shortest vector $z$ and the proposed vector $z'$ agree in the primitive top. Their common support is fixed by the exceptional primes. On every present component each has squared norm

$$
d\varphi(m) C,\qquad
               C=\prod_{p\ \mathrm{exceptional}}p/(p-1)\le3
$$

by equality in (8) and the calculation just given. Every nonzero integral element of $\mathcal O_F\otimes O_m$ has squared norm at least $d\varphi(m)$, by (10) iterated without local conditions.

First move down in the $2$ direction if two is not exceptional and $2\mid N$. The difference at $N/2$ is divisible by two in the integral primitive lattice, by the strict $V_2$ sequence at the fixed prime-to-two conductor. The half-sum and half-difference are therefore integral. The sum of their squared norms is $d\varphi(N/2) C$ by the parallelogram identity. Here $C\le3/2$ since two is not exceptional, so one of these two integral vectors must vanish. If the sign at $N/2$ must be changed, replace the factor $\pm q^a\tau_N(u)$ of $z'$ by $\mp q^a\tau_N(-u)$. This preserves the primitive top and changes the sign at $N/2$. At each subsequent step along this direction the difference is divisible by at least four, since the higher components all agree. Its norm is at most $2\sqrt{C d\varphi(m)}<4\sqrt{d\varphi(m)}$, forcing equality.

Now move down successively in all nonexceptional odd directions. Agreement at a component implies divisibility by $p$ of the difference at the next lower one when descending from the highest layer, and inductively divisibility at least as strong thereafter. For $p\ge5$ one has $2\sqrt C<p$. For $p=3$ nonexceptional one has $C\le2$, so the same strict inequality holds. The norm bound again forces equality. Processing one prime at a time and all already processed exponents reaches every present component. This proves exhaustiveness. The vectors in (5) are torsion units. Conversely a torsion unit has all values of modulus one, so it is a shortest vector with full support. This proves Theorem 2.

## 8. Cost of direct line comparisons

For a Hermitian line $T$ over $\mathbf Z$, let $t$ be a primitive generator. The perfect scalar trace pairing at level $N$, isometric at infinity, identifies every integral map $\mathscr D_N\to T$ with $z\mapsto [z,y]_N t$ for a unique $y\in\mathscr J_N$. Consequently

$$
\min_{0\ne\psi:\mathscr D_N\to T\ \mathrm{integral}}
             \log\|\psi\|_\infty
        =-\widehat{\deg}T+\log\lambda_1(\mathscr J_N).             \tag{12}
$$

This is also the infimum of the signed sum of all local log operator norms on nonzero rational maps. Indeed scaling to a primitive integral functional leaves that sum unchanged and makes every finite operator norm one. A shortest vector is primitive. Thus (1) gives a uniform lower bound, (3) gives two exact formulas and Theorem 2 classifies the minimizers without marks.

For example, for $F=\mathbf Q$ and marked ideal $(g)$ the cost in (12) is

$$
-\widehat{\deg}T+\log g+
                    \tfrac12\sum_{p\mid\gcd(g,N)}\log(1-1/p).
$$

Unmarked levels incur no growth with the rank. Even when the marked primes are included, their saving is at most doubly logarithmic in the normalized logarithmic base degree by (2). This prevents a deduction of a moving-point estimate by unrestricted minimization over linear comparisons alone. The result uses the normalized cyclotomic coefficient trace from the slope note throughout. The ordinary unnormalized algebra trace with a different metric in Chapter 34 gives different rank factors.

## 9. Number of shortest vectors

Let $I_3$ be one if the factor at three in Theorem 2 is available and zero otherwise. Let $I_2$ likewise indicate availability of the applicable factor at two. The exact number of shortest vectors of $\mathscr M_N$ is

$$
N|\mu(F)|\,(1+I_2/2)(1+2I_3/3).                        \tag{13}
$$

To see this, the group $T$ of (5) has order $N|\mu(F)|$. For odd $N$ the sign is absorbed into $u$ and the top monomials have distinct values as functions on all primitive roots and field embeddings. For even $N$ one has $\tau_N(-1)=q^{N/2}$. The only redundancy for a fixed sign is $(a,u)\sim(a+N/2,-u)$, by the primitive top. The signs remain distinct as sets of elements because $-1$ is not in the subgroup without the extra sign, seen by testing the top and the root $1$.

For a fixed choice of exceptional primes and of the orientations $\rho$ or $i$, Theorem 2 gives one orbit under $T$. In (6) replacing $b$ by another allowed value amounts to multiplying by $\tau_N(v)$ for a root of unity $v$, since the ratio of the two allowed $b$'s has square a root of unity. Different orientations have different zero sets in the primitive top. The orbit stabilizer has order the product of the selected numbers $r$, where $r=3$ for the factor at three, $r=4$ for the factor at four, and $r=2$ for (6). In fact for the first two factors $1-\tau_N(\omega)q^{N/r}$ the element $\tau_N(\omega^{-1})q^{N/r}$ acts identically on the nonzero support. There the two primitive $r$-th roots $\omega^{N/m}$ and $q^{N/r}$ must coincide. This stabilizing element has order $r$, as is also seen at the vanishing primitive entries. For (6) use $-q^{N/2}$. These stabilizers have coprime orders when two are selected.

For the converse, at a fixed field embedding the power $q^a$ of a stabilizer must be constant on the nonzero primitive roots. In each odd prime coordinate $p^j\parallel N$ the primitive exponents range over all units if unselected, forcing $p^j\mid a$. For selected three the units have one prescribed residue modulo three, forcing $3^{j-1}\mid a$. For two the condition is $2^{j-1}\mid a$, except for a selected factor at four when it is $2^{j-2}\mid a$. Thus there are at most the claimed number of possibilities for $a\bmod N$, with an extra factor two for even $N$ and unselected two. Each power determines the scalar at the top. For even $N$ the sign choice is balanced by the redundancy just noted. When two is unselected, the potential extra factor two disappears because $-q^{N/2}$ fixes the top but acts by minus one on the nonzero component at $N/2$. This proves the claimed stabilizer sizes. Counting both orientations for each of $r=3,4$ and one for $r=2$ gives (13).

## 10. A global integral basis and exact verification

For any integral basis $y_1,\ldots,y_d$ of $\Gamma$ over $\mathbf Z$, the following is an integral basis of the global marked ideal:

$$
V_{N/m}\,q^a\tau_m(y_i),
       \qquad m\mid N,\quad 0\le a<\varphi(m),\quad 1\le i\le d .  \tag{14}
$$

Here $V_{N/m}$ multiplies the components at conductors dividing $m$ by $N/m$ and appends zero elsewhere. Indeed the indicated Teichmüller lift at level $m$ belongs to the marked ideal by its local description, since all positive powers of $y_i$ stay in $\Gamma$. The successive $V_p$ maps preserve the lattices by the strict sequences in the slope note. In primitive coordinates (14) is block triangular with diagonal blocks $(N/m)I$. Its local index length in $\bigoplus_{m\mid N}\Gamma\otimes O_m$ at $p^j\parallel N$ is $d\sum_{m\mid N}\varphi(m)(j-v_p(m))$. The actual ideal has this same index by the strict filtration, including for marked coefficients. This proves equality.

Run `python3 -B computations/CP-IR63/check_minimum.py` at the repository root with [the standalone verifier](../../computations/CP-IR63/check_minimum.py). For $\Gamma=\mathcal O_F$ it builds the Gram matrix of (14) directly by summing the field inner products with integral Ramanujan sums at each primitive conductor. Multiplying the norm squared by $N$ clears the cyclotomic denominator. A positive triangular decomposition over the rationals and exact integer square roots then enumerate all nonzero lattice vectors of squared norm at most $d$. Their reconstructed primitive coordinate lists are compared with the vectors in Theorem 2, including both orientations and the mixed exceptional products. The enumeration uses no first-minimum assertion to prune equality cases.

With Python 3.12.14 the fields tested were $\mathbf Q$, the quadratic fields with radicand $-1,-2,-3,-7,2,3,5,13$, and $\mathbf Q(\zeta_8),\mathbf Q(\zeta_{12})$. Levels were $1,2,3,4,5,6,8,9,10,12,15,16,18,20,24$, stopping at $12$ for the last two fields. All 155 comparisons passed, covering 6264 vectors. There were 30 shortest vectors for $F=\mathbf Q(\sqrt{-3})$, $N=3$, and 360 for $F=\mathbf Q(\zeta_{12})$, $N=12$. These computations are finite checks of the formula and implementation. The proofs above are uniform.

## 11. All successive minima over the rational field

For $F=\mathbf Q$ one can determine the entire sequence without a search. Let $\Gamma=(g)$, $g\ge1$. Decompose $N=A B$, where $A$ is the largest divisor of $N$ supported on the prime divisors of $g$, and $(A,B)=1$. Write $\omega(m)$ for the number of distinct prime divisors of $m$.

**Theorem 3.** In each of the following multisets, repeat the entry at $m$ exactly $B\varphi(m)$ times for $m\mid A$. In increasing order they are the squares of all Euclidean successive minima of the indicated lattices.

$$
\mathscr J_N:\quad \frac{g^2 A\varphi(m)}{m^2},
 \qquad
 \mathscr D_N:\quad \frac{m\,2^{\omega(m)}}{g^2 A}.                 \tag{15}
$$

In particular the shortest vectors on the dual have length $1/(g\sqrt A)$ and there are exactly $2B$ of them. On the ideal the number is $BA$ for even $A$ and $2BA$ for odd $A$.

**Proof.** By [IR62 §6](64-qwitt-slopes.md#6-integral-splitting-and-equality), all prime directions dividing $A$ split integrally. Those dividing $B$ use the ordinary group ring with orthonormal coefficients. Indeed the unmarked unramified comparison at the rational prime has trivial coefficient Frobenius. The local descriptions at primes outside $N$ impose just the ideal $(g)$ on that ring. Thus the orthogonal summands on the two sides are $B$ copies each of

$$
[g\sqrt A/m]\,O_m,\qquad [m/(g\sqrt A)]\,O_m^*
                   \qquad (m\mid A).
$$

Here the bracket scales the sum-of-squares norm and $O_m^*$ is the cyclotomic codifferent. Equivalently the ideal inside the unscaled primitive field at $m$ is $(g A/m)O_m$, with the Parseval factor $1/\sqrt A$.

The shortest vectors of $O_m$ are the roots of unity, of squared length $\varphi(m)$, by the norm and Kronecker's theorem. They span. To compute the dual, first take $m=p^r$ with $r>0$. Since $p^r O_{p^r}^*=(1-\zeta_p)O_{p^r}$, the lattice $O_{p^r}^*$ identifies with

$$
p^{-r/2}\left\{(x_i)_{i\bmod p^r}\in\mathbf Z^{p^r}:
                 \sum_{i\equiv t\bmod p^{r-1}}x_i=0
                         \ \text{for all }t\right\}.              \tag{16}
$$

Indeed send the integer array to $p^{-r}\sum_i x_i\zeta_{p^r}^i$. The displayed sum conditions kill the nonprimitive values of the polynomial. Parseval gives its squared norm $p^{-r}\sum_i x_i^2$. The differences of two basis vectors in a fiber span the zero-sum arrays and their images generate the claimed ideal. The first minimum is therefore attained precisely by single signed differences in one fiber.

For general $m$, take the tensor product of these identifications, using coprime conductors and trace duality. Before the scalar $m^{-1/2}$, this is the lattice of arrays with all the indicated line sums zero in each prime direction. One can see equality integrally by splitting each sum map with one coordinate in each fiber. A nonzero array has at least $2^{\omega(m)}$ nonzero entries. Slice along one prime. At least two slices are nonzero and each satisfies all remaining conditions. Equality in the squared norm requires exactly two opposite slices in one fiber, with each slice a shortest array. Induction therefore gives the signed products of elementary differences, of squared length $2^{\omega(m)}/m$ after rescaling. They span. The empty tensor at $m=1$ is $\mathbf Z$.

In an orthogonal sum with each summand spanned by shortest vectors, the successive minima are the sorted summand minima repeated with their dimensions. Below a threshold no vector can project nontrivially to a summand whose own first minimum exceeds it. This proves (15). The ideal minimum occurs only for $m=A$, since multiplying $m$ by a prime strictly decreases $\varphi(m)/m^2$. The dual minimum occurs only at $m=1$. The minimal counts now follow from the $B$ orthogonal copies and $|\mu(\mathbf Q(\zeta_A))|=A$ for $A$ even and $2A$ for $A$ odd. $\square$

[Checkpoint and exact computations](../../checkpoints/CP-IR63-qwitt-minimum.md)
