# IR71a — Exact ramification cost for a Frobenius orbit of hyperplanes

**F0.7, BN-01, BN-02, BN-09.** The [absolute plane theorem](73-absolute-planes.md) gives the best extra index of a fixed q-Witt plane over all extensions. It gives a corresponding lower bound on the ramification index. Even for a line over the unramified quadratic field, divisibility of the ramification index is insufficient. Here we give a necessary and sufficient condition on the **Eisenstein coefficients** in every layer, and compute the least possible different of a minimizing extension. The proof is integral. It uses no global conjecture.

## 1. Result

Let $U_0$ be the ring of integers of the unramified extension $K_0/\mathbf Q_p$ of degree $l\ge2$, $\phi$ its arithmetic Frobenius. Let $W\subset K_0^l$ be a hyperplane given by an integral row $\lambda$ whose $l$ Frobenius conjugates form an invertible matrix over $U_0$. For instance the entries of $\lambda$ can be any lifts of an $\mathbf F_p$-basis of the residue field, by the finite-field Moore determinant. This includes every binary line with nonrational reduction over the unramified quadratic field.

For a finite extension $K/K_0$ let $U$ be the maximal unramified subring of $C=\mathcal O_K$, and let $e,f$ be the absolute ramification index and residue degree. Choose a uniformizer $\pi$ and write

$$
             \pi^e=p u(\pi),\qquad u(T)=\sum_{b=0}^{e-1}u_b T^b
                         \ \in U[T],\qquad u_0\in U^\times .
$$

Write $w(x)=x-\lfloor x/l\rfloor$ for nonnegative integers. For $j\ge1$ put $J=\max\{a\le j:l\nmid a\}$, $k=w(J)=w(j)$. On positive integer exponents $b$ use $\nu_p(b)$ for their ordinary $p$-adic order. Set $\nu_p(0)=\infty$ and $w(\infty)=\infty$.

**Theorem 1.** With the index of [IR71 (1)](73-absolute-planes.md#1-statement) one has

$$
               \frac{E_j(K)}{ef p^j}
               \ge \sum_{\substack{1\le a\le j\\l\nmid a}}p^{-2a}.
                                                                    \tag{1}
$$

Equality holds if and only if

$$
       \boxed{\quad p^J\mid e,\qquad
          v_p(u_b)+w(\nu_p(b))\ge k-1\quad(1\le b<e).\quad}         \tag{2}
$$

In particular the test is independent of the uniformizer. Among all extensions attaining equality, the minimum valuation of the relative different in the normalization $v_p(p)=1$ is **exactly $k$**. It is attained at the smallest possible degree $p^J$.

For $l=2$, the least different valuation is $\lceil j/2\rceil$. At $p=2,j=3$ the extensions with $\pi^8=2$ and $\pi^8=2(1+\pi)$ have the same ramification index. Only the first minimizes the extra index. The extension $\pi^8=2(1+2\pi)$ minimizes both the extra index and, among such extensions, the different. At $l>j$ the least different valuation is $j$.

## 2. A scalar ghost problem

Use the notation of [IR70 §3](72-qwitt-filtered-planes.md#3-exact-descending-elimination-including-the-wild-coefficients). In the scalar q-Witt order define

$$
    D_a=\{x_0:x\in M_a(C),\quad x_i=0
               \text{ for } 1\le i\le a\text{ divisible by }l\}.
$$

Then the lengths in IR70 (2) are

$$
       \delta_a=\ell_{\mathbf Z_p}(D_a/p^a C),\qquad
       E_j(K)=\sum_{a=0}^j\varphi_{j-a}\delta_a .                 \tag{3}
$$

Indeed use at ghost $i$ the matrix with successive rows $\phi^{t-i}\lambda$, $0\le t<l$. This is an automorphism of $M_a(C)^l$. At the top take the matrix with rows $\phi^{t-a}\lambda$ and lift its unramified entries by additive Teichmüller expansion as in IR71 §4. Its ghost matrices are as given, and the same construction works for the inverse. The plane condition is zero on coordinate $t\equiv i\bmod l$ at layer $i$. The bottom quotient is coordinate zero. Its allowed values after imposing all strictly higher plane conditions are $D_a$, since the other coordinates may simply be set to zero. This proves (3). Whenever $l\mid a$ and $a>0$, the top sequence gives $D_a=pD_{a-1}$.

For $t\ge0$ put

$$
    P_t=\sum_{\substack{0\le b<e\\p^t\mid b}} U\pi^b,\quad
    g_0=0,\quad g_s=\text{the $s$-th positive integer not divisible by }l
                               \quad(s\ge1).
$$

Thus $P_0=C$. We claim

$$
       D_a\supseteq L_a:=\sum_{s=0}^{w(a)}p^{a-s}P_{g_s}.            \tag{4}
$$

For $s>0$ take a coefficient Teichmüller lift at stage $g_s$, multiply by $\prod_{1\le i\le g_s,\ l\mid i}\Phi_{p^i}(q)$, and apply $V^{a-g_s}$. This kills precisely the required layers, possibly with further vanishing. At the bottom the multiplier is $p^{a-g_s+\lfloor g_s/l\rfloor}=p^{a-s}$. Taking powers of $\pi$ and lifted residue basis terms gives (4), including $s=0$ by $V^a$. In fact the same argument includes $p^{a-s}\pi^{b p^{g_s}}$ without any upper restriction on $b$. The displayed lattices are $U$-modules, using the unramified scalar lift with prescribed bottom.

The $P_{g_s}$ are nested coordinate modules, so

$$
 \frac{\delta_a}{f}\ \ge\
    \ell_U(L_a/p^a C)
       =\sum_{s=1}^{w(a)}\left\lceil e/p^{g_s}\right\rceil
       \ge e\sum_{\substack{1\le b\le a\\l\nmid b}}p^{-b}.         \tag{5}
$$

Summing in (3) proves (1), since $\sum_{a=b}^j\varphi_{j-a}=p^{j-b}$. Equality forces $p^J\mid e$ and $D_a=L_a$ at every $a\le j$. In particular the unrestricted power in (4) with $a=J,s=k,b=e/p^J$ gives $p^{J-k+1}u(\pi)\in L_J$. Reading the coefficients below degree $e$ gives exactly the second test in (2). This proves necessity.

## 3. Weighted power series for the converse

Suppose (2) holds. We prove $D_a\subseteq L_a$ for each $a\le j$. By the top sequence we need only consider $1\le a\le J$ with $l\nmid a$. Throughout this proof fix such $a$. We use an auxiliary ring with an integral symbol for $T^e/p$,

$$
           R=U\langle Z\rangle[T]/(T^e-pZ),\qquad
           \operatorname{ev}(T)=\pi,\quad \operatorname{ev}(Z)=u(\pi).
$$

The brackets denote restricted power series, the $p$-adic completion of $U[Z]$. Write every element in the basis $T^b$, $0\le b<e$, over $U\langle Z\rangle$. Define the endomorphism $\mathcal F$ by

$$
        \mathcal F|_U=\phi,\qquad \mathcal F(T)=T^p,\qquad
        \mathcal F(Z)=p^{p-1}Z^p .
$$

Here $\phi$ also denotes arithmetic Frobenius on the larger unramified part. The relation is preserved. The sequence of values of $x\in U[T]$ on descending ghosts, starting with $\operatorname{ev}(x)$ and then $\operatorname{ev}(\mathcal F^t x)$ for $t\ge1$, is an actual additive lift by the same basis argument as in §2. We use $R$ only to control sequences from the actual order.

For $0\le i\le a$ let $R_i$ consist of the elements in whose basis expansion every coefficient $c$ of $T^b Z^d$ satisfies

$$
                    v_p(c)+w(i+\nu_p(b))\ge w(a).                 \tag{6}
$$

Use $\infty+i=\infty$. Let $R_i^+$ require in addition that for $d>0$ the coefficient is divisible by $p$ and still satisfies (6) after division by $p$. These are closed additive subgroups. The following elementary properties are important.

* $R_i$ is a subring containing $Z$. In multiplying two monomials the $p$-order of the sum of their $T$-exponents is at least the minimum of the two orders. Subtraction of $e$ in a reduction preserves this lower bound up to the cap $J$, which suffices because $a\le J$. The extra factor $p$ only helps. Even ignoring that factor, reduction from a polynomial to degrees below $e$ preserves (6) on each term.
* $\mathcal F R_i\subseteq R_{i-1}^+$ for $1\le i\le a$. Multiplying the exponent by $p$ and decreasing $i$ by one preserves the weight, up to the same cap. Each output with a positive $Z$-exponent acquires at least one $p$ from either $\mathcal F(Z)$ or reduction of $T^{pb}$.
* $p u\in R_0$. At each constrained $i>0$ divisible by $l$, one has $u\in R_i$, by $w(i+t)-w(t)\ge l-1\ge1$ and (2). This is where the spacing of the forbidden layers enters.

**Division lemma.** At a constrained $i$, if $x\in R_i^+$ has $\operatorname{ev}(x)=0$, then
$x\in p(Z-u)R_i$. Consequently $\mathcal F x/p\in R_{i-1}^+$.

To prove this, first observe that every $B\in R_i$ can be written

$$
             B=B_0(T)+(Z-u)G,\qquad
             \deg B_0<e,\qquad B_0,G\in R_i.                       \tag{7}
$$

Substitute $u$ for $Z$ in the basis expansion and factor the difference by $Z-u$ term by term. The quotient belongs to $R_i$ by the subring property and $u\in R_i$. These operations converge because the coefficients tend to zero. When reducing the substituted terms by $T^e=pZ$, the terms still containing a positive power of $Z$ belong to $pR_i$ by the first property, even after removing a single $p$. Repeat on this remainder. The corrections in the $t$-th iteration are multiples of $p^t$ and give (7) by completeness. Now write $x=A(T)+pB$ with $\deg A<e$ and $B\in R_i$. Apply (7). The polynomial $A+pB_0$ of degree less than $e$ vanishes at $\pi$, so it is zero. Applying the second property to $(Z-u)G$ proves the lemma.

We will also use the final evaluation rule

$$
                       \operatorname{ev}(R_0^+)
                             \subseteq p^{-(a-w(a))}L_a.           \tag{8}
$$

Indeed the right side is exactly the set of coefficient expansions in $\pi^b$, $0\le b<e$, satisfying (6) at $i=0$. Terms with no $Z$ already have this property. For the others write $p B(T,Z)$ with $B\in R_0$. Apply (7) with the weaker condition $v_p(c)+w(\nu_p(b))\ge w(a)-1$ at $i=0$. Its proof works verbatim for this weaker subring, which contains $u$ by (2). We obtain a degree-below-$e$ representative of $B$ modulo $Z-u$ with the weaker condition. Multiplication by the initial $p$ gives (8).

## 4. Imposing all the layer conditions

Write $c_i$ for the number of positive multiples of $l$ in $(i,a]$. For any member of $M_a(C)$ satisfying the forbidden-layer conditions strictly above $i$, we claim that the projection to layers $0,\ldots,i$ can be written as

$$
     \left(p^{c_i}\operatorname{ev}(\mathcal F^{i-t}H(q))
                                  \bmod\Phi_{p^t}(q)\right)_{0\le t\le i}
                   +p^{a-i+1}y ,                                  \tag{9}
$$

where $H(q)$ is a polynomial with coefficients in $R_i^+$, $\mathcal F$ fixes $q$, and $y\in M_{i-1}(C)$ is extended by zero on top and omitted for $i=0$. This is an upper containment for the actual projections, which suffices. For $i=a$ use the additive top lifts by $U[T]$ and the kernel $V M_{a-1}$.

Suppose (9) holds with $i>0$. At an unconstrained layer descend by applying $\mathcal F$ to $H$. At a constrained layer divide $H$ by the monic polynomial $\Phi_{p^i}(q)$ and write $H=H_0+\Phi_{p^i}H_1$. Both parts still have coefficients in $R_i^+$ by additivity over $\mathbf Z_p$. Each coefficient of $H_0$ evaluates to zero, since there is no contribution on top from $y$. On every lower layer the multiplier $\Phi_{p^i}$ evaluates to $p$. Hence we can take

$$
                \mathcal F(H_0)/p+\mathcal F(H_1)
$$

as the new polynomial and raise $c_i$ by one. The division lemma applies coefficient by coefficient, giving $R_{i-1}^+$.

In both cases add the top lift of $y$ with its correct factor $p^{a-i+1-c_{i-1}}=p^{w(a)-w(i-1)}$. Such a lift has coefficients of degree below $e$ in $T$ and no $Z$, so the displayed power puts it in $R_{i-1}^+$. The rest of $y$ contributes the new lower term via $V$. This proves (9) by induction. At $i=0$ we have $c_0=a-w(a)$ and $q=1$. Formula (8) now gives $D_a\subseteq L_a$. With (5) this proves sufficiency of (2).

## 5. The different

The extension over $U$ is monogenic with Eisenstein polynomial $T^e-pu(T)$. Its different, also the different relative to the original unramified field, is generated by

$$
                      e\pi^{e-1}-p\sum_{b=1}^{e-1} b u_b\pi^{b-1}.
$$

Under (2) every term has valuation at least $k$. Indeed $\nu_p(e)\ge J\ge k$ and $1+v_p(u_b)+\nu_p(b)\ge k$ because $w(t)\le t$. Take $e=p^J$ and $u(T)=1+p^{k-1}T$. All conditions hold and the term $p^k$ has strictly smaller valuation than $e\pi^{e-1}$. Thus the least possible different valuation is $k$, attained at degree $p^J$. This finishes the proof.

In particular for these hyperplanes the gain from the infinitely ramified coefficient ring has an exact price already over finite extensions. Even a single fixed unramified quadratic line at one prime can require a different whose normalized logarithm grows linearly with the number of stages. This gives a separate reason to retain the field term in comparisons of the full marked degree.

[Checkpoint and tests](../../checkpoints/CP-IR71-absolute-planes.md)
