# IR64 — Sharp rank loss and exterior comparisons with the q-Witt trace dual

**F0.7, BN-01, BN-02.** This note uses [the global q-Witt lattices](64-qwitt-slopes.md), [their two index filtrations](64a-qwitt-simultaneous.md) and [the primitive norm](65-qwitt-minimum.md). We estimate the maximum degree per rank at arbitrary levels and determine the leading worst-case error uniformly. We also give a sharper inequality for an individual map from a geometric line, including an extraction of an ordinary arithmetic comparison from the cyclotomic comparison. These results have no external Diophantine dependency. Sections 6–8 give an exterior version in terms of the nonvanishing minors, their actual finite indices and the support of the plane. Independent review is pending.

## 1. Statement

Let $F$ be any number field of degree $d$, $\Gamma$ a nonzero integral ideal of $F$, and put $R=d^{-1}\log\mathrm N\Gamma$, $B_F=\delta_F+R$, with $\delta_F=d^{-1}\log|\operatorname{disc} F|$. At level $N$ use the marked q-Witt trace dual $\mathscr D_N$ with the Parseval metric of the slope note. Allow all subspaces over arbitrary ordinary finite scalar extensions, with induced metrics and normalized degree. Put

$$
\eta_p=\frac1d\sum_{\substack{v\mid p\\ e_v>1\ \text{or}\ v\mid\Gamma}} e_vf_v .
$$

Thus $0\le\eta_p\le1$ and $\sum_p\eta_p\log p\le2B_F$, by $e_v\le2(e_v-1)$ for $e_v\ge2$ and the ordinary different inequality.

**Theorem 1.** If $W$ has rank $k>0$, set $u=\log(dN/k)$. For every $0<t<1$ one has

$$
\widehat\mu(W)\le B_F-a_F+
       \frac{u+\displaystyle\sum_{p\mid N}
               \eta_p\log\frac{1-p^{-1}}{1-p^{-(1-t)}}}{2t},       \tag{1}
$$

where $a_F\ge0$ is as in the slope note. In particular for each $\varepsilon>0$,

$$
\widehat\mu(W)\le(1+\varepsilon)B_F+
               (\tfrac12+\varepsilon)\log(dN/k)+O_\varepsilon(1).   \tag{2}
$$

For example a rank at least $N/d^A$ costs only $O_{A,\varepsilon}(\log(2d))$ beyond $(1+\varepsilon)B_F$, independent of the cyclotomic level. The $1/2$ in front of the rank loss cannot be reduced, even for one field and one mark.

**Theorem 2.** For $B\ge\log2$ and $u\ge0$ let $\Delta(B,u)$ be the supremum of $\widehat\mu(W)-B_F$ over all these data satisfying $B_F\le B$ and $k\ge e^{-u}dN$. As $u\to\infty$ one has

$$
\Delta(B,u)=(1+o(1))\,\frac u2
               \max\left(1,\frac{\log(2+B)}{\log u}\right)         \tag{3}
$$

uniformly in $B\ge\log2$. A bound valid also for small $u$ is

$$
\Delta(B,u)\ll (1+u)
              \left(1+\frac{\log(2+B)}{\log(2+u)}\right).          \tag{4}
$$

The lower examples all have $F=\mathbf Q$. Large simultaneous levels and one large prime-power level exhibit distinct regimes.

There is a separate estimate for a single nonzero linear map from a Hermitian line $T$ over a number field $E$ into $\mathscr D_N\otimes E$. Define its primitive support $S$ to consist of the $m\mid N$ where its full $m$-th component is nonzero, and write $s=\sum_{m\in S}\varphi(m)$. For the signed normalized sum $\mathcal L(\psi)$ of the local log operator norms, §5 proves

$$
\widehat{\deg}T\le B_F+\mathcal L(\psi)
    +\tfrac12\log(N/s)-\tfrac12\log d_0.        \tag{5}
$$

Here $d_0$ is the smallest degree over $E$ of a field factor of $F\otimes E$. This has no rank error at full primitive support. It also comes with a constraint on proposals using direct trace comparisons.

## 2. Use the unramified divisibility as a field ideal

By §2 of the simultaneous note it suffices to prove affine upper bounds on degrees of invariant rational subspaces. In its notation such a subspace is

$$
Z=\bigoplus_{m\mid N} U_m\otimes\mathbf Q(\zeta_m),
   \qquad \dim U_m=k_m,\qquad k=\sum_{m\mid N}\varphi(m)k_m .
$$

Set $I=\Gamma^*=\mathfrak D_F^{-1}\Gamma^{-1}$. For a divisor $m$ of $N$ modify this fractional field ideal to

$$
I_m=I\prod_{p^j\parallel N}
       \prod_{\substack{v\mid p\\e_v=1,\ v\nmid\Gamma}}
                  \mathfrak p_v^{j-v_p(m)} .
$$

Here $\mathfrak p_v$ denotes the prime of $F$ at $v$.

Recall the two local index bounds of the simultaneous note, applied to $P=\mathscr D_N$. The filtration by support in layers $r,\ldots,j$ gives $i_p(P,Z)\ge T_p(Z)$. For the filtration by support through $r$, (8) there shows that the projection of the $r$-th lattice to each unmarked unramified field factor lies in $p^{j-r}$ times its ordinary integer lattice tensored with the primitive cyclotomic ring. Indeed relative trace to the unramified subring is the identity on those factors. Thus at $p$ the index costs in this filtration sum to at least the local index lengths of

$$
(U_m\cap I_m)\otimes O_m
                    \ \subseteq\ (U_m\cap I)\otimes O_m
$$

over all $m\mid N$. Intersections here are over the rationals, and their localizations give the actual local intersections by flatness. This is a lower bound on each local index. No simultaneous splitting of the primitive projections is required.

Use each of the two bounds once on $2i_p$ in formula (4) of that note. On summing the field indices one obtains

$$
\begin{aligned}
 \widehat{\deg}(P\cap Z)\le{}&
  \tfrac12\sum_{m\mid N}\varphi(m)
     \left(\widehat{\deg}(U_m\cap I)+\widehat{\deg}(U_m\cap I_m)\right)\\
 &+\tfrac12\sum_{p^j\parallel N}\sum_{m\mid N}
        \varphi(m) k_m(j-v_p(m))\log p .
 \end{aligned}                                                    \tag{6}
$$

Apply Lemma 2 of the slope note to each field ideal. We have

$$
-d^{-1}\log\mathrm N I_m
    =B_F-\sum_{p^j\parallel N}(1-\eta_p)(j-v_p(m))\log p .
$$

Consequently

$$
\widehat{\deg}(P\cap Z)\le (B_F-a_F) k+
         \tfrac12\sum_{m\mid N}\varphi(m) k_m X(m),\qquad
 X(m)=\sum_{p^j\parallel N}\eta_p(j-v_p(m))\log p .                 \tag{7}
$$

Keeping the good-factor condition in the field ideal uses its norm even on a field subspace of small dimension. Counting only its codimension in a reduction modulo $p$ would give a weaker bound.

## 3. Exponential moments of omitted prime powers

On divisors of $N$ put $P(m)=\varphi(m)/N$. This is a product probability measure in the prime coordinates. With $f(m)=k_m/d$ and $\rho=k/(dN)$, the measure $Q(m)=f(m)P(m)/\rho$ has density at most $1/\rho$ relative to $P$. For $t>0$ Jensen's inequality gives

$$
t\mathbf E_Q X\le\log\mathbf E_Q e^{tX}
                 \le\log(1/\rho)+\log\mathbf E_P e^{tX}.
$$

For $p^j\parallel N$ the tail probabilities of $j-v_p(m)$ are $p^{-a}$ for $1\le a\le j$. Its exponential moment at parameter $t\log p$, $0<t<1$, is therefore

$$
1+(1-p^{-t})\sum_{a=1}^j p^{-(1-t)a}
               \le \frac{1-p^{-1}}{1-p^{-(1-t)}} .
$$

Convexity of the log moment as a function of the parameter bounds the log moment at $\eta_p t$ by $\eta_p$ times the last log bound. Multiplication over primes and (7) prove (1) on the invariant subspaces.

For fixed $t$ the resulting degree bound is a concave function of the rank, since the rank-dependent summand is $k\log(dN/k)/(2t)$. At each positive rank take its affine tangent majorant, which also bounds the degree at zero. The affine maximum principle of the simultaneous note then extends the bound at that rank to all subspaces and all ordinary finite scalar extensions.

Write $L=\log(2+2B)$ for $B\ge B_F$. The log moment term in (1) is bounded by

$$
C\frac{tL e^{tL}}{1-t} .                 \tag{8}
$$

Indeed

$$
\log\frac{1-p^{-1}}{1-p^{-(1-t)}}\le
      \frac{1-p^{-t}}{p^{1-t}-1}
         \le\frac{C t}{1-t}\frac{\log p}{p^{1-t}} .
$$

For $p\le e^L$ use $p^t\le e^{tL}$ and $\sum_{p\le x}\log p/p=\log x+O(1)$. For the tail use $\sum_p\eta_p\log p\le2B$. This gives (8) with an absolute constant. Taking $t=(1+2\varepsilon)^{-1}$ and $B=B_F$ proves (2), since for fixed $t<1$ the term $L e^{tL}$ is $o(B_F)$ as $B_F\to\infty$.

## 4. Sharpness uniformly in the budget

For large $u$ put $w=\log u-4\log\log u$ and

$$
t=\min\left(1-\frac1{\log u},\frac{w}{L}\right).
$$

Then $tL\le w$, $1/(1-t)\le\log u$, so (8) is $o(u)$ uniformly in $B$. Substitution in (1) gives the upper estimate of (3), since $L=\log(2+B)+O(1)$. For bounded $u$ use $t=\min(1/2,1/L)$, giving (4).

For the lower estimate first take $F=\mathbf Q$, $\Gamma=(2)$, $N=2^{\lfloor u/\log2\rfloor}$. The summand at conductor one has rank one and slope $\log2+(\log N)/2$ by §6 of the slope note. Thus $\Delta(B,u)\ge u/2-O(1)$ for every allowed $B$. For any fixed $\epsilon>0$ this gives the lower bound within a factor $1+\epsilon+o(1)$ whenever $\log(2+B)\le(1+\epsilon)\log u$.

In the other regime let $x=B/2$, $N=\prod_{p\le x}p$, $F=\mathbf Q$, $\Gamma=(N)$. Then $B_F=\log N\sim x$ by the prime number theorem, so $B_F\le B$ for large $u$. Fix $0<\alpha<\epsilon/(1+\epsilon)$ and put $h=\lfloor u/\log u\rfloor$. Use the orthogonal integral decomposition of §6 of the slope note. Take the sum of those primitive components $m$ omitting at least $h$ primes in $(x^{1-\alpha},x]$.

Its rank proportion under $P$ is at least $e^{-u}$ for all sufficiently large $u$, uniformly in this regime. Indeed omissions are independent events with probabilities $1/p$. The probability of exactly $h$ omissions in the interval equals

$$
\prod_{x^{1-\alpha}<p\le x}(1-1/p)
 \ \sum_{p_1<\cdots<p_h}\prod_{a=1}^h\frac1{p_a-1},
$$

where all the primes in the sum are in the interval. The product tends to $1-\alpha$, and $\sum 1/(p-1)$ there tends to $-\log(1-\alpha)>0$ by Mertens' theorem. In ordering the distinct prime choices one loses at each step at most $h/(x^{1-\alpha}-1)=o(1)$ of this latter sum, by the assumed regime and the choice of $\alpha$. Thus the probability is at least $c_\alpha^{h+1}/h!$ for a fixed positive $c_\alpha$. Its logarithm is at least $-h\log h-O_\alpha(h)\ge-u$ for large $u$.

Every selected summand has slope at least

$$
B_F+\tfrac12\left(
        h(1-\alpha)\log x-\sum_{p\le x}\frac{\log p}{p-1}\right)
      = B_F+\tfrac12\left(h(1-\alpha)\log x-\log x+O(1)\right)
$$

by the exact split slopes. The same holds for the sum. This gives the lower estimate within the factor $1-\alpha-o(1)$ in the second regime. Taking $\epsilon$ and $\alpha$ arbitrarily small proves (3).

## 5. Extracting a line without a density estimate

Let $E$ be any number field and let $T$ be a Hermitian line over its integers. Give $\mathscr D_N\otimes E$ its ordinary scalar-extension metrics. For a nonzero linear map $\psi:T_E\to\mathscr D_N\otimes E$, define

$$
\mathcal L(\psi)=[E:\mathbf Q]^{-1}
       \left(\sum_{w<\infty}\log\|\psi\|_w+
                          \sum_{\nu:E\hookrightarrow\mathbf C}\log\|\psi\|_\nu\right),
$$

with finite lattice operator norms for $|a|_w=(\mathrm Nw)^{-\operatorname{ord}_w(a)}$. At a complex place sum both embeddings. For its primitive support $S$ and $s$ as in §1 there is a nonzero $E$-linear map

$$
\psi_0:T_E\longrightarrow \Gamma^*\otimes E,\qquad
 \mathcal L(\psi_0)\le\mathcal L(\psi)+\tfrac12\log(N/s).           \tag{9}
$$

If the original map is integral at a place so is the extracted map.

Indeed by §3 of the simultaneous note every primitive projection of $\mathscr D_N$ lands in $\Gamma^*\otimes O_m$. At the infinite embeddings let $A_m$ be the geometric mean of the sums of squared operator norms of the coordinates of the projected map, using the unnormalized primitive sum-of-squares metric. Each nonzero component has $A_m>0$. By Hölder's inequality their sum is at most $N$ times the geometric mean of $\|\psi\|_\nu^2$. Hence some present component satisfies

$$
\frac{A_m}{\varphi(m)}\le\frac Ns
                 \left(\prod_\nu\|\psi\|_\nu^2\right)^{1/[E:\mathbf Q]} .
$$

Use the coefficient difference identity (10) of the minimum note. At least $p-1$ differences are nonzero on removing $p^r$ from $m$. Hölder's inequality therefore selects a nonzero integral coefficient difference whose corresponding geometric mean divided by $\varphi(m/p^r)$ does not exceed $A_m/\varphi(m)$. Repeat down to conductor one. Every extraction is a lattice map, so finite operator norms have not increased. Taking logarithms proves (9).

In the field factor $F\otimes E$ any nonzero vector has at least $d_0$ nonzero field embedding entries, by the argument at $m=1$ in the minimum note. Every nonzero entry gives, after passing to a normal field, a nonzero comparison into a conjugate of the fractional ideal $\Gamma^*$. Its normalized line degree with the ordinary scalar norm is $B_F$. The determinant-line product formula gives $\widehat{\deg}T-B_F$ as the signed sum of the local log norms of this comparison. The finite terms are at most the corresponding terms for $\psi_0$. Applying Hölder to the sums of squares over the nonzero entries at infinity, averaging over the normal field, gives

$$
\widehat{\deg}T\le B_F+\mathcal L(\psi_0)
                    -\tfrac12\log d_0.
$$

Together with (9) this proves (5).

For an arithmetic application a map from the moving logarithmic determinant with full primitive support and controlled local norms would therefore have the right base cost. Equation (9) shows precisely what such a construction would also furnish in the ordinary field ideal. Increasing the cyclotomic level alone supplies neither nonvanishing nor the smallness estimate. The rank bounds (1)–(4) are meaningful also for higher-dimensional subspaces whose vectors do not arise from a single moving line.

## 6. An exterior comparison using all nonzero minors

There is a different way to control a thin image, using its distribution among the primitive components. It retains all finite divisibilities. We will give two explicit families of integral maps to ordinary field lines, with no integral splitting hypothesis.

Let $T$ be a Hermitian bundle of rank $k$ over the integers of $E$ and

$$
\psi:T_E\longrightarrow\mathscr D_N\otimes E
$$

a generically injective linear map. Use the actual signed cost $L=\mathcal L(\bigwedge^k\psi)$, computed with the induced exterior norms. It is at most $k\mathcal L(\psi)$. Pass to a finite normal field $K$ containing $E$, the conjugates of $F$ and the $N$-th roots of unity. Let $B_\sigma$ be the Hermitian line over $K$ with lattice $\sigma(\Gamma^*)\mathcal O_K$ and ordinary absolute values at infinity, for an embedding $\sigma:F\hookrightarrow K$. It has degree $B_F$.

Suppose we have finitely many $K$-linear maps

$$
\ell_i:\mathscr D_N\otimes K\longrightarrow B_{\sigma(i),K}
$$

integral at every finite place, with positive real weights $w_i$ such that at **each** infinite embedding

$$
\sum_i w_i|\ell_i(z)|^2=N\|z\|_N^2.                \tag{10}
$$

For $I$ a $k$-subset set $w_I=\prod_{i\in I}w_i$. Take the determinant $c_I$ of $(\ell_i\psi)_{i\in I}$, mapping $\det T_K$ to $\bigotimes_{i\in I} B_{\sigma(i),K}$, and keep only $I$ for which $c_I\ne0$. Order signs are immaterial. Define

$$
C_I=\mathcal L_{\rm fin}(\bigwedge^k\psi)-\mathcal L_{\rm fin}(c_I)
       \ge0,\qquad
 \mathcal B=\sum_{c_I\ne0} w_I e^{2C_I}.
$$

The finite part is the normalized sum over all finite places in §5. It is unchanged by ordinary scalar extension. Integrality of the maps gives the claimed sign, since exterior powers of the simultaneous map to the sum of the lines have integral coordinate minors.

**Theorem 3.** In this notation

$$
\widehat\mu(T)\le B_F+\frac Lk+\frac12\log N
                              -\frac1{2k}\log\mathcal B .          \tag{11}
$$

An exact expression for the slack in (11) is available. Put $p_I=w_I e^{2C_I}/\mathcal B$ and let $p_{I,\nu}$ be the probability proportional to $w_I\|c_I\|_\nu^2$ at the embedding $\nu$. The right side minus the left side equals

$$
\frac1{2k[K:\mathbf Q]}\sum_\nu\sum_I
                       p_I\log\frac{p_I}{p_{I,\nu}} .              \tag{12}
$$

If $\psi$ is the inclusion of a saturated plane with its induced metrics, $L=0$ and each $C_I$ is the normalized log norm of the index of the integral minor's image in its target line. All these statements are invariant under enlarging $K$.

**Proof.** By (10) and Cauchy–Binet,

$$
\sum_I w_I\|c_I\|_\nu^2
                         =N^k\|\bigwedge^k\psi\|_\nu^2 .
$$

Thus there is at least one nonzero minor. The determinant-line degree identity gives

$$
\frac1{[K:\mathbf Q]}\sum_\nu\log \|c_I\|_\nu
    =\widehat{\deg}T-kB_F-\mathcal L_{\rm fin}(\bigwedge^k\psi)+C_I .
$$

Substitute these two equalities into the right side of (12) and collect the $I$-independent terms, obtaining the asserted identity. The expression is nonnegative by concavity of $\log$. Saturation gives a direct summand locally over every finite valuation ring. The induced inclusion has determinant norm one both there and at infinity. This proves the final assertion. $\square$

One may also select a **single** nonzero minor with

$$
\mathcal L_\infty(c_I)-C_I\le
          \mathcal L_\infty(\bigwedge^k\psi)+\tfrac k2\log N
                          -\tfrac12\log\mathcal B ,
$$

where $\mathcal L_\infty$ denotes the normalized sum of logarithms, not a maximum over embeddings. In fact the left side is independent of the chosen nonzero minor. The content of the bound is to estimate that common cost from the architecture of the image.

### Two integral families

1. **Evaluation.** Take the pairs $(\sigma,\zeta)$ with $\zeta^N=1$, setting $\ell_{\sigma,\zeta}(z)=z_\sigma(\zeta)$, $w_{\sigma,\zeta}=1$. These maps are integral by [IR62a §3](64a-qwitt-simultaneous.md#3-two-ways-to-count-the-local-index). Equation (10) is Parseval.
2. **Coefficient differences.** At each conductor $m\mid N$ use the power basis and all the differences $c_{a,b}-c_{a,c}$, $b<c$, of [IR63 (10)](65-qwitt-minimum.md#3-the-primitive-norm-with-local-conditions) in every prime power dividing $m$. Take all tensor products of these differences, followed by any $\sigma$, with weight $m/\operatorname{rad}m$. At $m=1$ use the single coefficient and weight one. Integrality follows because the coefficient functionals are integral on $O_m$ and $\mathscr D_N$ projects into $\Gamma^*\otimes O_m$. Iterating the norm identity of IR63 proves (10).

Evaluation can detect nondegeneracy at every individual root. Differences treat a cyclotomic factor without requiring nonvanishing at every one of its roots. The latter is important in the presence of a common field inside $K$.

## 7. A rank bound from supports alone

Work over $K$ and write $W=\psi(T_K)$. For $0\ne U\subset W$, let

$$
s(U)=\sum_{m\mid N:\ {\rm pr}_m U\ne0}\varphi(m),
$$

with ${\rm pr}_m$ denoting the whole primitive projection. Define

$$
h_l=\min_{\substack{U\subset W\\\dim U=l}}
                         \max(l,s(U)),\qquad 1\le l\le k .
$$

The minimum exists because only finitely many values are possible. For the difference family one always has

$$
\mathcal B\ge\frac1{k!}\prod_{l=1}^k h_l .               \tag{13}
$$

Indeed, for each present $m$ select an embedding $\sigma$ whose primitive polynomial is nonzero on $U$. A nonzero vector in that component has at least $\prod_{p\mid m}(p-1)$ nonvanishing tensor differences for that $\sigma$. Remove a prime power as in IR63. Some list of $p$ vector coefficients is nonconstant and gives at least $p-1$ nonzero differences. Continue on each of them. Multiplication by the weight gives at least $\varphi(m)$ in total. Independently, at least $l$ maps must be nonzero on an $l$-plane since (10) implies joint injectivity, and the weights are at least one. After choosing $k-l$ independent functionals on $W$, the choices remaining independent are exactly the functionals nonzero on their common kernel of dimension $l$. Their total weight is at least $h_l$. Multiply these bounds and divide by $k!$ to pass from ordered choices to sets. Each finite factor in (11) is at least one, proving (13).

Two consequences give uniform control in $N$.

* If a set of primitive projections, each injective on $W$, has combined weight $s$ in the sense of §5, take $h_l\ge s$. Then

$$
\widehat\mu(T)\le B_F+L/k+
             \tfrac12\log(N/s)+\tfrac1{2k}\log k! .                \tag{14}
$$

  The same holds if every nonzero vector of $W$ has support weight at least $s$. This allows $k$ polynomial in the field degree with only a logarithmic rank cost.
* For **evaluation**, suppose that for at least $s$ distinct roots $\zeta$, the simultaneous map $W\to K^d$, $z\mapsto(z_\sigma(\zeta))_\sigma$, is injective. For each of these roots there are at least $l$ admissible choices at the $l$-th step. This gives $\mathcal B\ge s^k$, eliminating the factorial term in (14). In particular full fiberwise rank gives $\widehat\mu(T)\le B_F+L/k$ even for a plane taking up a vanishing fraction of the full module.

For sharpness of the vanishing-support penalty take $F=E=\mathbf Q$, $N=p^j$, $\Gamma=(p)$, $k=1$, and the saturated $q=1$ line in [IR62 §6](64-qwitt-slopes.md#6-integral-splitting-and-equality). Its only evaluation minor is a unit relative to $\Gamma^*$, so $\mathcal B=1$. Equality holds in (11) with the full term $(\log N)/2$.

## 8. What a moving determinant must supply

For the [specialized minus line](49-logarithmic-lines.md) $T_x$ at a point over $F$, use the full reduced contact ideal for $\Gamma$. Its degree is $h_{K_X+D}(x)-B_F$ up to the fixed comparison of metrics. Thus an injection of the **unmodified** line of degree $h_{K_X+D}(x)$ with full primitive support into $\mathscr D_N\otimes F$ at signed cost $\epsilon h_A+O(1)$ would already suffice for the coefficient-one height inequality. Applying (11) just to $T_x$ would charge $B_F$ twice. This distinction also applies to the corresponding determinants of planes. The extraction in §5 shows why any full-support linear solution of this type is a strong arithmetic requirement. The rank bounds, support principles and finite determinant weights above do not construct such a solution.

[Checkpoint and exact tests](../../checkpoints/CP-IR64-qwitt-rank.md)
