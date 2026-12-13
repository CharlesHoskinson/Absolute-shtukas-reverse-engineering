# Large p-ramified torsion from a trace of twice a prime power

Proposed deduction for independent review. Fix any prime $p$. For $m\ge2$ write
$$
 x=p^m,\quad x^2-1=d y^2,\quad d\text{ squarefree},\quad y>0,\qquad
 K=\mathbb Q(\sqrt d).
$$
Let $D$ be the field discriminant and $h$ the ordinary class number. Write $\mathcal T$ for the torsion of the Galois group of the maximal abelian pro-$p$ extension unramified outside $p$, with real places split, as in [Gras §§1–2](https://arxiv.org/pdf/1801.04214v3#page=2).

**Claim.** One has
$$
 v_p(\#\mathcal T)=v_p(h)+m-1-\mathbf1_{(p,m)=(3,2)}. \tag{1}
$$
Consequently for every fixed prime the limsup in [Gras, Conjecture 7.2](https://arxiv.org/pdf/1801.04214v3#page=26) is at least one already over real quadratic fields. This gives only the lower direction. Unlike the plus-sign family of §4.3, we use a norm-one unit and remove the entire square part before measuring the discriminant.

## The global unit has no hidden pth root

Let $u=x+y\sqrt d$ and let $e>1$ generate the units modulo sign in the chosen embedding. Such a generator exists by discreteness and the presence of $u$. Write $u=e^b$. For odd $p$ a $p$th root of $u$ would itself be a totally positive norm-one unit $v$. Write $t=v+v^{-1}\ge3$. Reducing the trace of $v^p$ modulo $p$ gives $p\mid t$ by Frobenius.

The integer $q=(v^p+v^{-p})/t$ has $v_p(q)=1$. Indeed $v^2+1=tv$ and in the binomial expansion of $(v^2)^p+1$ about $-1$ the linear term has valuation $1+v_p(t)$ and all other terms have greater valuation. Here $p$ is unramified since $p\nmid 2d$. By the [odd trace recurrence](../191/Unit.md), $q\ge t^2-3$. But $q$ divides $2p^m$, so $q\le2p$. For $p\ge5$ this contradicts $t\ge p$. For $p=3$ the only exception is $m=2$, with $u=((3+\sqrt5)/2)^3$. The least totally positive generator has trace 3 there, so $v_3(b)=1$.

For $p=2$, $d\equiv7\pmod8$ since $y$ is odd. There is no norm-minus-one unit by reduction modulo 4 in $\mathbb Z[\sqrt d]$. If $u$ were a square, its root would have integral trace $t$ with $t^2=2(x+1)$, impossible at 2. Thus $v_p(b)$ equals the indicator in (1) in every case.

## Local logarithms and the class group

Use the formula on page 2 of Gras. Write $U$ for the product of local principal unit groups above $p$, and $E$ for the global units principal there. The normalized regulator is the order of the torsion in $\log U/\log E$, taking the closed span. This equals the index of the global logarithms in the trace-zero part of $\log U$ because the global logarithms have rank one and trace zero. The nonzero logarithm computed below verifies the rank assumption. The index of $E$ in all global units is prime to $p$ by reduction into residue field units. Thus the global logarithm lattice is generated over $\mathbb Z_p$ by $\log(e)$, using the extension of the logarithm that kills roots of unity.

For odd $p$, let $O_p=O_K\otimes\mathbb Z_p$. The principal logarithm maps onto $pO_p$ and its trace-zero part is $p\mathbb Z_p\sqrt d$. In each component $u^2+1=2xu$ has depth $m$ and $u^2-1$ is a unit. Thus $u^4-1$ and $\log u$ have depth $m$. The normalized regulator has order $p^{m-1-v_p(b)}$. There are no local $p$-power roots of unity other than one, since the algebra is unramified.

At 2 the completion is $\mathbb Q_2(i)$ since $-d\equiv1\pmod8$. Its residue field has two elements. The trace-zero part of the principal logarithms is exactly $4\mathbb Z_2 i$. To see the inclusion from above, a unit $a+bi$ with trace-zero logarithm has norm $\pm1$ since the kernel on odd rational units is $\{1,-1\}$. Reduction modulo 4 excludes $-1$. Multiply by a fourth root of unity so that $a$ is odd and $b$ even. Then $4\mid b$ by reduction modulo 8, and we can arrange $a\equiv1\pmod4$ by sign. The reverse inclusion follows by exponentiating $4\mathbb Z_2 i$. As $u^2+1$ and $u^2-1$ have respective depths $m+1$ and 1, $\log(u^4)$ has depth $m+2$. Thus $\log u$ has depth $m$ and the regulator order is $2^{m-2}$. The local roots of unity modulo global ones supply the additional factor $4/2=2$.

Finally the cyclotomic $\mathbb Z_p$ extension over $K$ has trivial intersection with the ordinary Hilbert class field over $K$. For odd $p$ its layers remain totally ramified locally over the unramified completions. At 2 the real cyclotomic layers locally adjoined to $\mathbb Q_2(i)$ give the full corresponding 2-power cyclotomic layers, again totally ramified of the full relative degree. Hence the class factor is the entire $p$-part of $h$. Multiplying the three factors proves (1).

## What follows and what is still needed

The fields for fixed $p$ and $m\ge3$ are distinct by the strictly increasing regulator orders. Hence $D$ tends to infinity. Since $D\le4d<4p^{2m}$, (1) gives
$$
 \liminf_{m\to\infty}\frac{\log\#\mathcal T}{\log\sqrt D}\ge1.
$$
More precisely,
$$
 \log\#\mathcal T-\log\sqrt D
 =\log y+v_p(h)\log p+O_p(1). \tag{2}
$$
On this family the conjectural upper limit one therefore requires **both** $\log y=o(m)$ and $v_p(h)=o(m)$, and these suffice. Indeed $\log\sqrt D\le m\log p+O(1)$, and the first condition gives $\log\sqrt D\sim m\log p$. At $p=3$ the first condition alone is equivalent to the proposed [cubic comparison](../122/Radical.md) by [round 191](../191/Unit.md). The class number introduces an additional obligation. No conjectural upper bound is used here.

Even a fixed power of the logarithm below one cannot cover the error in the multiplicative bound. Take $m=\operatorname{lcm}(1,\ldots,X)$. Every prime $\sqrt X<q\le X$ other than $p$ divides $y$ since $q(q-1)\mid m$ and hence $p^{2m}\equiv1\pmod{q^2}$. These primes have exponent one in $m$ and the omitted part has logarithm at most $(\sqrt X+1)\log X$. Also $\log m\gg X$ since every binomial coefficient in row $X$ divides $m$ by the factorial valuation formula, and the largest is at least $2^X/(X+1)$. Hence $y\ge m^{1-o(1)}$. By (2), for every fixed $\alpha<1$,
$$
 \frac{\#\mathcal T}{\sqrt D(\log D)^\alpha}\longrightarrow\infty
$$
along this subsequence. The same conclusion holds for the regulator alone since the roots-of-unity factor is bounded and the regulator order is explicit.

[PARI checks](check.gp) certify the ordinary class groups in the sample and test the ray group after removing its largest cyclic factor at two finite depths. These finite checks do not prove stabilization. The [Python checks](check.py) detect the exceptional cube and a nontrivial class contribution, and test the least common multiple construction. Run [verify.sh](verify.sh) with PARI/GP and SymPy available.
