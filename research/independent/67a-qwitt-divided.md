# IR65a — Multiplication, divided powers and Frobenius ideals on the homogeneous q-Witt stages

**F0.7, F0.7a, BN-01, BN-02, BN-09.** The inputs are [the homogeneous polynomial lift](67-qwitt-planes.md), [QE](57-qwitt-euler.md) and the finite ghost operations cited there. We determine what survives if these stages are assembled under componentwise multiplication on the common set of cyclotomic conductors. The smallest ordinary and divided-power closures separate all primitive components in positive degrees. The integral divided powers nevertheless retain precisely the actual coefficient Frobenius images in their monomial coefficients. We compute their degree, the operator norms and the finite ideals in a moving modification. Independent review is pending.

## 1. The ambient algebra and the two closures

Let $E$ be a Hermitian projective module of rank $r\ge1$ over the integers of a number field $F$, and put $d=[F:\mathbf Q]$. Work in the product of the rational ghost algebras

$$
\prod_{m\ge1}
          \left(\operatorname{Sym}_F E_F\otimes_{\mathbf Q}
                                    \mathbf Q(\zeta_m)\right).
$$

A monomial of polynomial degree $k$ at component $m$ has weight $km$. The weight-zero base we use is $\mathbf Z[q,q^{-1}]$, acting by $q=\zeta_m$ in each factor. For $n>0$ the homogeneous lift

$$
T_n=\mathscr T_{n,1}(E)
$$

is embedded as zero outside conductors $m\mid n$. All products are componentwise. Use the algebra of finite sums of weights. The only possible divided powers on its positive part are $\gamma_a(z)=z^a/a!$, by torsion-freeness and the rational ambient algebra.

For $k\ge1$ let $P_k(E)$ be the additive lattice in $\operatorname{Sym}^k_F E_F$ generated over $\mathbf Z$ by

$$
\prod_{i=1}^t \frac{x_i^{h_i}}{h_i!},
          \qquad x_i\in E,\quad h_i\ge1,\quad \sum_i h_i=k .
$$

This is the image of the usual degree-$k$ divided-power lattice on the underlying $\mathbf Z$-module. It lies between $\operatorname{Sym}^k_{\mathcal O_F} E$ and $\frac1{k!}\operatorname{Sym}^k_{\mathcal O_F} E$. It need not be stable under $\mathcal O_F$.

**Theorem 1.** The smallest graded algebra over the stated base containing all $T_n$ has positive pieces

$$
\mathcal B_n=\bigoplus_{m\mid n}
              (\operatorname{Sym}^{n/m}_{\mathcal O_F} E)\otimes O_m,
             \qquad O_m=\mathbf Z[\zeta_m].
                                                                    \tag{1}
$$

The smallest such algebra closed under divided powers on the positive part has positive pieces

$$
\mathcal P_n=\bigoplus_{m\mid n} P_{n/m}(E)\otimes O_m .   \tag{2}
$$

The sums are integral direct sums in the actual primitive coordinates. Locally at a rational prime $p$, for a basis $X_i$ of $E_v$ over $C=\mathcal O_{F_v}$, the $v\mid p$ summand of $P_k(E)\otimes\mathbf Z_p$ is exactly

$$
\bigoplus_{|\alpha|=k}
           I_{v_p(\alpha),0}(C)\,\frac{X^\alpha}{\alpha!},\quad
           \alpha!=\prod_i\alpha_i!,\quad
           v_p(\alpha)=\min_i v_p(\alpha_i),                        \tag{3}
$$

where $I_{s,0}=F_p^s M_s(C)\subset C$ and $I_{0,0}=C$. In particular the defect from ordinary $\mathcal O_F$-divided powers is the direct sum of the actual cofibers $Q_{s,0}=C/I_{s,0}$ in these monomials. Both the coefficient Frobenius and its target are those of QE.

There is a different minimality problem if every stage must be scaled by one rational number, keeping its entire q-Witt congruence pattern after scaling. In §4 we obtain the sharp respective scalar denominators $n!$ and $(n!)^2$ for the two operations.

## 2. Primitive splitting under closure

The terms of (1) form an algebra containing the prescribed stages by the ordinary integral ghosts. Those of (2) give an algebra closed under the required divided powers. To verify the latter assertion on a generator of $P_k$, the scalar needed to write its $a$-th divided power in the corresponding factorial basis is

$$
\frac1{a!}\prod_i\frac{(a h_i)!}{(h_i!)^a}.
$$

Every factor is integral and any one with $h_i>0$ is divisible by $a!$, by counting ordered partitions into $a$ blocks of size $h_i$ and forgetting their order. The sum identity for divided powers gives the assertion for linear combinations, also with coefficients in $O_m$ and for finite sums of positive weights.

To see minimality, fix $n$ and proceed by increasing divisors $m\mid n$. Put $k=n/m$. The vector $\tau_m(x)$ for $x\in E$ has value $x^{m/l}$ at conductor $l\mid m$, with the power in the symmetric algebra. It belongs to $T_m$ by the local homogeneous lifts in the plane note. Products

$$
q^a\prod_i \gamma_{h_i}(\tau_m(x_i)),
                         \qquad \sum_i h_i=k,
$$

have support in divisors of $m$ and the desired generators at the top. Each lower component is integral in the corresponding term of (2), already available as a pure component by induction. Subtract the lower components to isolate the top. This proves minimality of (2). For (1) use ordinary products with each $h_i=1$. The monomials in elements of $E$ generate the symmetric power even as an additive group, since any scalar in $\mathcal O_F$ may be put on one factor. This proves the claimed classification of the two closures.

In particular retaining the original $T_n$ as the exact integral positive weight pieces is incompatible with ordinary multiplication in this ambient algebra. For example even when $F=\mathbf Q$, $E=\mathbf Z X$, the square of the weight-one vector is supported only at $1$ with value $X^2$, whereas the conductor-one intersection of $T_2$ there is $2\mathbf Z X^2$.

## 3. The integral coefficient of a divided power

The definition of $P_k$ localizes over $\mathbf Z_p$. One may use the finite generating list from a $\mathbf Z$-basis and the multinomial identity for every divided power. Equivalently local changes of basis over $\mathbf Z_p$ preserve the generated lattice. Passing from $\mathcal O_F\otimes\mathbf Z_p$ to its product factors separates the local calculation. Mixed products of elements supported in different factors vanish in the symmetric algebra over $F\otimes\mathbf Q_p$, and each factor can itself be used as input.

For a single coefficient ring $C$ and $k\ge1$ let $B_k(C)=k!P_k(C)$. Put $h=v_p(k)$. By the ordinary q-Witt generators on the lowest ghost,

$$
I_{h,0}=\sum_{a=0}^h p^{h-a}
                     \langle y^{p^a}:y\in C\rangle_{\mathbf Z_p}.
                                                                    \tag{4}
$$

A generator of $B_k(C)$ has the form $\binom{k}{h_1,\ldots,h_t}\prod y_i^{h_i}$. Let $a=\min_i v_p(h_i)$. The multinomial coefficient is divisible by $p^{h-a}$, since multiplication by $h_i/k$ leaves an integer for each $i$. The product is a $p^a$-th power. This proves containment in (4). Conversely, the generator $\binom{k}{p^a}y^{p^a}$ uses $1$ in the remaining slots. For $a\le h$ the binomial coefficient has valuation $h-a$, since

$$
\binom{k}{p^a}=\frac{k}{p^a}\binom{k-1}{p^a-1}
$$

and the second factor is a unit. For instance in its product formula $k-i$ has valuation $v_p(i)$ for $0<i<p^a$. This proves $B_k(C)=I_{h,0}$.

In a local basis of $E_v$, expand divided powers of sums and group the factors for each basis variable. The coefficient by $X^\alpha/\alpha!$ is the product span of the $I_{v_p(\alpha_i),0}$ for $\alpha_i>0$. These subrings decrease with the exponent, by Frobenius composition, and contain one. Thus their product span is the largest of the subrings, precisely $I_{v_p(\alpha),0}$. This proves (3). For example $k=p$ on a line at a nontrivially ramified $C$ gives $P_p(C)=I_{1,0}/p!$ with $I_{1,0}$ a proper subring containing one. Hence $P_p(C)$ is not a $C$-module.

For a full-rank change of lattice with local basis $X_i'=\pi^{\lambda_i}X_i$, (3) gives the actual local inclusion on each monomial coefficient

$$
\pi^{\langle\alpha,\lambda\rangle} I_{v_p(\alpha),0}
               \ \subseteq\ I_{v_p(\alpha),0}.
$$

Indeed $\pi^{\langle\alpha,\lambda\rangle}$ is a $p^{v_p(\alpha)}$-th power. The length of this inclusion is $f_v\langle\alpha,\lambda\rangle$ by the field determinant on a full $\mathbf Z_p$-lattice. Summing yields exactly (2) of the plane note at $N=n,b=1$, for the two closures as well. This retains the normalized charge of IR58 on the actual plane.

## 4. Minimal scalar normalizations

Let $a_n$ be positive integers, $a_1=1$. The modules $a_n^{-1}T_n$ together with the weight-zero base form a graded algebra if and only if

$$
\frac{n+l}{\gcd(n,l)}a_n a_l\ \mid\ a_{n+l}
                        \quad(n,l\ge1).                            \tag{5}
$$

They also admit divided powers on the positive ideal if and only if in addition

$$
k\, k!\, a_n^k\ \mid\ a_{kn}
                                    \quad(k,n\ge1).                \tag{6}
$$

To prove this put $g=\gcd(n,l)$. Products of unscaled vectors from weights $n,l$ are supported at divisors of $g$. Their retained tuple is the product of the two Frobenius projections, lying in $\mathscr T_{g,(n+l)/g}(E)$ by the local graded multiplication. Its extension by zero is $V_{(n+l)/g}$ divided by $(n+l)/g$. This proves sufficiency of (5). For necessity, by the strict sequences of the plane note the intersection of $T_{n+l}$ with the indicated support is exactly $V_{(n+l)/g}\mathscr T_{g,(n+l)/g}(E)$. Test on $\tau_n(x),\tau_l(x)$ with $x$ a primitive basis vector locally at a chosen place, which may be chosen globally integral by reduction modulo that place. Their projected product has primitive coefficient $x^{(n+l)/g}$ at $g$. Thus the displayed scalar divisibility is forced at every prime. For a $k$-th divided power the corresponding support consists of divisors of $n$, with extension factor $k$ and divided-power denominator $k!$. The same test proves necessity and sufficiency of (6) on homogeneous vectors. The sum identity extends this to all finite sums of positive weights.

**Theorem 2.** In the divisibility order the minimal scalar lists are $a_n=n!$ for multiplication and $a_n=(n!)^2$ for multiplication and divided powers.

Indeed $(n+l)/g$ divides $\binom{n+l}{n}$ by multiplying this coefficient by $n/(n+l)$ and reducing the fraction. This verifies (5) for both lists. Taking $l=1$ shows that every list satisfying (5) is divisible by $n!$ termwise. For the square list the quotient in (6) equals

$$
\left(\frac{(kn)!}{(n!)^k k!}\right)^2 (k-1)!,
$$

an integer by the same partition count as in §2. Conversely for any prime $p$, (6) with $k=p$ gives

$$
v_p(a_{p^{i+1}})\ge p\,v_p(a_{p^i})+2 .
$$

It follows that $v_p(a_{p^i})\ge2v_p((p^i)!)$. Adding the base-$p$ digits of $n$ by (5) and using Legendre's formula gives $v_p(a_n)\ge2v_p(n!)$. This proves minimality.

These scalar lists give closures with the specified shape at every degree. They need not equal the smallest closures (1)–(2), which have no such shape restriction.

## 5. Infinite norms and finite degrees

Use the sum of squares over all root and field coordinates in each weight, with the symmetric Hilbert quotient metrics as in the plane note. This is $\sqrt n$ times its Parseval norm in weight $n$, fixed independently of any point. At infinity multiplication on two positive homogeneous weights is contractive and the $k$-th divided power has norm at most $\|x\|^k/k!$. In fact multiplication of symmetric powers is a quotient contraction on the tensor product. Sum its squared estimates over the common root coordinates and use the product of the two full sums as an upper bound. The same argument applies to powers. With the Parseval norms instead, the multiplication bound acquires the factor $\sqrt{nl/(n+l)}$. The divided-power operations on the positive ideals in (2) and in the square scalar list are integral at every finite prime.

Write $d_k=\binom{k+r-1}{r-1}$, $A_k=kd_k/r$, $C_{k,r}=\frac12\sum_{|\alpha|=k}\log\binom{k}{\alpha}$ as in the plane note. Define

$$
L_{k,r}(F)=\frac1d\sum_{p\mid k}\sum_{v\mid p}\log p
          \sum_{|\alpha|=k}\ell_{\mathbf Z_p}Q_{v_p(\alpha),0}(\mathcal O_{F_v}),
 \qquad Q_{0,0}=0 .
$$

Then with $k=n/m$ and $\Delta_m=\log m-\sum_{p\mid m}\log p/(p-1)$,

$$
\frac{\widehat{\deg}_{\mathbf Q}\mathcal P_n}{d}
     =\sum_{m\mid n}\varphi(m)\left[
      A_k\widehat{\deg}_F E+d_k\log(k!)-C_{k,r}
        -\frac{d_k}{2}(\delta_F+\Delta_m)-L_{k,r}(F)\right].         \tag{7}
$$

Indeed the ordinary $\mathcal O_F$-divided-power lattice in a local basis is generated by $X^\alpha/\alpha!$. Its degree increases from the symmetric power by $\sum_{|\alpha|=k}\log(\alpha!)=d_k\log(k!)-2C_{k,r}$. Formula (3) then subtracts the indicated cofiber contribution. Restriction to $\mathbf Z$ and tensoring with the cyclotomic integers yield the two discriminant terms. For $\mathcal B_n$ use the same formula replacing $d_k\log(k!)-C_{k,r}-L_{k,r}(F)$ by $C_{k,r}$.

In particular the cost of retaining the actual Frobenius coefficients has a field-independent estimate

$$
0\le L_{k,r}(F)
   \le\frac1d\sum_{p\mid k}\sum_{v\mid p}
           f_v(e_v-1)\log p\sum_{a=1}^{v_p(k)}d_{k/p^a}
   \le d_k\log k .                                                 \tag{8}
$$

The first bound uses $\ell Q_{s,0}\le sf_v(e_v-1)$ and counts the monomials divisible by $p^a$ in every exponent. The last uses $\sum_{v\mid p}e_vf_v=d$. If $r\ge2$ then

$$
\frac{\sum_{m\mid n}\varphi(m)L_{n/m,r}(F)}
      {A_{n,1,r}}
           \le \frac{2r\,\tau(n)\log n}{n},                        \tag{9}
$$

where $\tau(n)$ is the divisor count. Indeed $d_k/d_n\le(k+1)/(n+1)\le2k/n$ for $1\le k\le n$, $A_{n,1,r}\ge nd_n/r$, and $\varphi(m)k\le n$. The right side tends to zero for fixed $r$, uniformly in the field. For any rank, including one, the normalized cost is at most $r\log Q/Q$ with $Q$ as in (10) of the plane note, by the same weighted Jensen bound. This tends to zero along prime-power towers.

These calculations separate the factorial, cyclotomic and arithmetic terms. They show which coefficient corrections a divided-power operation must retain and how the actual charge behaves. They do not prove an independent geometric upper bound for the moving determinant. In particular forgetting the cross-conductor gluing after taking the closure is a mathematical effect of the stated multiplication, not a construction of compatible maps on a supported comparison with different multiplication laws.

## 6. Exact checks

The [verifier](../../computations/CP-IR65/check_planes.py) with the dependencies in §8 of the plane note also tests (3) by independently expanding the ordinary divided powers in the integral field power basis. It compares their coefficient subgroup with the bottom q-Witt Frobenius image modulo $p^{v_p(\alpha)}$ by computing both image lengths and the length of the joint span. Both subgroups contain $p^{v_p(\alpha)} C$, by a single first-order slot in a coordinate of least valuation and by (4), respectively. Thus the comparison is exact. Use the same $p,e,u,r$ as in the plane note, $1\le k\le12$ divisible by $p$, and all $|\alpha|=k$ with $v_p(\alpha)\ge1$. All 1710 subgroup tests passed. The scalar divisibilities for the two proposed lists also passed for $n+l\le100$ and $kn\le160$ with $n<100$. These checks use Python 3.12.14 and no external packages.

[Homogeneous stages](67-qwitt-planes.md) · [Checkpoint](../../checkpoints/CP-IR65-qwitt-planes.md)
