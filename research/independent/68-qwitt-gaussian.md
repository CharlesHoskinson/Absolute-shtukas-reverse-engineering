# IR66 — Gaussian divided powers retaining the q-Witt congruences and the exact Frobenius image

**F0.7, F0.7a, BN-01, BN-02, BN-09.** We use the [homogeneous lift](67-qwitt-planes.md) and [the graded closure calculation](67a-qwitt-divided.md). The latter showed that ordinary multiplication of positive weights embedded by zero outside their native supports separates the cyclotomic components in the integral closure under the operations. Here we retain the original integral lattices, with a Gaussian binomial in the multiplication. The fixed-stage operations generate every iterated Frobenius image by integral divided powers and a base-$p$ digit formula. We give both the global image equality and the sharp factorial normalizations for the indicated class of operations. No external Diophantine estimate is used. Independent review is pending.

## 1. Two integral divided-power structures

Keep $F,E,d,r$ and the ghost notation of the plane note. For $N\ge1$, $w>0$ define the entire weight-$w$ lattice at level $N$ by

$$
\mathcal H_{N;w}(E)=V_{N/g}\mathscr T_{g,w/g}(E),
                         \qquad g=\gcd(N,w).                       \tag{1}
$$

In the product on the $N$-th roots its support consists of conductors $m\mid g$, with polynomial degree $w/m$. The map $V_{N/g}$ multiplies the indicated entries by $N/g$ and fills the others by zero. At weight zero use $\mathcal H_{N;0}=\mathscr M_N$. Write $R_N=\mathbf Z[q]/(q^N-1)$. The positive parts have only finite sums of weights.

Use the Gaussian binomial and multinomial polynomials

$$
G_{u,v}(q)=\binom{u+v}{u}_q,\qquad
 G_{a;u}(q)=\binom{au}{u,\ldots,u}_q .
$$

Our convention is $[l]_q!=\prod_{i=1}^l(1+\cdots+q^{i-1})$. For homogeneous elements of weights $u,v$ consider

$$
x\star_e y=G_{u,v}(q)^e xy,\qquad
       \gamma_a^{(e)}(x)=\frac{G_{a;u}(q)^e}{a!}\,x^a
                     \quad(u>0).                                 \tag{2}
$$

The products on the right are componentwise polynomial products. The divided powers on finite sums are extended by the usual sum identity.

**Theorem 1.**

1. On $\bigoplus_{w\ge0}\mathcal H_{N;w}(E)$ at every fixed level, take $e=1$. The product and divided powers of (2) are integral. The ordinary q-Witt projections $F_p$ are divided-power algebra maps preserving weights. Verschiebung satisfies the projection formula and $\gamma_a^{(1)}(V_p x)=p^{a-1}V_p\gamma_a^{(1)}(x)$ for homogeneous $x$. Every integral bundle map acts functorially.
2. On the single graded object with weight-zero base $\mathbf Z[q,q^{-1}]$ and weight-$n$ lattice $T_n=\mathscr T_{n,1}(E)$ extended by zero to all conductors, $e=1$ gives integral multiplication. Taking $e=2$ gives integral multiplication and divided powers. Thus both structures use the actual congruences of $T_n$. The divided power at $e=1$ can fail on this second object.
3. At a primitive conductor $m$ the normalization by $1/((w/m)!)^e$ carries these structures to ordinary products and divided powers. With the resulting sum-of-squares norms, all homogeneous multiplications have operator norm at most one, all homogeneous divided powers satisfy $\|\gamma_a(x)\|\le\|x\|^a/a!$, and in the fixed-stage tower $F_p$ has norm at most one and $V_p$ has norm $p$ when its source is nonzero. The normalizations have minimal positive integral denominators in the class of diagonal changes depending only on the polynomial degree in that component, normalized to one in degree one.

The two settings differ. On a fixed stage every lower-supported lattice already contains its native $V$ multiplier. On the single graded object the two factors start at their own levels. This changes the required exponent of the Gaussian coefficient.

## 2. Integrality of the Gaussian scalars

For $m\mid u,v$ the Gaussian specialization at any primitive $m$-th root is

$$
G_{u,v}(\zeta_m)=\binom{(u+v)/m}{u/m}.                \tag{3}
$$

This follows by cancelling the common numbers of factors vanishing at $\zeta_m$ in the factorial ratio. The factors with indices not divisible by $m$ cancel by counting complete blocks and the remaining ratios are obtained by differentiating $1-q^{mi}$ at the primitive root. The same proof gives the multinomial identity. The polynomials themselves have integer coefficients, for example by the Gaussian binomial recurrence.

The following elementary congruence accounts for the divided powers:

$$
G_{a;u}(q)/a!\ \in R_u .                        \tag{4}
$$

Here and below such a statement means that the rational scalar tuple is integral in the specified group ring. In fact at conductor $m\mid u$ its value is

$$
H_a(k)=\frac{(ak)!}{a!(k!)^a},\qquad k=u/m.
$$

This is integral by counting partitions into $a$ unlabeled blocks of size $k$. For every prime $p$,

$$
\frac{H_a(pk)}{H_a(k)}
         =\prod_{i=1}^a \prod_{\substack{1\le s\le pk\\p\nmid s}}
                  \left(1+\frac{(i-1)pk}{s}\right)
         \equiv 1\pmod{p^{1+v_p(k)}} .                              \tag{5}
$$

To check the product write $(ak)!/(k!)^a=\prod_{i=1}^a\binom{ik}k$ and cancel the factors with $p\mid s$. This is an identity of $p$-adic rational numbers, including when $p\mid a!$. It implies both the successive scalar congruences and invariance of $v_p(H_a(k))$ under replacing $k$ by $pk$.

Indeed at $p^j\parallel u$ fix the prime-to-$p$ conductor $n\mid u/p^j$. The values from its highest to its lowest $p$ layer are $H_a(c p^l)$ with $c=u/(p^j n)$ and $0\le l\le j$. The difference at step $l$ is divisible by $p^l$. Such a scalar tuple is in the ordinary local group ring. Start with the highest value and add $V_p^l$ of the constant difference divided by $p^l$ for $1\le l\le j$. The $n$ factors split integrally at $p$. At primes away from $u$ all components already split. This proves (4).

For multiplication across levels a second divisibility is needed. With $g=\gcd(u,v)$,

$$
\frac g{u+v}G_{u,v}(q)\ \in R_g.                    \tag{6}
$$

For a direct proof use the subset expansion

$$
G_{u,v}(q)=\sum_{|A|=u}
                   q^{\sum_{a\in A}a-u(u-1)/2},
            \quad A\subseteq\{0,\ldots,u+v-1\}.
$$

This expansion follows from the same recurrence. Rotation of a subset by one modulo $u+v$ preserves the exponent modulo $g$. Its stabilizer in the cyclic group has order dividing both $u$ and $u+v$, since the subset is a union of free stabilizer orbits. Hence every orbit size is divisible by $(u+v)/g$. Summing the coefficients in each residue class gives (6).

## 3. Proof of the two algebra statements

At fixed $N$ the ordinary product of (1) is integral. For $p^j\parallel N$ and a fixed prime-to-$p$ conductor $n\mid N/p^j$, the weight-$w$ part is zero if $n\nmid w$. Otherwise it is the entire local polynomial weight $w/n$ from §7 of the plane note, tensored with $O_n\otimes\mathbf Z_p$. This follows from (1), since the extra prime-to-$p$ multipliers are units. Thus integrality follows from the q-Witt ring of the symmetric algebra. Equivalently, writing $g_u=\gcd(N,u)$ and $g_v=\gcd(N,v)$, the product on the common conductor set has an available scalar
$(N/g_u)(N/g_v)$ divisible by $N/\gcd(g_u,g_v)$. The same local description gives the integral maps $F_p,V_p$ in all weights.

Now $G_{u,v}$ is integral. For $x$ of weight $u$ the product $x^a$ has support on divisors of $\gcd(N,u)$. By (4) the scalar for $e=1$ in the divided power is integral there and may be lifted through $R_N\to R_{\gcd(N,u)}$. Different lifts act identically. Thus (2) preserves the actual fixed-stage lattices. Associativity and the divided-power identities hold rationally by the diagonal normalization in (3) and hence hold integrally. Projection preserves the weights and the scalar polynomials. On the retained roots $V_p$ multiplies by $p$, giving the asserted formulas for $V_p$. Graded functoriality is immediate from the symmetric algebra maps.

Across the separate stages $T_n$ the product of $x\in T_u$, $y\in T_v$ is supported at divisors of $g=\gcd(u,v)$. By Frobenius projection their ordinary product there belongs to $\mathscr T_{g,(u+v)/g}$. To extend it to $T_{u+v}$ it suffices to supply the $V_{(u+v)/g}$ multiplier. This is exactly (6), and it also works for $G_{u,v}^2$. For the $a$-th divided power with $e=2$, the extension multiplier is $a$, and the scalar left at the old level is

$$
\frac{G_{a;u}(q)^2}{a!a}
              =(a-1)!\left(\frac{G_{a;u}(q)}{a!}\right)^2\in R_u
$$

by (4). This proves the integral assertion. For $e=1$ take a generator in weight one for $F=\mathbf Q$, $E=\mathbf Z X$. Its second divided power at conductor one has value $X^2$, which is not divisible by the required $V_2$ multiplier.

## 4. Metrics, optimality and the arithmetic modification

Use the sum of squares over field embeddings and primitive roots with the symmetric Hermitian quotient norm, scaling that norm at conductor $m$ in weight $w$ by $1/((w/m)!)^e$. By (3) these changes conjugate (2) to ordinary multiplication and $x^a/a!$ on the rational components. Symmetric multiplication is a contraction from the Hilbert tensor product, and keeping only the equal-root and equal-field-embedding factors is an orthogonal projection. This proves the multiplication and divided-power estimates. The maps $F_p$ and $V_p$ retain the same weights and component norms. The latter is multiplication by $p$ followed by extension by zero. The claims on their norms follow.

For optimality let $a_k$ be positive integer denominators in degree $k$ with $a_1=1$, and conjugate ordinary multiplication and divided powers by $x_m\mapsto x_m/a_{w/m}$. On fixed stages use $N=1$ and the $k$-th divided power of a basis vector. Its unnormalized value is $a_k X^k/k!$, forcing $k!\mid a_k$. Across the separately supported stages, test on Teichmüller monomials in one variable over $\mathbf Z$. The component at conductor one of their product in weights $u,v$ is $a_{u+v}/(a_u a_v)$ times the monomial. It is supported, as a tuple, on the divisors of $g=\gcd(u,v)$, so this component must be divisible by $(u+v)/g$ by the strict $V$ sequences. The same test on the $k$-th divided power forces $a_{ku}/(k!a_u^k)$ to be divisible by $k$. These are exactly (5) and (6) of the closure note. Its Theorem 2 gives $(n!)^2\mid a_n$. Both minima are attained by (2).

The finite modification of any plane from the plane note is unchanged. For example, with $g=\gcd(N,w)$ the index multiplier in (2) of that note is $A_{g,w/g,r}$. The change of degree from its Parseval formula (9) at level $g$ to the present weight $w$ is

$$
-dD_{g,w/g,r}\log(N/\sqrt g)
         + ed\sum_{m\mid g}\varphi(m)d_{w/m}\log((w/m)!).
                                                                    \tag{7}
$$

Here $e$ is the exponent of (2), not a ramification index. The first term comes from $V_{N/g}$ and the unnormalized root sum, the second from the factorial per polynomial degree. Both depend only on the ranks and degrees. They cancel between an original and a modified lattice of the same rank.

## 5. The local Frobenius image from divided powers

Use $e=1$ at a fixed stage, denote the product by $\star$ and its divided powers by $\gamma$. Work first at a single $p$-adic field $C$ in the notation $T_{j,b}(L)$ of the plane note, over $R_{p^j}\otimes\mathbf Z_p$. Its weight is $p^j b$. Write $s_p(b)$ for the sum of the base-$p$ digits of $b$. For $t\ge1$ put

$$
h_t(b)=\frac{p^t-1}{p-1}(s_p(b)-1).
$$

On this piece

$$
\gamma_{p^t}(x)=p^{h_t(b)}U_{j,t,b}\,x^{p^t},
             \qquad U_{j,t,b}\in(R_{p^j}\otimes\mathbf Z_p)^\times .\tag{8}
$$

Indeed the scalar at conductor $p^i$ is $H_{p^t}(p^{j-i}b)$. Legendre's formula gives $v_p(H_{p^t}(b))=h_t(b)$. After division by the displayed power of $p$, (5) still gives the full sequence of congruences since it is a ratio congruence. All the remaining scalar values are units, so the scalar acts invertibly on the integral group ring by its unit determinant. This proves (8).

The factor in (8) vanishes modulo $p$ unless $b$ is a power of $p$. Nevertheless no division by $p$ is needed for an exact construction of the Frobenius image.

**Theorem 2.** Write $b=\sum_{i=1}^s p^{l_i}$ with $s=s_p(b)$, repeating each exponent according to its digit. For $a\ge1$ the image of
$F_p^a:T_{j+a,b}(L)\to T_{j,p^a b}(L)$ equals

$$
p^a T_{j,p^a b}(L)
    +\sum_{t=1}^a p^{a-t}\left\langle
        \mathop{\star}_{i=1}^s \gamma_{p^t}(x_i):
                x_i\in T_{j,p^{l_i+a-t}}(L)
                       \right\rangle_{R_{p^j}\otimes\mathbf Z_p}.   \tag{9}
$$

At a single gap this uses exactly the required arity. More generally, for a product of $\gamma_{p^t}$ on inputs of positive degrees $b_i$ summing to $p^{a-t}b$, the coefficient on the ordinary product of powers is a unit if and only if all $b_i$ are powers of $p$ and their sum has no carries. Otherwise that product is zero modulo $p$ in the receiving lattice. The unit case uses exactly $s$ inputs.

**Proof.** The product in (9) is a scalar times the ordinary product $\prod x_i^{p^t}$. The scalar is the product of the scalars in (8) and the Gaussian multinomial on the resulting weights. By (3) its latter factor has $p$-valuation

$$
\frac{\sum_i s_p(b_i)-s_p(\sum_i b_i)}{p-1}
$$

in every ghost, by Legendre's formula. Its ratios satisfy the congruence (5) as well. In fact any ordinary multinomial with all slots multiplied by $p$ has the corresponding ratio congruence modulo $p^{1+l}$ when all initial slots are divisible by $p^l$. Write it as a product of binomials and cancel the factors at multiples of $p$ in each binomial, exactly as in (5). Thus after removing the common $p$-power the scalar belongs to the unit group. Together with (8) this proves the criterion and, for the chosen digits, gives a unit.

For the inclusion in the actual Frobenius image use first the ordinary-power assertion

$$
x^{p^t}\in F_p^t T_{j+t,c}(L)
                        \quad\text{for every }x\in T_{j,c}(L).      \tag{10}
$$

Indeed expand $x$ as a sum of scalar multiples of the generators $q^v V_p^l\tau_{j-l}(y)$ of (4) of the plane note, for $y$ of degree $c p^l$. Every generator raised to $p^h$ lies in $F_p^h T_{j+h,c}$. For $l=0$ lift the Teichmüller element directly and use that Frobenius fixes $q$. For $l>0$ its power is divisible in the appropriate homogeneous piece by $p^{l(p^h-1)}$, hence by $p^h$, by the multiplication rule for $V_p^l$. Such multiples come from $F_p^h V_p^h$. For a term in the multinomial expansion with multiplicities $m_i$ summing to $p^t$ use $h=\min_i v_p(m_i)$ on its nonzero slots. Its coefficient is divisible by $p^{t-h}$, as in §3 of the closure note. Lift the product of the powers through $F_p^h$ and then use $V_p^{t-h}$ on that lift to account for the remaining factor $p^{t-h}$. All operations preserve total weight. This proves (10).

Apply (10) to the inputs of (9), multiply their antecedents and apply $V_p^{a-t}$, giving the desired inclusion. The coefficient ring acts on the image by the surjectivity of the base group-ring projection. For the reverse inclusion lift a basis of monomials successively in the strict $V_p$ filtration of $T_{j+a,b}$. Terms from $V_p^a$ give the first summand. For $1\le t\le a$ the remaining projected generators, omitting powers of $q$, are

$$
p^{a-t}\tau_j(y^{p^t}),\qquad
       y\text{ a monomial of degree }p^{a-t}b
                  \text{ with a coefficient in } C .
$$

Factor $y$ into monomials of degrees $p^{l_i+a-t}$, putting its coefficient on one of them. Use their Teichmüller lifts as the inputs in (9). Multiplicativity of Teichmüller representatives and the unit computation yield each projected generator. This proves the equality. $\square$

In particular at $b=1$ one divided power at each indicated order together with its span suffices. For $b$ not a power of $p$, using only a single $\gamma_p$ at gap one would miss a nonzero top class, since (8) would give only multiples of $p$ and $\tau_j(X_1^{pb})$ is in the image.

## 6. A simultaneous integral formula for all levels and all indices

Return to arbitrary $N,w>0$ and to the fixed-stage structure of Theorem 1 with $e=1$. Write $H(w)=\mathcal H_{N;w}(E)$ and use $F_h$ for the projection from level $Nh$ to $N$. It preserves $w$. For a prime power $p^a$, write

$$
N=p^j L,\quad p\nmid L,\qquad
   c=\min(j+a,v_p(w))-\min(j,v_p(w)).
$$

When $c>0$, set for each $n\mid\gcd(L,w)$

$$
\beta_n=\frac{w}{n p^{j+c}}
              =\sum_{i=1}^{s_p(\beta_n)}p^{l_{n,i}},
       \qquad u_{n,i,t}=n p^{j+c-t+l_{n,i}}\quad(1\le t\le c).
$$

These are integers because $c>0$ implies $v_p(w)\ge j+c$. As before the summands record the base-$p$ digits with repetitions.

**Theorem 3.** Form the submodule of $H(w)$

$$
\mathcal P_{p^a}(w)=p^aH(w)+
   \sum_{n\mid\gcd(L,w)}\sum_{t=1}^c p^{a-t}\left\langle
       \mathop{\star}_{i=1}^{s_p(\beta_n)}\gamma_{p^t}(x_i):
                   x_i\in H(u_{n,i,t})\right\rangle_{R_N}.         \tag{11}
$$

With $c=0$ the sum is empty. Then

$$
\begin{aligned}
 F_{p^a}\mathcal H_{Np^a;w}(E)&=\mathcal P_{p^a}(w),\\
 F_h\mathcal H_{Nh;w}(E)
     &=\bigcap_{p^a\parallel h}\mathcal P_{p^a}(w)
       =\sum_{p^a\parallel h}\frac h{p^a}\mathcal P_{p^a}(w)
                         \qquad(h>1).                            \tag{12}
 \end{aligned}
$$

In particular all these images are constructed inside one finite-level graded divided-power algebra. No auxiliary field extension or rational saturation is required. The construction commutes with the maps induced by integral linear maps of bundles, in the sense that they send the specified submodules into one another. The formulas apply separately to a plane and to either of its full-rank modifications in §6 of the plane note.

**Proof.** Each term in the first equality of (12) contains $p^aH(w)$, using $F_{p^a}V_{p^a}=p^a$. It suffices to compare over $\mathbf Z_p$. The ring $R_N\otimes\mathbf Z_p$ splits over the prime-to-$p$ conductors $n'\mid L$, with factors

$$
(R_{p^j}\otimes\mathbf Z_p)
              \otimes_{\mathbf Z_p}(O_{n'}\otimes\mathbf Z_p).
$$

Use the integral projectors from this splitting. The coefficient field factors at $v\mid p$ likewise split for the bundle. Inputs in (11) can be taken from the completed lattices when computing its completion. Indeed the integral inputs are dense, the expressions are continuous polynomial maps over $\mathbf Q_p$ with integral outputs, and the completed span is a closed submodule of a finite free $\mathbf Z_p$-module. Thus one may also choose inputs supported at just one $v$.

Fix $v$ and $n'$. Suppress the auxiliary factor $O_{n'}\otimes\mathbf Z_p$. A weight $w$ is present only if $n'\mid w$. In that case the source and target are the full local weights $w/n'$ at levels $j+a$ and $j$. For $c=0$ their stable $V_p$ coordinates differ by $V_p^a$, so projection has image $p^a$ times the target. For $c>0$ the map is

$$
V_p^{a-c}T_{j+c,\beta_{n'}}(E_v)
                \longrightarrow T_{j,p^c\beta_{n'}}(E_v),
$$

hence it is $p^{a-c}F_p^c$ in the indicated source coordinates. In (11) take $n=n'$. The $i$-th input has local degree $p^{c-t+l_{n',i}}$ at the highest $p$ layer. At each root the Gaussian scalars coincide with the corresponding local scalars by (3). Therefore these terms and $p^a H(w)$ generate precisely the local image by Theorem 2. Tensoring that argument by the auxiliary factor is valid. For the inclusion (10) the coefficients in this factor lift through the group-ring projection. For generation, inputs already defined before tensoring suffice, followed by multiplication by the auxiliary factor.

Terms for other $n$ vanish here unless $n'\mid n$, since $n'$ is prime to $p$. When $n'\mid n$, the input degrees are $(n/n')p^{c-t+l_{n,i}}$. By (10) each ordinary $p^t$-th power has a Frobenius lift. Their product, multiplied by the integral Gaussian and divided-power scalars and by $p^{a-t}$, therefore belongs to $p^{a-c}F_p^c T_{j+c,\beta_{n'}}(E_v)$, using $V_p^{c-t}$ on the product of lifts. Thus the extra terms preserve the equality. This proves the first assertion.

For $p^a\parallel h$, projection in all other prime indices is surjective over $\mathbf Z_p$ by its right inverse given by the corresponding $V$ divided by $h/p^a$. This gives the intersection formula. Every summand of the last expression in (12) is in the intersection, since $\mathcal P_{q^b}$ contains $q^b H(w)$. At $p\mid h$ the summand for $p$ already gives the full local intersection. Away from $h$ both sides equal the entire lattice. This proves (12). $\square$

Consequently the finite cofiber for a composite projection is canonically the direct sum of the prime-power cofibers $H(w)/\mathcal P_{p^a}(w)$. At a single $p$, its local constituents in monomial coordinates are those of (11) of the plane note when $v_p(w)\ge j+a$. For smaller $v_p(w)$ use the same coefficient formula with $l=\min(j,v_p(\alpha))$ and $c_\alpha=\min(j+a,v_p(\alpha))-l$ at $|\alpha|=w/n'$. Indeed the comparison of the two monomial multipliers in (6) of that note is unchanged. The integer $c$ of (11) here bounds $c_\alpha$ from above. Thus the explicit divided-power calculation retains even the ramified coefficient subgroups, including their dependence on the coefficient ring.

## 7. Exact checks

Run `python3 -B computations/CP-IR66/check_gaussian.py` at the repository root. [The verifier](../../computations/CP-IR66/check_gaussian.py) imports the routines of [IR55](../../computations/CP-IR55/check_qwitt.py), [IR65](../../computations/CP-IR65/check_planes.py) and [IR62](../../computations/CP-IR62/check_slopes.py). The program uses the Gaussian recurrence with cyclic reduction of the entire coefficient list. For $1\le u,v\le36$ it checks (6) on 1,296 pairs. For $1\le u\le36$, $1\le a\le12$ and $au\le144$ it checks (4) and the extra divisibility for $e=2$ on 289 pairs. There are also 326 tests of the exact valuation and residual unit of (8) from the polynomial coefficients, and 5,096 tests from ordinary factorials of the digit criterion with up to five inputs and total degree at most ten, together with the ratio congruences at the layers computed.

Finally take $p\in\{2,3,5,7\}$, $0\le j\le2$, $1\le a\le3$, $1\le b\le10$, $bp^{j+a}\le144$, $p^j\le12$ and any monomial with $1\le c_\alpha\le a$. Use coefficient rings $\pi^e=p(1+u\pi)$ with $1\le e\le5$ and $u=0,1$ with $u=0$ in degree one. Here $e$ denotes ramification index. The test forms the divided-power products on digit monomials, putting the coefficient $\pi^i$ on the first input for $0\le i<e$ and using $1\le t\le c_\alpha$. It evaluates each full Gaussian coefficient by cyclotomic polynomial remainder, takes all translates by $q$, and solves in the receiving q-Witt basis. It compares with a direct matrix of the coefficient projection times $p^{a-c_\alpha}$ by computing both subgroup lengths and the length of their sum modulo $p^a$. Equality of all three lengths is equality of these two subgroups. All 2,502 comparisons passed including 838 with $p\mid e$. For $c_\alpha=0$ the two sides already agree using $p^a$ times the receiving lattice. The checks test the digit generators used for surjectivity on these examples. The uniform inclusion for arbitrary inputs and the simultaneous result use the proof above.

[Checkpoint and tests](../../checkpoints/CP-IR66-qwitt-gaussian.md)
