# IR57 — All wild q-Witt Frobenius cofibers by a finite recurrence

**BN-02, F0.7. Proved on the q-Witt inputs of [IR55](57-qwitt-euler.md), pending independent review.** We compute the entire additive Smith decomposition at **all gaps and receiving levels for every local number field**. The size of the coefficient calculation is bounded in terms of the local field alone. In particular it need not grow with the number of cyclotomic sheets. [IR55a](57a-qwitt-smith.md) gave a tame algorithm and a pair of wild fields where the different did not determine the answer. Here we retain the arithmetic of the wild carries.

Besides computing the actual cofibers, this computes the positive odd periodic Tor groups as additive groups at each stage, and the length of each error in the interval comparison of [IR56](58-qwitt-trace.md). The recurrence does not identify their transition maps with each other.

## 1. Statement

Let $C$ be a local integer ring over $\mathbf Z_p$, with ramification index $e$, residue degree $f$ and unramified coefficient ring $U$. Write $M_j=q\text{-}W_{p^j}(C)$, $I_{j+h,j}=F_p^hM_{j+h}$, $Q_{j+h,j}=M_j/I_{j+h,j}$, $j\ge0$, $h\ge1$. All lengths below are over $\mathbf Z_p$. Put

$$
B_s(j,h)=\ell\big((p^s I_{j+h,j}+p^h M_j)/p^h M_j\big)
              \qquad(0\le s\le h).
$$

**Theorem 1.** For every $s,h$ there is an effectively computable, eventually periodic sequence of integers $0\le a_i\le efh$ such that

$$
B_s(j,h)=\sum_{i=0}^j\varphi(p^{j-i})a_i .                        \tag{1}
$$

Here $\varphi(1)=1$. Set $g_0=efp^j$ and $g_k=B_{k-1}(j,h)-B_k(j,h)$ for $1\le k\le h$. Then

$$
Q_{j+h,j}\simeq
 \bigoplus_{k=0}^{h-1}
       (\mathbf Z/p^{h-k}\mathbf Z)^{g_k-g_{k+1}} .                 \tag{2}
$$

In particular each normalized multiplicity $(g_k-g_{k+1})/p^j$ has a rational limit with error $O_{C,h}(p^{-j})$. The unnormalized multiplicity differs from its limiting multiple of $p^j$ by an eventually periodic rational number.

For a fixed field one need only compute the sequences at gaps through $H=2c+1$, where $c$ is the least nonnegative integer with $p^c(p-1)\ge e$. For $h\ge H$, add $h-H$ to every positive exponent in the list for $H$ and retain the multiplicities. This last assertion is uniform in $j$. For any $h\le H$ choose $L\ge2$ with

$$
p^L\ge e(h+L+1).
$$

One can work with subgroups of a fixed module over $\mathbf Z/p^{h+L}$ of rank $f(1+L(e-1))$, using an Eisenstein equation over $U$ modulo $p^{h+2L+2}$. The precision and the number of blocks are $O(1+\log_p(e))$ by taking the smallest such $L$. This bounds the state size. We make no small-period or optimal complexity assertion.

## 2. Stripping off one cyclotomic layer

We use *ordinary* infinite $p$-typical Witt vectors $\mathcal W=W(C)$ as an auxiliary additive group. Its shifts $\mathsf F,\mathsf V$ act on ghosts $(w_0,w_1,\ldots)$ by dropping the first entry and by prepending zero and multiplying by $p$, respectively. Here $[y]$ has ordinary ghosts $y^{p^i}$. The ghost map is injective, the initial entry maps onto $C$ with kernel $\mathsf V\mathcal W$, and $\mathsf F\mathsf V=p$. These are the classical integral Witt identities. Equivalently one can work with the sequences

$$
w_i=\sum_{l=0}^i p^l y_l^{p^{i-l}},\qquad y_l\in C .
$$

Additivity and Frobenius stability follow from ordinary Witt addition and $\mathsf F[y]=[y^p]$, $\mathsf F\mathsf V=p$. Reduction modulo $p^h$ gives the exact sequence

$$
0\longrightarrow \mathcal W_h
 \xrightarrow{\mathsf V}\mathcal W_h
 \xrightarrow{t} C/p^h C\longrightarrow0,\qquad
             \mathcal W_h=\mathcal W/p^h\mathcal W.                 \tag{3}
$$

Indeed $C$ is torsion-free. This is quotient by the scalar $p^h$ even though $\mathcal W$ itself consists of infinite vectors.

Map $\mathcal W$ to $M_r$ by putting $w_i$ on cyclotomic layer $r-i$ for $0\le i\le r$. Write $\iota_r$ for the map and its reduction modulo $p^h$. It takes $\mathsf V^l[y]$ to $V_p^l\tau_{r-l}(y)$ for $l\le r$ and to zero otherwise. The top projection and its kernel imply that the $\mathbf Z_p[q]$-span of the image is all $M_r$. Moreover

$$
F_p\iota_r=\iota_{r-1}\mathsf F,\qquad
           \iota_r\mathsf V=V_p\iota_{r-1}\qquad(r>0).
$$

This reversal of the ghost indices is important. It uses q-Witt Frobenius at the outer levels.

For a finite additive subgroup $Y\subseteq\mathcal W_h$, let $G_r(Y)$ be the $\mathbf Z_p[q]$-span of $\iota_r(Y)$ modulo $p^h M_r$. Define

$$
{\cal R}(Y)=\mathsf F Y+
              \mathsf V^{-1}(Y\cap\ker t).
$$

The second summand uses the actual inverse in (3). The group stays finite. In fact if $X=\mathsf V^{-1}(Y\cap\ker t)$ then $\mathsf F(Y\cap\ker t)=pX\subseteq X$. Hence $\ell({\cal R}(Y))\le\ell(Y)$.

**Lemma 2.** For $r>0$ the top projection gives an exact sequence

$$
0\longrightarrow G_{r-1}({\cal R}(Y))
 \xrightarrow{V_p}G_r(Y)
 \longrightarrow t(Y)\otimes_{\mathbf Z_p}
                       \mathbf Z_p[q]/\Phi_{p^r}(q)\longrightarrow0.       \tag{4}
$$

**Proof.** The top sequence remains exact after reduction modulo $p^h$ because the integral top quotient is free. The stated image follows by taking polynomial multiples. Divide a polynomial combination by the monic $\Phi_{p^r}$ and collect coefficients in $Y$. In the remainder the powers $1,q,\ldots,q^{\varphi(p^r)-1}$ are independent in the top, so every coefficient of a zero-top combination belongs to $Y\cap\ker t$. These contributions give the second summand under $V_p$, using (3). The multiples of the cyclotomic polynomial give the first by

$$
\Phi_{p^r}(q)\iota_r(y)=V_p\iota_{r-1}(\mathsf F y).
$$

The identity holds since $\Phi_{p^r}$ acts by $p$ at each lower layer and by zero on top. Both kinds of contributions and all their polynomial multiples occur, as $V_p$ commutes with $q$. $\square$

Start with $Y_0=p^s\mathsf F^h\mathcal W_h$ and take $Y_{i+1}={\cal R}(Y_i)$ and $a_i=\ell(t(Y_i))$. Then $G_j(Y_0)$ realizes the subgroup in $B_s(j,h)$. The group $Y_0$ is finite since $\mathsf F^h\mathsf V^h=p^h$ and the quotient by $\mathsf V^h$ has a filtration with $h$ copies of $C/p^h C$. Equation (4) and $G_0(Y)=t(Y)$ prove (1). Equation (2) is the complementary Smith calculation, since $p^h M_j\subset I_{j+h,j}$ and $g_k$ counts the exponents at least $k$ of $I_{j+h,j}/p^hM_j$.

The missing finiteness is more delicate than the length inequality. The ambient group $\mathcal W_h$ need not be finite. We next show that the entire orbit takes values in a *fixed finite subgroup*.

## 3. A finite set of coefficient blocks

Fix a uniformizer $\pi$. Split $C=U\oplus B$, with $B=\bigoplus_{b=1}^{e-1}U\pi^b$. Write $\phi$ for the coefficient Frobenius of $U$. Use the additive section $\sigma:C\to\mathcal W$ of the first ghost with ghosts

$$
T_n\left(\sum_{b=0}^{e-1}c_b\pi^b\right)
       =\sum_{b=0}^{e-1}\phi^n(c_b)\pi^{bp^n}.
$$

It is integral. Indeed the tuple $(\phi^n(c))_n$ belongs to $\mathcal W(U)$ by taking a $\mathbf Z_p$-basis of $U$ consisting of Teichmüller lifts and extending additively. Multiply it by $[\pi^b]$ and sum. In particular $\mathsf F\sigma(u)=\sigma(\phi u)$ on $U$.

For $l\ge L$ and $z\in B$ we have

$$
p^{-l}\mathsf F^l\sigma(z)\in p^h\mathcal W .                      \tag{5}
$$

In fact $p^l/e\ge h+l+1$ for every such $l$. Thus $[\pi^{bp^l}]$ is divisible by $p^{h+l}$ for $b\ge1$. To check this directly, if $v_p(x)\ge m+1$, the ghosts of $p^{-m}[x]$ have valuations at least $i+1$ at index $i$. Successively solving for its ordinary Witt coordinates gives all coordinates in $pC$, since $l+p^{i-l}\ge i+1$ for $l<i$. This proves (5).

For $u\in U$, $z_l\in B$, form a rational ghost sequence

$$
Z(u,z)=\sigma(u)+\sum_{l=0}^{L-1} p^{-l}\mathsf F^l\sigma(z_l).
                                                                    \tag{6}
$$

Call a tuple admissible if this is integral in $\mathcal W$. Take the additive subgroup of classes of all admissible tuples in $\mathcal W_h$. It is finite. Modifying the coordinates of a tuple by multiples of $p^{h+L}$ changes (6) by an element of $p^h\mathcal W$. In particular both admissibility and the class factor through

$$
\mathcal A=(U\oplus B^L)/p^{h+L}(U\oplus B^L).
$$

We do not need to decide admissibility for arbitrary tuples.

**Lemma 3.** This subgroup contains $Y_0$ and is closed under the operation on subgroups in (4).

**Proof.** By subtracting the section of successive top coordinates, every element of $\mathcal W$ is a sum of $\mathsf V^i\sigma(C)$ for $0\le i<h$ and an element of $\mathsf V^h\mathcal W$. Thus $Y_0$ is generated by

$$
p^{s+i}\mathsf F^{h-i}\sigma(y),\qquad 0\le i<h-s,\quad y\in C.   \tag{7}
$$

On $U$ these are unramified terms. For $y\in B$ use $z_{h-i}=p^{s+h}y$ in (6) when $h-i<L$, and use zero otherwise by (5).

The new tuple for $\mathsf F$ is obtained by replacing $u$ by $\phi(u)$ and moving every $z_l$ to slot $l+1$ multiplied by $p$, dropping the last slot and filling slot zero with zero. This uses (5).

Suppose now that $Z=Z(u,z)$ has top

$$
c= u+\sum_{l=0}^{L-1}p^{-l}T_l(z_l)=v+y,\qquad v\in U,\quad y\in B,
                  \qquad c\in p^h C .
$$

Since $\sigma(c)\in p^h\mathcal W$, a representative for the inverse under $\mathsf V$ of the class of $Z$ is

$$
\mathsf V^{-1}(Z-\sigma(c))
            =\frac{\mathsf F Z-\mathsf F\sigma(c)}p .
$$

This is integral by the exact top sequence. In its expression via (6) the unramified term is $\sigma(\phi((u-v)/p))$, using rational extension initially. Here $u-v\in pU$. Indeed in the high ordinary ghosts the terms with $b\ge1$ tend to zero in $C[1/p]$ and the remaining coefficients are $\phi^n(\phi((u-v)/p))$. Since the ghosts are integral and $\phi$ preserves valuations, the coefficient is integral.

The remaining coordinates are given by shifting $z_l$ to slot $l+1$ **without** multiplication by $p$ and subtracting $y$ in slot one, again dropping the last slot by (5). This proves the claimed closure. $\square$

## 4. Effective recurrence and proof of Theorem 1

Use any $\mathbf Z_p$-bases of the coefficient blocks. Work with the finite subgroup of $\mathcal A$ generated by (7), in the indicated representatives. Each row is admissible and its top modulo $p^h C$ is additive on this subgroup. Given the current rows, do the following.

1. Compute the image length of the top and generators for the kernel *on the subgroup of tuples*. This is linear algebra with congruences over a discrete valuation ring.
2. Take the forward shift of every row. On generators of the kernel also use the inverse shift of Lemma 3.
3. Reduce all resulting tuples modulo $p^{h+L}$ and take the subgroup generated by them. Repeat.

At each step the image of the represented subgroup in $\mathcal W_h$ is exactly $Y_i$. Indeed every class with vanishing top can be represented by a tuple in the kernel in step 1. Choosing different lifts or generators has no effect after mapping to $\mathcal W_h$, by the actual operations (3). There is no need to identify two different tuples representing the same Witt class. One can choose deterministic representatives and generators throughout, or stop when the same finite table of generating rows recurs. A canonical generating list exists by enumeration in the worst case. The finite bound on the number of possible subgroups now gives eventual periodicity. This proof includes the case $B=0$.

To check the precision assertion, $T_l$ uses a coefficient Frobenius and powers of $\pi$ reduced by its Eisenstein polynomial. Use the unramified ring with its Frobenius to precision $p^{h+2L+2}$. The divisions in forming the top use at most $L-1$ powers of $p$, and the inverse shift may divide once more. This leaves enough precision to compute the new coordinates modulo $p^{h+L}$. Inputs to the formula can always be chosen as fixed integral lifts of the finite rows. No loss of precision accumulates, since each step returns to representatives in the same finite module. For the size bound, $c\le\lceil\log_p e\rceil$ and $L=O(1+\log_p(e))$ suffices for $h\le H$. For example take $L=2\lceil\log_p e\rceil+5$.

By (1),

$$
p^{-j}B_s(j,h)=(1-p^{-1})\sum_{i<j}p^{-i}a_i+p^{-j}a_j .
$$

The infinite series is rational by eventual periodicity. After multiplying the difference from the limit by $p^j$ we obtain $a_j-(1-p^{-1})\sum_{l\ge0}p^{-l}a_{j+l}$, eventually periodic. This proves the limit and error assertions for (2).

Finally put $B_j^{\rm ram}=M_j/W_j(U)$ as in IR55 and take $N_{j,h}=p^{-h}(I_{j+h,j}/W_j(U))$ there. For $h\ge H$, IR55 §3 gives $N_{j,h}=N_{j,H}\subseteq p^{-c}B_j^{\rm ram}$. Therefore

$$
Q_{j+h,j}=B_j^{\rm ram}/p^h N_{j,H}.
$$

At $H$ every one of the $f(e-1)p^j$ Smith exponents in this ramified quotient is at least $H-c>0$. Multiplying its sublattice by $p^{h-H}$ adds $h-H$ to each of them, as asserted. $\square$

## 5. Genuine wild oscillation, of unbounded period

Even the number of positive exponents in (2) can have a nonconstant periodic remainder. In fact all positive periods occur.

**Proposition 4.** Let $m\ge3$, $e=p^m$, and take the two Eisenstein equations over $\mathbf Z_p$

$$
\pi^e=p(1+\alpha\pi^p+\pi^{e-1}),\qquad \alpha=0,1 .
$$

Both fields have residue degree one and different exponent $2e-2$. At gap $h=m$ put $B(j)=B_{m-1}(j,m)$, so the number of positive Smith exponents in the cofiber is $ep^j-B(j)$. At $\alpha=0$ we have $B(j)=p^j$. At $\alpha=1$ we have

$$
B(j)=\sum_{i=0}^j\varphi(p^{j-i})
                \left(2-\mathbf1_{m-1\mid i}\right),\qquad
 \lim_{j\to\infty}\frac{B(j)}{p^j}
       =2-\frac{1-p^{-1}}{1-p^{-(m-1)}} .                         \tag{8}
$$

The difference from the limiting multiple of $p^j$ has exact period $m-1$.

**Proof.** The derivative term $-p(e-1)\pi^{e-2}$ has unique minimum valuation $2e-2$. In particular the other possible term $-\alpha p^2\pi^{p-1}$ has strictly larger valuation when present.

Multiplication by $p^{m-1}$ identifies the required image with that of $F_p^m$ modulo $p$ on the receiving lattice. The latter is the $\mathbf F_p[q]$-span of the elements $\tau_j(x^{p^m})$ modulo $p$ for $x\in C$, by the top basis of the source and $F_p V_p=p$. Thus use IR55 §4.2 with $S=\mathbf F_p[t]/t^e$ and **initial** subspace $Y=S^{p^{m-1}}$. Its proof of the one-layer recursion applies to any starting subspace. At each step record the dimension of $\phi Y$ for residue Frobenius $\phi$, then replace $Y$ by $\phi Y+\rho(Y\cap\ker\phi)$, where $\rho(t^b)=t^{pb-e}(1+\alpha t^p+t^{e-1})$ when $pb\ge e$.

Initially the subspace has basis $1,t^{p^{m-1}},\ldots,t^{(p-1)p^{m-1}}$, so its image has dimension one. In the first replacement only the first positive power contributes under $\rho$. The new subspace is spanned by $1$ and $\alpha t^p+t^{e-1}$. At $\alpha=0$ the extra generator dies in both operations and the recorded dimensions are all one. At $\alpha=1$ this generator maps under $\phi$ to $t^{p^2}$, and the next generators are $t^{p^i}$ through $i=m-1$. The last is killed by $\phi$ and returns under $\rho$ to the same subspace as in the first replacement. This gives exactly the dimensions of (8).

The limit follows from the geometric series. The remainder is periodic by §4, here from the start. If it had a smaller period, every fixed linear combination of consecutive remainders would have that smaller period. Yet (1) gives $B(j+1)-pB(j)=a_{j+1}-a_j$ with $a_i=2-\mathbf1_{m-1\mid i}$. The left side depends only on the remainders and the right side has least period $m-1$. This proves the assertion. $\square$

For the degree-eight pair at $p=2$ in IR55a, formula (8) gives $3B(j)=4\cdot2^j-(-1)^j$ for the second field. Thus the dependence on wild arithmetic can persist in an alternating term even as the leading coefficient converges. At gap one the descending sequence of IR55 always stabilizes, so that phenomenon requires a change of gap or starting subspace.

## 6. Reproduction

The [verifier](../../computations/CP-IR57/check_wild.py) implements the finite recurrence over residue degree one. It reduces generator rows over a prime-power ring, keeping the annihilator multiples of each pivot. This detail is needed for generators of the top kernel. For the long orbits it also inserts the known zero rows with coefficients $p^h$ in the unramified coordinate and $p^{h+l}$ in block $l$. They represent zero in $\mathcal W_h$ by (6). The indicator of repetition is equality of an entire ordered table of rows. A period of such a table can exceed the period of the actual lengths.

The verifier compares all positive exponents from the recurrence with the independent [IR55 ghost matrices](../../computations/CP-IR55/check_qwitt.py) in the ranges of IR55a §5, and checks a second cutoff $L+1$. There are 948 tame and 488 wild comparisons. For the two fields at $p=2$, $m=3$ in §5 it makes 40 further direct comparisons at gaps one through four and levels zero through four. It also computes the multiplicities at level 60 from the recurrence alone and checks the alternating identity at all levels through 60. See [CP-IR57](../../checkpoints/CP-IR57-wild-smith.md) for the command and output. The uniform results and the exact period in (8) use the proofs above, independently of these checks.

This calculation concerns the actual additive cofibers. It leaves the integral module with all automorphism actions, the moving geometric degree and the original higher marked comparison as further questions.
