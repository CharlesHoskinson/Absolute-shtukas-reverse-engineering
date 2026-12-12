# IR55a — All tame q-Witt Frobenius cofibers and a wild distinction

**F0.7 and BN-02.** We retain the notation and q-Witt inputs of [Logarithmic differentiation and the ramified q-Witt Frobenius image](57-qwitt-euler.md), hereafter QE. The recursive theorem computes every elementary divisor of the actual $Q_{j+h,j}$ at a tame place. It uses no matrices of size $p^j$. A wild example shows that the ramification index, residue degree and different do not determine the answer in general. The proofs are independent of global height estimates. Independent review is pending.

## 1. The recurrence

Let $C$ have ramification index $e$ prime to $p$, and residue degree $f$. Write $j\ge0$, $h\ge1$. For each $0\le s\le h$ perform the following calculation.

1. For each $1\le\lambda<e$ let $b_i$ be the representative in $[1,e-1]$ of $p^{-i}\lambda\bmod e$ for $0\le i\le j+h$. Start at level $r=j$ with the pairs

$$
(0,0),\qquad
 \left(t-s,\left\lfloor\frac{p^t b_{j+t}}e\right\rfloor\right)
                      \quad(s<t\le h).                              \tag{1}
$$

2. At level $r$, for each second coordinate $B$ keep only the largest first coordinate $A$. Among the remaining pairs choose $(A_*,B_*)$ maximizing $A-B$, breaking ties by the **largest** $B$. Add $\varphi(p^r)(A_*-B_*)$ to the sum. Here $\varphi(1)=1$.
3. At $r=0$ stop this branch. Otherwise discard pairs with $B>B_*$. Replace each retained pair by

$$
\left(A+\mathbf1_{B<B_*},\ pB+\left\lfloor\frac{p b_r}e\right\rfloor\right).
                                                                    \tag{2}
$$

Adjoin $(0,0)$ and repeat step 2 at $r-1$.

Let $l_s$ be $f$ times the sum over all levels and all $\lambda$. Set $g_0=f(e-1)p^j$ and $g_k=l_{k-1}-l_k$ for $1\le k\le h$.

**Theorem 1.** One has

$$
l_s=\operatorname{length}_{\mathbf Z_p}\big(p^s(N_{j,h}/B_j)\big),
 \qquad
 Q_{j+h,j}\simeq
   \bigoplus_{k=0}^{h-1}
       (\mathbf Z/p^{h-k}\mathbf Z)^{g_k-g_{k+1}}.                  \tag{3}
$$

In particular all multiplicities in (3) are nonnegative. For fixed $e,h$ and $p$, the lists have at most $h+j+1$ elements and there are only $j+1$ levels. The construction also computes positive odd periodic Tor at the same two stages by [QL3](../../manuscript/54-qwitt-refinement-and-limit.md), as an additive group. The derived transition maps of QL4 remain distinct from the maps on the cofiber.

For example, at $p=2,e=7,f=1,j=3,h=4$ the exponents $1,2,3,4$ have respective multiplicities $6,9,15,18$. The length of $Q_{7,3}$ is $141$ and $L_{3,4}=51$ in QE (1).

## 2. Unramified extension and the summands

After a finite unramified extension one can take a uniformizer with $\pi^e=p$. Indeed choose an $e$-th root of the unit relating a given uniformizer power to $p$ after extending the residue field and lifting by Hensel. We verify the behavior of our lattices in this passage.

Let $U'/U$ be finite unramified and $C'=C\otimes_U U'$, the integer ring of the compositum by an Eisenstein presentation over $U$. Put $R_r=W_r(U)$ and $R'_r=W_r(U')$. By the unramified comparison in QL1, $R'_r$ is finite free over $R_r$ of rank $[U':U]$. The map

$$
W_r(C)\otimes_{R_r}R'_r\longrightarrow W_r(C')
$$

is onto. The top projection is onto by multiplication of coefficients in the cyclotomic polynomial quotient. For the lower kernel use induction on $r$ and the identity $a V_p b=V_p((F_p a)b)$ on ghosts. Each coefficient of $R'_{r-1}$ lifts to $R'_r$. This proves surjectivity, and the two free $\mathbf Z_p$-modules have equal rank, proving the isomorphism. The same surjectivity from $R'_{j+h}$ to $R'_j$ shows that Frobenius images commute with this extension. Thus the lengths at all scalings and the Smith multiplicities multiply by $[U':U]$, exactly the change in $f$.

Assume now $\pi^e=p$. Work in the ghost space, using the coefficient basis $1,\pi,\ldots,\pi^{e-1}$ at each layer. For $\lambda$ as in §1 take the summand whose layer $i$ has coefficient in the span of $\pi^{b_i}$. Add the constant summand for $\lambda=0$ using $b_i=0$. This gives an integral direct sum on $W_r(C)$. Indeed specialization of the monomial expansion QE (6) generates $W_r(C)$ by terms supported in a single such summand, with $\lambda\equiv m\pmod e$ for exponent $m$. Reducing powers uses only $\pi^e=p$. The constant summand is exactly $R_r$ by the intersection formula QL1. All Frobenius maps preserve these summands because they forget high layers.

For $\lambda\ne0$ denote the integral summand by $M_r$ and put

$$
z_r=\tau_r(\pi^{b_r}),\quad a_r=\tau_r(p)\in R_r,\qquad
 d_r=\left\lfloor\frac{p b_r}{e}\right\rfloor\quad(r>0).
$$

The top projection has image the full module of coefficients of $\pi^{b_r}$ over $U[q]/\Phi_{p^r}$. Hence

$$
M_0=U z_0,\qquad
 M_r=R_r z_r+V_p M_{r-1},\qquad F_p z_r=a_{r-1}^{d_r}z_{r-1}.      \tag{4}
$$

The kernel in (4) follows from the q-Witt top exact sequence, since $V_p$ preserves the decomposition. The formula for $F_p z_r$ follows from $p b_r=e d_r+b_{r-1}$.

The image of $p^sN_{j,h}+B_j$ in this summand is exactly

$$
M_j+\sum_{(A,B)\text{ in (1)}}p^{-A}a_j^B R_j z_j.              \tag{5}
$$

To see this use QE (8). At each $t>s$ the terms in this summand are those with $b\equiv b_{j+t}\bmod e$. The representative $b_{j+t}$ yields precisely the pair in (1), and adding a nonnegative multiple of $e$ to it merely multiplies that term by a nonnegative power of $a_j$. The terms with $t\le s$ are integral.

## 3. Elimination at one cyclotomic layer

At level $r$ write $P$ for the current list of pairs, including $(0,0)$ before removing duplicates, and let

$$
M'_r=M_r+\sum_{(A,B)\in P}p^{-A}a_r^B R_r z_r .
$$

Pairs with the same $B$ are nested, justifying the stated removal. In the top quotient the scalar $a_r$ equals $p$. Thus the top length of $M'_r/M_r$ is $f\varphi(p^r)(A_*-B_*)$. This proves step 2 at $r=0$ as well. If $r>0$, calculate the residual length by intersecting both lattices with the kernel of top projection.

Write $v_{A,B}=p^{-A}a_r^B z_r$, $g=A-B$, $g_*=A_*-B_*$. The lower intersection of $M'_r$ is generated over $R_r$ by

$$
V_p M_{r-1},\qquad
 \Phi_{p^r}(q)v_{A_*,B_*},\qquad
 v_{A,B}-p^{g_*-g}v_{A_*,B_*}\quad((A,B)\ne(A_*,B_*)).
                                                                     \tag{6}
$$

Indeed subtracting the indicated multiples kills the top of every nonpivot generator. A scalar on the pivot then kills the top exactly when its top projection is zero. The top kernel of $R_r$ is $\Phi_{p^r}(q)R_r$ by the unramified comparison, or by the fact that $\Phi_{p^r}(q)$ acts on the lower ghosts by $p$ and $F_p:R_r\to R_{r-1}$ is onto.

Use $V_p^{-1}$ on rational lower tuples, which divides the low ghosts by $p$. The first two terms of (6) give $M_{r-1}$ and

$$
p^{-A_*}a_{r-1}^{pB_*+d_r}z_{r-1}.
$$

For $B<B_*$ the difference in (6) gives

$$
p^{-A-1}a_{r-1}^{pB+d_r}z_{r-1}
 \left(1-p^{-(B_*-B)}a_{r-1}^{p(B_*-B)}\right).                  \tag{7}
$$

The parenthesis is a unit of $R_{r-1}$ by the proof of QE Lemma 2. Indeed $p^{-t}\tau_{r-1}(p^{pt})$ is integral for $t\ge1$ and has every ghost divisible by $p$. Subtracting it from one gives an integral endomorphism with unit determinant. No equality of its individual ghosts is needed.

For $B>B_*$ reverse the difference in (7). Up to a unit the result is the lower pivot generator multiplied by $p^{g_*-g-1}$. Our tie rule gives $g<g_*$ in this case, so the multiplier is integral. Thus these pairs can be discarded. Since coefficients restrict surjectively to $R_{r-1}$, the remaining lower lattice is exactly (2) together with $M_{r-1}$. This proves the recursion by induction, including the first equality of (3).

Finally in a Smith basis the inclusion $B_j\subset N_{j,h}$ has exponents $k$ between $0$ and $h$. Then $l_s$ is the sum of $(k-s)_+$, so $g_k$ counts the exponents at least $k$. The cofiber is $B_j/p^h N_{j,h}$ with the complementary exponents $h-k$. This proves the second equality in (3). $\square$

## 4. Two wild fields with the same different

For $\alpha=0,1$ take

$$
C_\alpha=\mathbf Z_2[\pi],\qquad
 \pi^8=2(1+\alpha\pi^2+\pi^7).
$$

Both Eisenstein equations give $e=8$ and $f=1$. The derivative
$8\pi^7-4\alpha\pi-14\pi^6$ has unique lowest valuation $14$ in the uniformizer convention, so both different exponents are $14$. The first residue Frobenius is the same on $k[t]/(t^8)$, $k=\mathbf F_2$. Nevertheless

$$
\dim_k Q_{3,2}(C_\alpha)=21-\alpha.                                \tag{8}
$$

To prove this directly, let $x=q-1$, $S=C_\alpha/2C_\alpha$, $t=\bar\pi$, and set

$$
g_r:S\to W_r(C_\alpha)/2W_r(C_\alpha),\qquad
 g_r(y)=\tau_r(\widetilde y^2)\bmod 2 .
$$

This is the coefficient part of the actual graph $\gamma_{r+1}$ of HQ1, so it is additive and well defined. The image of $F_2:W_{r+1}\to W_r$ modulo $2$ is the $k[x]$-span of these values. The operator $V_2$ on the lower quotient is injective by the torsion-free top exact sequence. For $r\ge1$ one has

$$
x^{2^{r-1}}g_r(y)=V_2 g_{r-1}(y^2)
$$

by $\Phi_{2^r}\equiv x^{2^{r-1}}\bmod2$ and the ghost description of $V_2 F_2$ on $W_r$. For $b\ge4$ write $z=\pi^{2b}/2$. QE Lemma 2 gives the identity

$$
g_r(t^b)= V_2\big(u_{r-1,1}\,g_{r-1}(\bar z)\big)
$$

in the quotient, with $u_{r-1,1}$ a unit from the base. Indeed the integral identity before reduction is
$\tau_r(2z)=2\tau_r(z)+V_2(u_{r-1,1}\tau_{r-1}(z^2))$. As $W_{r-1}(\mathbf Z_2)/2=k[x]/x^{2^{r-1}}$, the unit does not alter the $k[x]$-span.

At $r=2$ the eight terms $x^a g_2(t^b)$ for $a=0,1$ and $0\le b<4$ have independent top projections. The rest of the image with zero top is $V_2$ of the $k[x]$-span of $g_1(Y)$, with $Y$ the $k$-span of

$$
1,t^2,t^4,t^6,\quad (1+\alpha t^2+t^7)\{1,t^2,t^4,t^6\}.
$$

This follows by the two identities above, since $x^2$ kills the top. Thus $Y$ has basis $1,t^2,t^4,t^6,t^7$. At level $1$ the first two give independent top images. In the lower kernel the multiples by $x$ give the span of $y^4$ for $y\in Y$, hence just $k$. The further contributions from $t^4,t^6,t^7$ give $1+\alpha t^4,0,0$, respectively, by the second identity at $r=1$. This lower space has dimension $1+\alpha$. The total rank of $\gamma_3$ is therefore $8+2+1+\alpha=11+\alpha$. As $W_2(C_\alpha)$ has $\mathbf Z_2$-rank $32$, and $2W_2$ lies in the image of $F_2$, this proves (8).

The example distinguishes two fields at fixed different, conductor of the regular permutation representation, and first residue graph. It gives no obstruction to the uniform estimates of QE, whose bounded remainders allow this variation.

## 5. Reproducible checks

Run `python3 -B computations/CP-IR55/check_qwitt.py` from the repository root. See the [verifier](../../computations/CP-IR55/check_qwitt.py). Python 3.12.14 and the standard library suffice. The main comparison uses the fields $\pi^e=p(1+u\pi)$ for $u=0,1$, taking just $u=0$ at $e=1$. The tuples $(p,j_{\max},e_{\max})$ are $(2,4,17)$, $(3,3,15)$, $(5,2,13)$ and $(7,2,10)$. Run $0\le j\le j_{\max}$, $1\le e\le e_{\max}$, $ep^j\le190$, $1\le h\le4$. The two degree-eight equations in §4 are also checked separately.

The direct matrix has basis columns $V_p^{j-r}q^a\tau_r(\pi^b)$ at the receiving level, for $0\le r\le j$, $0\le a<\varphi(p^r)$, $0\le b<e$. These form a basis by the exact top projection at each stage. The same source basis at $j+h$ is projected onto the retained ghosts, then expressed in the receiving basis by successive subtraction starting at the top. Modulo $p^h$ the source vectors with $r\le j$ vanish, and for $r>j$ powers of $q$ repeat with period $p^j$. Ghost precision $p^{h+j}$ suffices since the diagonal divisors in the receiving level are $p^{j-r}$ and all lower entries of the same column have this same factor. Modular elimination gives the elementary divisors. This computation uses neither the tame recurrence nor a guess from a small sample of coefficients.

The run returned 948 tame comparisons of all positive elementary divisors and 488 wild checks of the bounds and threshold. For each of those 1,436 matrices the test also checks QE Proposition 4. At gap one it checks QE Theorem 5 by echelon reduction in order of increasing powers of the uniformizer. In this basis the rows starting in degree at least $\lceil e/p\rceil$ span the intersection with the Frobenius kernel. On such rows use $\rho(t^m)=t^{pm-e}\bar U(t)$ for the equation $\pi^e=pU(\pi)$. The two graph ranks of §4 were $11,12$, respectively. For $(p,e,u,j,h)=(2,7,0,3,4)$ the normalized-image length was $51$ with the exponent multiplicities of §1. Two larger evaluations at $j=60$ and $40$ use only the recurrence. These tests are evidence for the implementation on the specified examples. The uniform results use the proofs above.
