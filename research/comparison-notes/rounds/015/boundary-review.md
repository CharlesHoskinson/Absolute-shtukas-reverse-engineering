# Internal review of the boundary length

**Verdict.** [Boundary.md](Boundary.md) holds for the additive sections of [Round 14](../014/Jet.md), with integer $h\ge0$. Its lower bound applies to arbitrary sections including ones mixing all $W$ powers. Its upper bound is simultaneous for all $k\ge p$ at each fixed scale. I found no missing obstruction in the interpolation or layer lift.

## Normalization and curvature

Let $K$ be the residue field, $q=p(p-h)$ for $0\le h<p$, and $R_k=(O/(r^q))[z]/(z^k)$. In either kernel, first identify the commutator of $p^h\nabla$ with $p^h$ times that of $\nabla$. The original coefficient precision is $p^p=r^{p^2}$. Thus the image of multiplication by $p^h$ is identified with coefficients modulo $r^q$ using the free strict rectangle or the exceptional Laurent presentation. This takes place in kernel coordinates and avoids dividing inside the torsion algebra. The factor $l$ is a unit. Dropping it does not change the length and its reduction is one.

The commutator is base-linear by scalar Leibniz cancellation, so it factors through the input modulo $z^k$ even though differentiation uses order $k+1$ precision. Any section on the given jet projects to a section into the square-zero target when starting on the full chart. The quotient map commutes with the connection because $\nabla f=plf$. Passing to $K[z]/(z^p)$ commutes with the unscaled derivative since $\theta(z^p)=0$ in characteristic $p$. In particular no unknown coefficient of the section at degree $p$ changes the reduced calculation. This argument would fail for a general truncation index prime to $p$.

Restrict and project to degree one in $W$. On both reduced spaces the operator is $D=\theta+V\partial_V-V$. Write $t=1+z$. The monomials $t^iV^j$ span, and the first two terms have eigenvalue $i+j$. The product of the $p$ operators $D-(i+j+s)$ for $0\le s<p$ shifts the input by $(-V)^p$, proving $D^p-D=-V^p$. The strict equation and its square are compatible with this computation since $\theta\bar a=0$. For the projected section $s$, base linearity gives $s(\bar a x)=\bar a s(x)$, so the curvature difference is exactly $-f s$. Its rank over $K$ is $p^2$ since multiplication by the monic $f$ identifies the strict quotient with the kernel modulo $f^2$ even over the nonreduced jet base. Telescoping puts this image in $\sum_{i=0}^{p-1}D_T^i\operatorname{im}C$, where $C=D_Ts-sD_S$. This requires no assumption on lower-order vanishing. Thus $\operatorname{rank}_K C\ge p$ and taking the full matrix cannot reduce this rank.

## Smith calculation and a rigidity consequence

Over $K[z]/(z^k)$ the elementary operations giving the $z^{s_i}$ diagonal are invertible also after reduction to $z^p$. The rank contributed by each entry at precision $j\le k$ is $(j-s_i)_+$. For $0\le s_i<p$ the difference between the ranks at $k$ and $p$ after rescaling the latter by $k/p$ is $s_i(k/p-1)$. For $s_i\ge p$ it is $(k-s_i)_+$. This proves the rank bound $k$. Expand in $z$ powers over $O/(r^q)$ and take a size-$k$ minor nonzero modulo $r$. Its determinant is a unit, yielding a free image summand of length $kq$. No Smith theorem over the two-variable ring $R_k$ is required.

For $k>p$, equality of lengths forces equality in each of these comparisons. Hence exactly one nonzero invariant factor of the reduced matrix remains, and it is a unit. This also applies to the projected degree-one block since it alone already forces length $kq$. The normalized projected defect therefore has a unit entry at $(r,z)$, so its corresponding column spans a free copy of $R_k$ and exhausts the image by length. At $k=p$ the same inference from the Smith estimate alone is unavailable. A section on the disk attaining all long orders has the unit entry by applying the argument at $p+1$.

## Differential equation and simultaneous interpolation

In the notation of [Disk.md](Disk.md) and [the block formula](Result.md), normalization by $p^h l$ leaves coefficient derivative $l^{-1}\theta X$ and equation weight $p$. There is no derivative of $l^{-1}$ since only the output of the commutator is normalized. On every $r$ layer these terms become $\theta X$ and zero respectively. The initial defect row reduces to $e_j=-j[V^{p-1}]$. Leave degree zero untouched, including its input 1. For $1\le j,d<p$ the unknown correction in one block contributes
$$
L_j X=\theta X+B_d X-XA_j.
$$
For arbitrary $F_j$, put $u_i=A_j^i1$. Through $i=p-1$ this is a triangular basis with diagonal $(-j)^i$, killed coefficientwise by $\theta$. Set $X_j u_0=0$ and recursively put
$$
X_j u_{i+1}=(\theta+B_d)(X_j u_i)-F_j u_i\qquad (i<p-1).
$$
The residual on $u_{p-1}$ divided by $(-j)^p$ gives $Y_j$ with $L_j X_j+Y_j e_j=F_j$. The sign changes if moving the common output to the opposite side of the block equation.

All three operators on matrices commute since $\theta\bar a=0$. Here $\theta^p=\theta$ on formal series, for example by continuity from polynomials in $1+z$. Thus $L_j^p-L_j$ acts by $j\bar a-dV^p$. An explicit common output at this fixed $d$ is
$$
Y=\sum_{j=1}^{p-1}Y_j\prod_{1\le i<p,\ i\ne j}
\frac{dV^p-i\bar a}{(j-i)\bar a}.
$$
All denominators are units. The vector $Y_j-Y$ is divisible by $j\bar a-dV^p$ in the Laurent polynomial module. With $Z_j=((Y_j-Y)/(j\bar a-dV^p))e_j$, add $(L_j^{p-1}-1)Z_j$ to $X_j$. Its image is exactly $(Y_j-Y)e_j$. This uses the operator identity on arbitrary maps, so no linearity of $L_j$ over the formal disk is assumed.

The equations are linear in the unknown corrections and column. Differentiation preserves $r^i$, acting on the current layer as included above. Solving for the residual at each of the $q$ layers therefore gives actual disk coefficients with finite Laurent support. The common column across targets times the fixed row across sources factors the defect through $R_k$ and bounds the length by $kq$. For $k<p$ the short recursion of Round 14 preserves the unit because the initial unit defect is zero and the corrections on the unit remain zero. At $h\ge p$ the kernel is annihilated outright.

## Finite check

A in-memory test used $K[t]/(t^{p^2}-1)$ with $t=1+z$ and nonconstant $\bar a=t^p$. On the matrix taking the strict input $V^i$ to $t^aV^{i-2}$ and other basis elements to zero, I iterated the three terms of $L_j$ directly. The identity $L_j^p-L_j=j\bar a-dV^p$ held for all $0\le i<p$, $0\le a<p^2$, and $1\le j,d<p$, giving 2000 checks at 5 and 12348 at 7. This checks the moving coefficient and strict wrap terms independently of the proof.
