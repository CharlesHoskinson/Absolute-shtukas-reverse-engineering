# A test at 3 for all the repeated primes in the cubic family

Proposed deduction pending independent review. The [cubic comparison](../122/Radical.md) asks whether $\log Q(3^n-1)=o(n)$, where $Q(N)=N/\operatorname{rad}(N)$. We can express this question using a single local index of **global** units. The calculation includes primes occurring exactly twice, regardless of their size.

For $m\ge1$ write
$$
 x=3^m,\qquad x^2-1=d y^2,\qquad d\text{ squarefree},\quad y>0.
$$
Then $d>1$ since $x^2-1$ lies strictly between consecutive squares. Also $d\equiv2\pmod3$. Let $K=\mathbb Q(\sqrt d)$, with ring of integers $O$ and discriminant $\Delta$. Use the embedding with $\sqrt d>0$. Let $E^+$ be the group of units positive at both real embeddings. At level $s\ge1$ define
$$
 T_s=\{z\in (O/3^sO)^\times:z\bar z=1\},\qquad
 I_s=[T_s:\operatorname{im}(E^+)].
$$

**Index formula.** Except at $m=2$ one has
$$
 I_s=3^{\min(m,s)-1},\qquad I=\lim_s I_s=3^{m-1}.
$$
At $m=2$ every index is one. The cubic comparison in round 122 is equivalent, under its Hodge assumptions, to the independent arithmetic target
$$
 \forall\epsilon>0,\qquad I\ll_\epsilon \Delta^{1/2+\epsilon}
 \quad\text{on these fields}. \tag{1}
$$
No estimate of the form (1) is assumed in deriving the formula.

## Which unit generates the image?

Set $u=x+y\sqrt d$. Its norm is one and $u>1$. The positive units form a cyclic group since their logarithms are discrete. Indeed a bounded interval of logarithms bounds both real embeddings and hence the integral trace, leaving only finitely many roots of monic quadratics of norm one.

Suppose $u$ is a proper power. Then $u=v^r$ for a positive unit $v>1$ and some prime $r$. Write $t=v+v^{-1}$, an integer at least 3. For $r=2$ the trace $t^2-2$ cannot be divisible by 3. For $r=2i+1$ put
$$
 q_i=(v^{2i+1}+v^{-2i-1})/t.
$$
Multiplication by $v^2+v^{-2}=t^2-2$ gives
$$
 q_0=1,\qquad q_1=t^2-3,\qquad q_{i+2}+q_i+2q_{i+1}=t^2q_{i+1}.
$$
Thus these are positive integers. They increase strictly, and $q_i>2$ for $i>0$. If $3\nmid t$, all $q_i$ are 1 modulo 3 by the recurrence. Since $tq_i=2\cdot3^m$, we have $3\mid t$ and $3\mid q_i$. In this case $q_{i+3}\equiv-q_i\pmod3$, so $3\mid2i+1$. Hence $r=3$. Now $q_1/3=t^2/3-1$ is prime to 3 and divides $2\cdot3^m$, so it is at most 2. This forces $t=3$ and $m=2$.

At $m=2$, $u=9+4\sqrt5=((3+\sqrt5)/2)^3$. The smaller unit generates since its trace is 3, the least possible above 2. The [Lean proof](../../formal/PellTrace.lean) checks the integer recurrence argument, including the square exclusion and the unique possible odd prime exponent. The passage from algebraic units to this recurrence is on paper.

## Reduction and stabilization

Since 2 is invertible modulo $3^s$, the basis $1,\sqrt d$ suffices at every level. At level one there are four solutions of $a^2-db^2=1$. Each has three lifts at the next level since the linear equation on the two new digits has a nonzero coefficient. Therefore $|T_s|=4\cdot3^{s-1}$.

Modulo 3 the unit $u$ has order four. The identity $u^2+1=2xu$ and the fact that $u^2-1$ is a unit at 3 show $u^4-1\in3^mO\setminus3^{m+1}O$. If $z=1+3^a w$ with $a\ge1$ and $w$ nonzero modulo 3, expanding $z^3$ increases the depth by exactly one. Thus the order of $u$ at level $s$ is $4\cdot 3^{\max(0,s-m)}$ by the group size and successive cubing. This proves the claimed index when $u$ generates. For the generator at $m=2$ the trace is 3, so the same calculation with depth one gives index one. Using $u$ alone would give a spurious factor of three.

## Why the square root matters

The exponents at each prime give $y\mid Q(x^2-1)\mid y^2$. Therefore the arithmetic question is equivalent to $\log y=o(m)$. Considering even exponents suffices since $3^m-1$ divides $3^{2m}-1$ and $Q$ respects divisibility. As $d\le\Delta\le4d$, the index formula gives
$$
 \log I-\tfrac12\log\Delta=\log y+O(1).
$$
In (1), $\log\Delta\le2m\log 3+O(1)$, so letting $\epsilon$ decrease gives $\log y=o(m)$. Conversely that conclusion gives $\log\Delta=2m\log 3+o(m)$ and then (1).

In particular the fields are pairwise distinct. For $m\ne2$ their least positive unit above one has trace $2\cdot3^m$, and the exceptional field has least trace 3. A proof must exploit how the global unit sits in the local group. The local norm groups alone have the same sizes throughout the family.

[Finite checks](check.py) enumerate integral traces and compare the images of the least unit and the displayed unit. [Replay](verify.sh) checks the [Natural Lean statements](../../natural/Reading/PellTrace.lean) and prints the axioms. Neither verifies (1).
