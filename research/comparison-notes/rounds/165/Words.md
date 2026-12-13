# Six local words for the quadratic contribution

**Proposed reduction, pending review.** The quadratic term of [the A255 transfer](../161/Transfer.md) can be moved to the argument of IR2.4. Six tame words then suffice. Only four evaluations of the [last binary cochain](../164/Signs.md) remain undetermined by its differential. A correction at 17 is essential because the local scalar cochain need not be a character.

## Move the argument first

Use $r^2=96/215$, $\mu=119/215$, $a=5/12$, $v=e_3+4e_4$. Set
$$
 T=\left(\frac{1-ar}{1+ar}\right)^5 5^{-10},\qquad y=(1+r)T^2.
$$
Replace $\kappa(1+r)$ by $\kappa(y)=\kappa(1+r)+2\kappa(T)$ in the quadratic cocycle, keeping its binary correction $w$ fixed. Call the result $Z'$. In the two embeddings the coefficient rows differ by $-4(e_1+e_2)$ and $N(T)=5^{-20}$. The conjugate of $T$ has squareclass $1-a^2\lambda=119/129$. Thus the change after transfer is $8(e_3\chi_5+(e_1+e_2)\chi_{119/129})$. The class to pair is
$$
 \operatorname{Cor}Z'+4e_3\kappa_4(30)+
 8(e_1\chi_{119/43}+e_2\chi_{15}+e_3\chi_{-1190}+e_4\chi_{-6020}).
$$
In particular the rational terms must be evaluated with these new arguments.

## Keep the high bit

Use the notation of the [strict contraction](../162/Contraction.md), with $\kappa=\kappa(y)$ and $dH_0=c$. Choose an integral lift $V$ of the restricted local primitive for $X=2\beta\bmod32$. Define
$$
 32P=2\beta-dV\bmod64,\qquad A=t\bmod2=\theta\bmod2,\qquad
 Q=2H_0+tV\bmod64.
$$
Here $P$ is a binary vector character. We use this letter locally, replacing the global primitive denoted by $P$ in the previous note. We have $dQ=32 A\cup P$ by the right row law. Only slots 2,3,4 of $P$ matter.

Under inclusion $\mu_{32}\to\mu_{64}$ the local pairing class is represented by
$$
 -Q\cup\kappa+32\big((P\cdot A)\cup\bar\kappa+P\cup w\big).
\tag{1}
$$
Indeed double the representative $V\cup b-(H_0-\beta\cdot\theta)\cup\kappa+\beta\cup w$, use $2b=\theta\cup\kappa+dw$, and remove $d(V\cup w)$. The remaining scalar term uses $(\rho(g)V)\cdot\theta(g)=-t(g)V$. This change of coefficients preserves the invariant in $\mathbf Q/\mathbf Z$. It avoids dividing a local cochain by two.

## Choice of local vectors

The [replay](check.py) solves the strict equations modulo 32 together with the following constraints modulo 64. Use the [IR3 frames and offsets](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/research/independent/04-local-artin-evaluation.md), with the first split embedding having $r=-1$ in the residue field. The entries below refer to the three relevant slots over the quadratic field.

| Place | Choice for $P$ |
|---|---|
| 2, 3 | $e_3$ times the restricted unramified binary character |
| 5, 7, 43 | zero |
| 17 | $(e_2+e_4)$ times the unramified binary character |

The four dyadic generators give slot 3 the values $(0,0,0,1)$, the character of 5. At the ramified odd primes only Frobenius needs a further constraint since inertia is squared. At 17 the offset of $\lambda^{-1}$ is odd since its standard square root reduces to one. Omitted translation shifts change $\beta$ by $dW$ and $V$ by $2W$, preserving $P$. At the second split place transport $V$ as $\rho(\tau)^{-1}(V+2\beta(\tau))$ **modulo 64**. The transported $P$ is unchanged by trivial residual action. Use the same original vectors in the rational terms.

At two and three the solution has $V=e_3\bmod2$. Both $1+r$ and $1-r$ are squares locally by Hensel, so $Q$ is an even character there. The first term of (1) vanishes because $y$ is a local 32nd power by [IR2.4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md). Only the slot-3 character $R_0$ of the transfer note remains. Its local corestriction is $\chi_{-6020}$. To see this, $\mu$ is square and $p_0=p_1=j$ vanishes on the quadratic subgroup. Hence $\Delta R_t=j\cup j$ on the two targets. On a swapping element $g$ the corestriction reads $R_0(g^2)=R_0(g)+R_1(g)+j(g)$, giving $\chi_{-6020}(g)$ by the trace calculation. On the subgroup, conjugation to the other target gives the ordinary sum because the cross terms vanish. Pairing with the rational unramified character gives zero since the valuations of $-6020$ at two and three are even.

At the real diagonal frame choose $P=0$. The odd slots of $\beta$ vanish on conjugation by the IR2 witness, and the action on the even slots is $-1$, so take $V_j=-\beta_j$ there. Transport to the other embedding as above. The argument is positive, giving zero.

## The word sum

Use arithmetic Frobenius $f$ and inertia $i$ over the completion of $K$, with $fi=i^p f$. Write $m=(p-1)/2$. In the IR3 monomial convention $y$ has valuation $n$ and unit log $L$. At 5 and 43, $i$ is the square of rational inertia, so divide the second exponent returned by the IR3 routine by two. The word is $g=f^n i^l$ with $l=mn-L$. The quadratic contribution, in units of $1/64$ with the tame relation convention below, is
$$
 \boxed{-\sum_g Q(g)+32\lfloor s_{17}/2\rfloor\pmod{64}}
\tag{2}
$$
where $s_{17}=1,3$ is the frame scale. In evaluating $tV$ read the matrices modulo 512 before division by eight.

| Place | $n$ | $l$ |
|---|---:|---:|
| 5 | -41 | -62 |
| 43 | -1 | 260 |
| $7_-$ | -9 | 33 |
| $7_+$ | 10 | 168 |
| $17_-$ | 11 | 354 |
| $17_+$ | -10 | -154 |

For a tame two-cocycle $C$ the relation gives
$$
 \big(C(f,i)-C(i^p,f)-\sum_{j=0}^{p-1}C(i^j,i)\big)/(po)
$$
where $o$ is the odd orientation. This is the central coordinate of the relation with Frobenius acting by $p$ on the coefficient. The normalization gives one on the cup of the unramified character taking $f$ to one with the uniformizer Kummer class. Use one common sign convention throughout.

For $P=0$ this gives $-Q(g)$ immediately. At 17 write $U=P(f)=e_2+e_4$ and $D=U\cdot w(i)$. We have $U\cdot A(f)=0$ and $U\cdot A(i)=1$ from $-r$ and $-\mu$, since $\mu$ has leading term $16t$ in the half-nome $t$. Thus $16Q(i)=32$ by the relation, and $Q(g)=nQ(f)+lQ(i)$. Write $\kappa(i)=on$, $\kappa(f)=oL+16\delta$. Substitution of (1) gives
$$
 -nQ(f)+(L+mn+16\delta/o)Q(i)+32D
 =-Q(g)+32(n+\delta+D)\pmod{64}.
$$

The two displacements $\delta$ sum to one modulo two. Indeed the standard half-log of the product is $(-4788+1332)/2=-1728$ in the residue generator of order 288. The required product of square roots is $\sqrt\mu\,5^{-20}$ with log $-1584$. Their difference is 144. This cancels the contribution from $11-10$.

Finally sum the two $D$ values using the transfer trace. Conjugating inertia gives the other target without an extra binary term since $j(i)=0$ and both target bits on $\tau$ vanish. For slot 2 the sum is one by the [IR16](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c1f533ad73416ab7078748f0f92f315f0ea1efa0/research/independent/17-projected-lift.md) trace formula in the transfer note, using $J(i)=0$, $m(i)=o\bmod8$ in IR16 notation and $S_8(i)=3s_{17}\bmod4$. Slot 4 gives $o(o+1)/2\bmod2$ since $-6020$ is a unit at 17. As $o=s_{17}\bmod4$, the sum is $\lfloor s_{17}/2\rfloor$. This proves (2) on the stated inputs.

## What is still unknown

Write $d\eta=W-\partial_{16}\Psi$ as in the previous note. The two positive split words have both exponents even, so their $\eta$ values follow from this differential by repeated multiplication. The others require a compatible global choice. Two solutions differ by a character. On the four words in the order $5,43,7_-,17_-$ the rational characters of $-1,2,3$ give respectively $0110,1100,1111$ by the norm formula for the Hilbert symbol. They span the even patterns and reciprocity excludes odd patterns. Thus three values can be normalized away. The remaining sum is unknown. The numerical bit remains open.

Run `python3 variation.py` and `python3 -B check.py PATH/CP-IR01 PATH/CP-IR02 PATH/CP-IR03 PATH/CP-IR16` with the pinned IR2, IR3 and IR16 computation directories. [Lean](../../formal/ArtinWords.lean) checks the scaled relation identity and the cancellation of the two displacements. The local and global identifications need independent review.
