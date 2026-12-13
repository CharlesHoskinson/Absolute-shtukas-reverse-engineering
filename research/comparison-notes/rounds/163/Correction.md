# Normalizing the strict primitive by characters

**Proposed construction on the marked inputs, pending review.** In the [strict contraction](../162/Contraction.md) write $dH_0=c$ modulo 32. A choice exists with the explicit normalization
$$
 H_0\equiv -G+\psi_{17}\pmod4,\qquad
 H_0\bmod2=\chi_{-17r(1-r)} .
$$
Here $G=(F+\beta_4)/2\bmod16$ uses the [IR2c primitive](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/03-quadratic-primitive.md) and $\psi_{17}$ is the discrete log to base 3 of the action on the seventeenth roots of unity, modulo 16. We give a formula modulo sixteen indexed by three local bits and isolate the final binary equation.

## The carry

Keep $K=\mathbf Q(r)$, $r^2=96/215$, $x=215r/4$, so $x^2=1290$. Work on $G_{K,S_K}$ with the actual [IR2 witness](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md). The scalar coefficients are trivial. For integer representatives put
$$
 W=(d\widetilde G+\widetilde c)/16\bmod2.
$$
This is a binary cocycle since $dG=-c\bmod16$ and $dc=0\bmod32$. Changing the lift of $G$ changes $W$ by a coboundary. For a character $\phi$ modulo $n$ write $\partial_n\phi=d\widetilde\phi/n\bmod2$. This is the obstruction to lifting it to a character modulo $2n$.

Mark the split primes by the residue $r=\pm1$ and the real places by the sign of $r$. The following table gives the nonzero local invariants in units of a half, omitting the unique place above two. Let $a,b,c_+$ denote the actual bits of $W$ at three and the negative and positive real places, respectively.

| Class | Support away from two |
|---|---|
| $W$ | $7_+,17_-,17_+$ and the places selected by $a,b,c_+$ |
| $\partial_{16}\psi_{17}$ | $17_-,17_+$ and both real places |
| $\partial_2\chi_{36-x}$ | $3$ |
| $\partial_2\chi_{-1}$ | both real places |
| $\partial_2\chi_{359-10x}$ | $7_+$ and the positive real place |
| $\partial_4\phi$ | $7_-$ |
| $\partial_2\chi_7$ | $7_-,7_+$ |

### Checking the first row

For tame generators $f,i$ with $fi=i^p f$, the binary central extension has relation defect
$$
\frac{c(f,i)-c(i^p,f)-\sum_{j=0}^{p-1}c(i^j,i)-(p-1)G(i)}{16}\pmod2.
$$
The numerator is computed modulo 32. The last term comes from telescoping the differential. In particular the value of $G(f)$ is unnecessary.

[check.py](check.py) evaluates this at $5,7,17,43$ using the [IR3 alignment](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/research/independent/04-local-artin-evaluation.md). It requests the inertia word, squaring inertia at the two ramified primes. The split base frame has $r=-1$ in the residue field. For the other place conjugate both generators by the marked lower unipotent $\tau$ and shift the Frobenius exponent of $\lambda^{-1}$ by $p-1$. The local vector passed to IR3 is chosen to become zero after transport, so the returned value is $F(i)$ itself. Using the old Artin summand without removing its local subtraction would give a wrong carry.

The script varies both frame scales, odd orientations and the root alternatives of IR3. The discarded offsets of IR3.6 act by $\beta\mapsto\beta+(\rho-1)V$ and $F\mapsto F+2t'V$ for the literal row $t'$. Thus $G$ changes by $tV$ for the modified row, while $c$ changes by $-d(tV)$. The binary class is unchanged.

### Checking the character rows

At an odd place the Bockstein tests whether the inertia value admits a lift killed by $p-1$, by the tame relation. At a real place it tests lifting the involution. In particular the quadratic rows use the sign at infinity and the valuation parity at primes congruent to three modulo four. The norms of $36-x$ and $359-10x$ are $6$ and $-119$. The latter vanishes at $x=3\bmod7$, hence at $r=1$.

For the quartic character take
$$
 B=363+9x+(162+5x)\sqrt3,\qquad
 N_{K(\sqrt3)/K}B=3(93+3x)^2.
$$
Adjoining $\sqrt B$ over $K(\sqrt3)$ gives a cyclic quartic field over $K$. The generator negates $\sqrt3$ and takes $\sqrt B$ to $(93+3x)\sqrt3/\sqrt B$. Its square negates $\sqrt B$. Let $\phi$ send it to one modulo four.

[quartic.gp](quartic.gp) checks total positivity and the factorization of $B$. Its only odd valuation is at the prime above seven with $x=4\bmod7$, thus $r=-1$. The valuations above three are two and four, and the prime above 47 has valuation two. The intermediate quadratic extension is unramified at odd places because 3 has even valuations in $K$. Thus the sole odd inertia image of $\phi$ that is nontrivial is 2 at $7_-$. No lift of 2 modulo eight is killed by six.

## Formula and remaining equation

Put $u=b+c_+\bmod2$. In $\mathbf Z/16$ take the character
$$
 \Psi=\psi_{17}+8a\chi_{36-x}+8(1-b)\chi_{-1}
       +8u\chi_{359-10x}+(1-u)(4\phi+8\chi_7).
$$
The table gives $[\partial_{16}\Psi]=[W]$ away from two. Reciprocity supplies the last equality at two. Localization is injective on this binary group by Poitou–Tate duality since the $S_K$-class group is trivial (see the [certified unit calculation](../162/units.gp)). Indeed a locally split quadratic extension unramified away from $S_K$ would give a character of that class group.

Consequently the equation
$$
 d\eta=W-\partial_{16}\Psi\pmod2
$$
has a continuous solution. With the same lifts as above,
$$
 H_0=-\widetilde G+\widetilde\Psi+16\eta\pmod{32}
$$
has differential $c$. The modulo-four assertion follows immediately. For parity only the $M(8)$ term of $F/2$ survives, giving $\chi_{1-r}$. Also $\beta_4/2$ reduces to $\chi_{-r}$ by IR2.7 and $\psi_{17}$ reduces to $\chi_{17}$.

To compute the strict pairing one still needs the three local bits and compatible evaluations of $\eta$. Existence alone supplies no numerical value of $d/4$.

Run `gp -fq quartic.gp` and `python3 -B check.py PATH/CP-IR01 PATH/CP-IR02 PATH/CP-IR03` with the first two computation directories from the linked IR2 revision and the third from IR3. [Lean](../../formal/PrimitiveCorrection.lean) verifies the norm identity and the support addition for all three bits. The arithmetic identifications and duality step require independent review.
