# The three remaining carries

**Proposed evaluation, pending review.** In the [character correction](../163/Correction.md), the carries at three and both real places are zero. Thus for the strict scalar primitive we may take
$$
 H_0\equiv -G+\psi_{17}+4\phi+8\chi_{-7}\pmod{16}.
$$
This determines a normalization. Computing the pairing still requires lifting this representative through the last binary equation.

We use the elliptic image and Tate frames of [A210 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md), the roots of [IR2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md), its [scalar primitive](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/03-quadratic-primitive.md) and [IR3 alignment](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/research/independent/04-local-artin-evaluation.md). Write $h=i f_1(A_8)$, $z=1-r=h^2$, $i=\zeta_8^2$. The signs of $h$ and $\sqrt2=\zeta_8+\zeta_8^{-1}$ must be transported together.

## Choosing the real embedding

We can choose the division basis by conjugating the embedding. The mod-two points must be $(0,0),(1,0)$, and $B_4$ must have $y=x(x-1)$, as verified at 2857. These conditions give the required coset of the actual elliptic image. Indeed adding $(0,0)$ to $B_4$ preserves the displayed sign by the addition law, whereas negating $B_4$ reverses it. This selects $d=1\bmod4$ among the lifts of the mod-two basis. Only the elliptic image is used here.

First take $r=-\sqrt\lambda$, $x(B_4)=1+\sqrt\mu$. Use the outer imaginary and real halves. More explicitly, if $X$ lies outside the interval $[0,1]$, put $a,b,c$ equal to the positive square roots of its distances to $0,1,\lambda$. The outer half has abscissa $X\pm(ab+bc+ca)$, with the plus sign above one and minus below zero, by the doubling formula. Take $y(A_8)$ positive imaginary and $y(B_8)$ positive. These choices double to the indicated abscissae and give the required sign on $B_4$. Continue along the same axes, choosing the signs for compatibility. Conjugation acts by $g=\operatorname{diag}(-1,1)$.

Use the same Miller ratio $f_{8,A_8}(B_8)/f_{8,B_8}(A_8)$ in the good reduction and over the complex numbers. Each doubling step squares the current value and multiplies by the tangent divided by the vertical line at the double. The last tangent is vertical. At 2857 the ratio is the marked 1133. In the complex embedding interval arithmetic puts it in quadrant IV. Since the ratio is a primitive eighth root, $\zeta_8=\exp(-\pi\mathrm i/4)$. Hence $\sqrt2>0$ and $h<0$ by the sign of $f_1(A_8)$.

The first isogeny abscissa $X_1(P)=(-x(P)+r)^2/(-x(P))$ is larger at $A_{16}$ than at $A_8$. The numerator of the IR2 isogeny value is $(X_1(A_{16})-X_1(A_8))^2/X_1(A_{16})$, and the denominator is positive. Thus $\Lambda_8=\zeta_8^3\sqrt2\,h/V$ is a positive multiple of $\zeta_8^{-1}$. Also $M_8$ is real since the second chain uses real points. Its square $f_1(B_8)$ is positive.

For the positive embedding transport by $\tau=(1,0;2,1)$. Conjugation becomes $\tau^{-1}g\tau=(-1,0;4,1)$. By IR2 the phase of $\Lambda_8$ on $\tau$ is one and the transfer sign is zero. Hence $\Lambda_8$ becomes positive, and $h$ becomes $M_8^4/h$, still negative. In the two embeddings the exponent of $\lambda^{-1}$ modulo sixteen is respectively 2 and 0. The sign of $\Lambda_8$ matters even though both signs give the same eighth-power equation.

## Real carry calculation

For an IR2c Steinberg pair write the chosen eighth roots of $a,1-a$ as positive magnitudes times $\zeta_{16}^{A},\zeta_{16}^{B}$. The primitive $\sigma+\kappa_8(a)\kappa_8(1-a)$ at conjugation equals
$$
 j-A\lfloor B/2\rfloor+AB\bmod8,\qquad
 j=\begin{cases}-A/2&B\text{ odd},\\0&B\text{ even}.\end{cases}
$$
Indeed conjugation permutes the indices by $l\mapsto-l-A$. Choose conjugate roots on two-element orbits and positive roots on positive fixed factors. Only if $a>1$ is there a negative factor, at $j=-A/2$, where the phase $\zeta_{16}$ contributes $j$ to the weighted sum. Adjust the product by multiplying root zero by $\zeta_8^{\lfloor B/2\rfloor}$. This changes the weighted sum by $-A\lfloor B/2\rfloor$.

For an involution the numerator of the binary carry is $F(g)+\beta_4(g)+c(g,g)$ modulo 32. [The replay](check.py) substitutes the formula above in the IR2c tensor, with the swap and $M$ terms retained. It tests both lifts of the $\lambda^{-1}$ exponent, both signs of $M_8$, and the compatible choices of the root of $z$. Omitted rational offsets act as in IR3.6. With the simplest representatives the three summands are $(0,0,0)$ and $(0,30,2)$ respectively. Reversing $h$ alone in the second calculation gives 16 instead of zero.

## The place over three

Let $t$ be the half-nome with $\lambda\sim16t$. Use the split Tate parametrization over the unramified quadratic extension. In the swap frame take the parameters $t^{1/16},\omega_{32}$ for $A_{32},B_{32}$. The tangent sign is chosen so that $B_4$ has the required sign. This is allowed by the same basis criterion as above. With inertia acting by the chosen compatible $\omega_{32}$, IR2 gives $\kappa_8(\lambda^{-1})(I)=1$, so $\omega_8=\zeta_8^{-1}$. The other lifts of this orientation modulo 32 are retained.

At the node put $D^2=-1$. The leading terms for a toric parameter $v$ are $x=-4v/(1-v)^2$ and $y/x=D(1+v)/(1-v)$. These follow by parametrizing $y^2=x^2(x-1)$ with identity at $v=1$. For $v=t^\alpha$ with $0<\alpha<1$, the same leading terms $x\sim-4v$, $y/x\sim D$ follow from the Tate expansion since the opposite term has order $2-\alpha$ and the translation has order at least one. At $B_4$ the slope is one, giving $D=-\omega_4=i$. Therefore
$$
 h\sim-1,\quad V_A\sim 2t^{1/8},\quad
 \Lambda_8\sim-\zeta_8^3\sqrt2/(2t^{1/8}).
$$
Indeed $f_1(A_8)\sim-1/D$ and $X_1(A_{16})\sim4t^{1/8}$ dominates $X_1(A_8)$ in the first chain.

The slope at $B_8$ is $w=1+\omega_8+\omega_8^{-1}=1+\sqrt2$, so $f_0(B_8)\sim w-1$. In the second chain $s\sim1$, $f_1(B_8)\sim1$ and the first isogeny abscissa of $B_{16}$ reduces to $4w^2$ by doubling. Hence $V_B\sim(4w^2+4/w^2-8)/8=2$ and $M_8\sim1$.

The replay uses these leading terms in the inertia test of the previous note. For each orientation the offsets of $2,\lambda^{-1},\mu$ are $0,1,0$ or $0,9,0$, and the root of $z$ has negative sign. The relation for Frobenius and squared inertia gives zero in each case. Reversing only that sign gives one.

## Remaining step

Write $\Psi=\psi_{17}+4\phi+8\chi_{-7}$. The unresolved equation is $d\eta=W-\partial_{16}\Psi$ over $\mathbf F_2$. Its solution enters $H_0$ as $16\eta$. This calculation does not evaluate the strict pairing.

Run `python3 -B check.py PATH/CP-IR01 PATH/CP-IR02 PATH/CP-IR03` with mpmath and the same pinned directories as the previous note. [Lean](../../formal/MarkedSigns.lean) checks the nodal polynomial identities. The embedding choices, local arguments and comparison with the arithmetic inputs need independent review.
