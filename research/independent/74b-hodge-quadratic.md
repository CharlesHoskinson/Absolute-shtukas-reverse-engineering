# IR72b — The field term is sharp for integral Hodge lifts with quadratic moduli

**Unconditional example for BN-07.** Use the notation of [the marked-surface inequalities](74-marked-surface.md). In particular $W$ is the normalized log radical of the bad support, $Q_1$ is the first contact height (3), $H$ is the logarithmic height of the pair of invariants, and $M$ measures the archimedean contribution of the lift. The lifts here obey the actual local integral and nodal conditions of [AHE1–2](../arithmetic-hodge-extension/01-integral-weierstrass-lift-and-certified-size.md). At each embedding $S_\sigma$ is the physical size of the specified splitting in that metric.

**Theorem.** There is a sequence of semistable elliptic curves with integral splittings over pairwise distinct real quadratic fields $F$ for which $H\to\infty$ and

$$
 \begin{gathered}
   F=\mathbf Q(j)=\mathbf Q([C:D:T]),\qquad
   \max_\sigma S_\sigma\longrightarrow 0,\qquad M=O(1),\\
   Q_1-W\ \ge\ H/6-O(1),\qquad
   \delta_F=\tfrac12\log|\operatorname{disc} F|\ \le\ H/6+O(1).
 \end{gathered}                                                    \tag{1}
$$

The weighted points eventually avoid every fixed proper algebraic subset of $\mathbf P(2,3,1)$ over $\overline{\mathbf Q}$.

Consequently any version of the upper contact inequality (5) of IR72 with

$$
 aH-\mathcal R_F(f)\le Q_r-Q_1+c\delta_F+\epsilon H+O_{f,\epsilon}(1+M)
                                                                    \tag{2}
$$

off a fixed proper algebraic subset, for every $\epsilon>0$, requires $c\ge1$. This applies to each single eligible form, including $C-T^2$, $D-TC$ and $2D-3TC+T^3$. Indeed the unconditional lower bound in (5) of IR72 implies $Q_1-W\le c\delta_F+\epsilon H+O_{f,\epsilon}(1+M)$. For $0\le c<1$ take $0<\epsilon<(1-c)/6$ in (1). A negative $c$ would imply the case $c=0$.

Thus even restricting to genuine quadratic moduli, integral splittings of arbitrarily small size, and the particular rational surface used in the contact argument, leaves the coefficient of the field term necessary. No claim is made about a universal lower rate of decay for the size.

## 1. A rational curve and integral lift

Let $n\ge1$, $m\ge4$ and $\ell\in32\mathbf Z$. Put

$$
 \begin{split}
 A=3^n,\qquad B=2^m,\qquad G=A^2+B^2,\qquad X+iY=(A+iB)^3,\\
 L=X^2,\qquad R=Y^2,\qquad K=G^3=L+R .
 \end{split}                                                       \tag{3}
$$

Then $X=A(A^2-3B^2)$ is odd, $Y=B(3A^2-B^2)$ has valuation $m$ at two, and $\gcd(X,Y)=1$. Indeed the two bracketed factors cannot have a common odd prime, since it would divide both $8A^2$ and $8B^2$. The remaining coprimalities follow from $\gcd(A,B)=1$.

The integer $G$ is nonsquare. Otherwise $(s-A)(s+A)=B^2$ for some positive integer $s>A$. The even factors have gcd two, so $A=2^{2m-2}-1$. This is a product of the coprime odd integers $2^{m-1}\pm1$, both larger than one, whereas $A$ is a power of three. Write

$$
 F=\mathbf Q(\sqrt G),\qquad Z=G\sqrt G,\qquad h=XZ .
$$

Here $G\equiv1\pmod8$, so two splits in $F$ and $\operatorname{disc}F=\operatorname{sf}(G)$, the product of primes dividing $G$ to odd order.

Start on the Frey curve $E_0:y^2=x(x+L)(x-R)$, with raw differential $w=dx/(2y)$, and use the lift $(x+m_0)w$ with

$$
 m_0=(\ell G-B^2)(A^2-3B^2)(3A^2-B^2),\qquad
 \bar m=m_0-L .                                                    \tag{4}
$$

At odd primes dividing $XY$, the raw node has abscissa zero and $m_0$ vanishes modulo that prime. For primes dividing $A$ this uses $3\mid A^2-3B^2$. At primes dividing $G$ the node has abscissa $-L$. In fact $G\mid\bar m$, since substituting $A^2=-B^2$ into $m_0$ and $L$ gives $-16B^6$ in both. At two the minimal equation, by $x=4x_0,\ y=8y_0+4x_0$, is

$$
 y_0^2+x_0y_0=x_0^3+\frac{L-R-1}{4}x_0^2-\frac{LR}{16}x_0.
$$

It is integral with node $(0,0)$ and $m_0/4$ even because $32\mid m_0$. Its discriminant is $(LRK)^2/2^8$ and $c_4=L^2+LR+R^2$ is a unit at every bad prime. This checks semistability and the lift at every prime.

## 2. Two isogenies and the odd places

For $y^2=x(x-a)(x-b)$ put $s=a+b$ and consider

$$
 x_1=x-s+ab/x,\qquad y_1=y(1-ab/x^2),\qquad
 y_1^2=x_1(x_1^2+2s x_1+(a-b)^2).
$$

These formulas give the degree-two isogeny at the root zero, as one sees by substitution and the quadratic equation for $x$ over $x_1$. It preserves the raw differential. Also

$$
 d(y/x)=(x-ab/x)w.
$$

Thus the lift with coefficient $m_*=2m_{\rm src}+s$ on the target pulls back in de Rham cohomology to twice the source lift. In the raw frames $xw$ generates the respective quotient over the field.

Suppose $a,b$ are integral and not both zero modulo an odd place. The target discriminant is $256ab(a-b)^4$. When $ab$ vanishes modulo that place its node has abscissa $-s$, and the source node has abscissa zero. When $a=b\ne0$ in the residue field the respective abscissae are $0,a$. In both cases the displayed coefficient rule takes the source nodal condition to the target nodal condition. These double roots are not triple roots. Thus both raw equations are minimal, with good or multiplicative reduction, at every such place.

On $E_0$ first shift $x$ to $x+L$, so $a=L$, $b=K$, $m_{\rm src}=\bar m$ and $ab=h^2$. The two nonzero roots on the first target are

$$
 \alpha=-a-b+2h,\qquad \beta=-a-b-2h.
$$

For the second isogeny shift $x_1$ to $x_1-\alpha$. The other roots and two combinations are

$$
 \begin{aligned}
 a'&=-\alpha=(X-Z)^2,& b'&=\beta-\alpha=-4h,\\
 s'&=a'+b'=a+b-6h,& U&=a'-b'=(X+Z)^2 .
 \end{aligned}
$$

At an odd place with $b'=0$ in the residue field exactly one of $a,b$ vanishes, so $a'$ is a unit. The preceding calculation therefore applies twice, including at the primes above three. The second target and coefficient are

$$
 E_2:\ y^2=x(x^2+2s'x+U^2),\qquad
 m_2=2(2\bar m+a+b+\alpha)+s'=4\bar m+a+b-2h.                    \tag{5}
$$

These give the desired curve and splitting over $F$.

With the generic differential twice the raw one on (5), the weighted coordinates are

$$
 \begin{split}
 C=4s'^2-3U^2,\qquad D=9s'U^2-8s'^3,\qquad
 T=3m_2-2s'=12\bar m+a+b+6h,\\
 \frac{C^3-D^2}{1728}=-\frac{h U^4 a'}4 .
 \end{split}                                                       \tag{6}
$$

Indeed the raw $c_4,c_6,12m_2-b_2$ are $16C,64D,4T$. All ideal exponents $n_v$ in (2) of [IR72](74-marked-surface.md) vanish at the odd places.

## 3. Both dyadic minimal frames

At either place above two, write $v(2)=1$. As $(X-Z)(X+Z)=-Y^2$, the two valuations $v(X-Z),v(X+Z)$ are $1,2m-1$ in some order. They are interchanged at the conjugate place. We give explicit local changes with $f(x)=x(x^2+2s'x+U^2)$,

$$
 x=u^2 x_0+r,\qquad y=u^3(y_0+x_0/2).
$$

Then

$$
 y_0^2+x_0 y_0=x_0^3+
  \left(\frac{3r+2s'}{u^2}-\frac14\right)x_0^2+
  \frac{f'(r)}{u^4}x_0+\frac{f(r)}{u^6}.
                                                                    \tag{7}
$$

The minimal lift coefficient is $(m_2+r)/u^2$.

* If $v(X-Z)=2m-1$, take $u=4$, $r=-s'$. Here $v(a')=4m-2$, $v(U)=v(s')=2$, and $-s'/4=h-a'/4\equiv1\pmod4$, since $h\equiv X^2\pmod{2^{2m-1}}$. The linear and constant numerator terms in (7) are $U^2-s'^2=16ha'$ and $r(U^2-s'^2)$, respectively. Their normalized coefficients are even. Also $m_2+r=4(\bar m+h)$ is divisible by $32$.
* If $v(X+Z)=2m-1$, take $u=8$, $r=0$. Now $v(a')=2$, $v(U)=4m-2$, $s'=U-8h$ has valuation three, and $s'/8\equiv-h\equiv1\pmod4$. The linear and constant numerators are $U^2,0$, with even normalized coefficients. As $b-a=Y^2$ and $h\equiv-a\pmod{2^{2m-1}}$, one has $m_2=4m_0+(b-a)-2(a+h)\equiv0\pmod{128}$.

Consequently the equations are integral with $a_1=1$, $a_3=0$, $a_4,a_6$ even. The node is $(0,0)$, $c_4$ is a unit, and both minimal lift coefficients are even. The exponents for (6) are $n_v=2v(u)-2$, namely two and four. The local discriminant exponents from (6) are respectively $4m-8$ and $16m-32$, both positive. The coefficient ideal has norm $2^6$.

The lift really defines an integral splitting of the Hodge quotient over $F$. Its line in generic cohomology maps isomorphically to the quotient. In each minimal basis the lift with the computed coefficient generates the local primitive quotient and lies in the ordinary lattice by the single nodal condition. These local splittings agree on the generic fiber by the displayed changes of frame, so give the claimed splitting globally. This uses no global free generator of the minimal Hodge line.

## 4. Contact and field cost

At $v\mid G$ put $e_v=v(G)$. It is a positive even integer because $\sqrt G\in F$. In (6) we have $v(h)=3e_v/2$, and $U,a'$ are units. Since $3\nmid G$ and $G\mid\bar m$, we have

$$
 d_v=3e_v/2,\qquad C\equiv a^2,\quad D\equiv a^3,\quad
 T\equiv a\pmod{G\mathcal O_{F,v}},\qquad b_v\ge e_v .
$$

This uses the original reduced mark, with the lift acquiring additional contact on its own. The remaining places all give nonnegative contributions to $Q_1-W$. Hence

$$
 Q_1-W\ \ge\ \frac12\sum_{v\mid G}(e_v-1)\log Nv
       =\delta_F+\log\frac{G}{\operatorname{rad}G}
       \ \ge\ \tfrac12\log G\ \ge\ \delta_F.                       \tag{8}
$$

Indeed a prime of odd exponent $k$ in $G$ ramifies and contributes $(k-1/2)\log p$, whereas one of even exponent contributes $(k-1)\log p$. The second inequality also follows immediately from $e_v-1\ge e_v/2$. No squarefree-value theorem for $3^{2n}+2^{2m}$ is needed.

At either embedding put $z=X/Z$. We have $-1\le z\le1$, and

$$
 s'/K=z^2-6z+1,\qquad U/K=(z+1)^2,\qquad a'/K=(z-1)^2 .
$$

The polynomials giving $C/K^2,D/K^3$ have no common zero on this compact interval. A common zero in (6) would force both $s'$ and $U$ to vanish, which is impossible by these formulas. Therefore the height comparison is uniform,

$$
                      H=\log K+O(1)=3\log G+O(1).                 \tag{9}
$$

Finally $j$ is a rational function of $z$ with unequal pole orders eight and two at $-1,1$. Indeed the discriminant divided by $K^6$ is proportional to $z(z+1)^8(z-1)^2$, and $C/K^2$ does not vanish at either point. Thus $j(z)\ne j(-z)$ except at finitely many $z$. Conjugation of $F$ interchanges $z,-z$, which gives the field equality in (1) away from these exceptions.

## 5. Small size, density and distinct fields

For a degree-two isogeny in the raw frames of §2 the squared Hodge norm of the target differential is half that on the source by pullback and integration. The coefficient of the projection of the target lift on that differential is twice the source coefficient by the pullback relation and Hodge functoriality. The physical size is their product in absolute value divided by $\pi$. It is unchanged, and is also unchanged by each frame transformation. In particular at both embeddings the size is the one on $E_0$.

Take the embedding with $Z>0$ and write

$$
 q=B/A,\qquad z=\cos(3\arctan q),\qquad
 y=\sin(3\arctan q),\qquad
 t=z^2,\qquad x_\ell(q)=\frac{\ell(1+q^2)-q^2}{q}.
$$

By (4), $m_0/K=x_\ell(q)zy$. With the functions of [IR30 §2](32-cubic-hodge-obstruction.md), the actual size is

$$
 S_\sigma=\frac{|f(t)-t+x_\ell(q)zy|}{w(t)},\qquad
 f(t)=1-\frac{E(t)}{\mathsf K(t)}+w(t),\qquad
 w(t)=\frac\pi{4\mathsf K(t)\mathsf K(1-t)},                       \tag{10}
$$

where $\mathsf K,E$ are the complete elliptic integrals with squared-modulus parameter. The formula for $f$ uses Legendre's relation.

Fix $q_0=1/\sqrt3<q_1<1$. On $(q_0,q_1]$ one has $z<0$, $y>0$. For fixed positive $\ell$ and $q\downarrow q_0$ the expression inside the absolute value in (10) is positive. Indeed $w(t)\gg1/\log(1/t)$ near zero and $1-E(t)/\mathsf K(t)>0$, while the other terms are $O_\ell(\sqrt t)$. The bound for $w$ follows by bounding the integral for $\mathsf K(1-t)$ near the endpoint by a constant times the integral of $(t+u^2)^{-1/2}$. At $q=q_1$ the same expression is negative for every sufficiently large positive $\ell$. Hence there is a zero $q_\ell$ in the interval. We can approach it by distinct ratios $2^m/3^n$ with both exponents arbitrarily large, by density of the irrational rotation $n\log_2(3)$ modulo one. For each such fixed $\ell$, (10) approaches zero. The expression is analytic and nonconstant on this interval, so zero values can be avoided as well.

Whenever $S_\sigma\le1$ one has $M=O(1)$ uniformly, either by the general bound for the orthogonal coefficient or directly here. Equation (10) bounds $|x_\ell(q)zy|$ uniformly, and (6) gives

$$
                   T/K=1-11z^2+6z+12 x_\ell(q)zy
$$

with the sign of the $6z$ term reversed at the second embedding. Use (9) in its pointwise form.

Consider the real analytic parametrizations of the weighted points given by these formulas on $(q_0,q_1)$ for the different $\ell$. Any fixed proper algebraic locus can contain the whole parametrized arc for only finitely many $\ell$. Indeed at fixed $q$ its image would contain infinitely many distinct values of $T/K$ with the other two coordinates fixed. For generic $q$ these give infinitely many distinct points of one fiber of the modular function. The modular function varies with $q$, so the locus would contain a dense union of fibers. Equivalently a weighted polynomial vanishing on infinitely many of these arcs vanishes identically as a polynomial of $T$ at each generic $q$, and each coefficient in $C,D$ vanishes for varying $j$, making the polynomial zero. For every other $\ell$, intersection with the arc is isolated near $q_\ell$ by analyticity. Thus one may avoid any finite list of proper loci, and also the finitely many modular exceptions of §4, in choosing the approximants. Enumerate the algebraic loci over $\overline{\mathbf Q}$ and take $\ell$ tending to infinity through multiples of 32 to obtain the asserted sequence.

To arrange pairwise distinct fields, it suffices to show that a given squarefree part of $G$ occurs only finitely often. We include the argument. In the Gaussian integers $A+iB$ and $A-iB$ are relatively prime, since a common prime would lie over two and their norm is odd. If $\operatorname{sf}(G)$ is fixed, unique factorization gives $A+iB=\gamma\beta^2$ with $\gamma$ in a finite set, including units. Indeed every split prime occurs on just one side of the conjugate factorization and inert primes cannot occur. Fix $\gamma$, and in the fixed field $\mathbf Q(i,\sqrt\gamma,\sqrt{\bar\gamma})$ put $u=\sqrt\gamma\beta$, $v=\sqrt{\bar\gamma}\bar\beta$. The algebraic integers $u\pm v$ and $u\pm i v$ are units outside the primes over two and three by the factorizations of $2iB,2A$. Dividing

$$
               (1+i)(u+v)+(1-i)(u-v)=2(u+i v)
$$

by the right side gives a two-variable unit equation over this fixed field. Its classical finiteness theorem gives finitely many ratios $(u+v)/(u-v)$ and thus finitely many $(A+iB)/(A-iB)$. Since $A,B$ are coprime and positive this gives the assertion. This argument is needed only for distinctness of the fields.

**Checks.** The accompanying standard-library script [check_hodge_quadratic.py](../../computations/CP-IR72/check_hodge_quadratic.py) checks (3)–(7), the congruences giving (8), and nonrationality of the modulus on 240 models including nine distinct values of $G$ with a nontrivial square factor. Both dyadic frames are checked separately by integral arithmetic to higher precision than the valuations tested. The general conclusion follows from the proof.

[Checkpoint and tests](../../checkpoints/CP-IR72-marked-surface.md)
