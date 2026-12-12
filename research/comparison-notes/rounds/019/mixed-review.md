# Audit of the mixed symbol and a finite derived Hodge test

**Verdict.** [Mixed.md](Mixed.md) correctly proves order five for the integral Bockstein and its mod-25 reduction. Its coefficient-triangle ambiguity is genuine. I can additionally detect the **mod-5 reduction of the original finite degree-one cup** by a negative-degree derived Hodge class. This is a different assertion from nonvanishing of its Bockstein. It does not on its own determine whether the original class has order 5 or 25.

## Steinberg and balancing

Use the [AP176 ordinary overlap](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/109-ordinary-weighted-cup-overlap-obstruction.md) with the coefficient splitting atlas and without a second Kummer root. Since $r(g-1)=0$ and $r^{25}=5$, $X=g-1$ is killed by 5. The intermediate binomial coefficients of degree 25 are divisible by 5. Hence $X^{25}=0$. Also $Y=rV_1$ is topologically nilpotent and $XY=0$.

The [AP164–165 norm](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md) applies at every stage with exponent 5, parameter $u_i$ and unit factor 1. Invertibility of $1-u_{i+1}$ follows from the factorization of $1-u_{i+1}^5$. Projection against the pulled-back first Kummer class gives $s_i=5\operatorname{Tr}(s_{i+1})$. No assertion about generic injectivity on this singular base enters. Composing maps into the initial complex gives a compatible division tower in its integral degree two. Derived completeness suffices: the weighted shift $T$ on a product of copies of $C/5^m$ satisfies $T^m=0$ in the derived category. Thus $1-T$ is invertible there and after passing to the limit over $m$. Products of modules are exact, so the kernel on the product of degree-two cohomology groups is zero. This step would not follow merely from checking each finite reduction of an integral class independently.

With $a=c/(c-1)$ the identity for $1-U$ has the right signs since $(1-a)c=-a$ and $1-a=-a/c$. In the alternating sum of four Steinberg identities the surviving terms are $\{1+x,1+y\}$ and $\{1+y/c,1+cx\}$. Graded commutativity gives the claimed equality. The substitutions hold $c$ fixed even when it is later chosen using $X$. At $c=2$ followed by $c=(1+X^4(1+X))/2$ both $c$ and $c-1$ are units. The composed second entry is unchanged by $XY=0$, and the first is multiplied by $1+X^5=g^5$. This kills five times the integral product. The AP176 two-form test has coefficient $-384\equiv1\pmod5$ up to sign. It rules out both zero and divisibility by 5, proving the two stated exact orders.

## Coefficient triangle

Let $C$ be the weight-two integral syntomic complex of the overlap and $A=H^1(C)$. Exactness gives $5\alpha=\operatorname{red}_{25}\eta$ and $\eta=5\delta$ as in Mixed.md. By the same exact sequence the ambiguity of $\delta$ is exactly $5A+A[5]$. The example in the note is valid: on the summand with differential 5 the element 5 modulo 25 has Bockstein 1 modulo 5, and adding the free coordinate 1 changes the order without changing that Bockstein.

A second equivalent test uses the coefficient triangle from $0\to\mathbf Z/5\xrightarrow{5}\mathbf Z/25\to\mathbf Z/5\to0$. Let $\partial$ denote its connecting map, and $\bar\alpha$ the reduction of $\alpha$. Then
$$
5\alpha=0\quad\Longleftrightarrow\quad
\bar\alpha\in\operatorname{im}\bigl(\partial:H^0(C/5)\to H^1(C/5)\bigr).
$$
Indeed inclusion after reduction multiplies by five. The integral Bockstein of $\bar\alpha$ is $5\beta_{25}\alpha=0$. That only gives an integral lift of $\bar\alpha$, while the image above consists of reductions of integral 5-torsion classes.

## Additional finite test on the actual overlap

Use the marked-point specialization of AP176 with $V_1=3$, $r=y$, $g=1+x$, $T_i=4$, now into
$$
S=\mathbf F_5[x,y]/(x^{25},xy,y^{25}).
$$
All relations hold since the residue unit is 3, $(1+x)^{25}=1$ and $xy=0$. Crucially, $x^5$ has not been discarded. The finite coefficient reduction takes the degree-zero root $g$ to $g^5$ in $\mu_5$, by the multiplication triangles for the weight-one Kummer complex. Thus $\bar\alpha$ projects here to $128[(1+x)^5]_5\cup K_5(1-3y)$.

Apply AP176's multiplicative derived Hodge projection reduced modulo 5, followed by the natural map to relative cotangents over $\mathbf F_5$ and then derived tensor with the residue field $k=\mathbf F_5$ at $x=y=0$. This is the fiber of a cotangent complex, not the cotangent of the point. The target in degree one, weight two is
$$
H^{-1}\!\left(\mathbf L\Lambda^2 (L_{S/k}\otimes_S^{\mathbf L}k)\right).
$$
The comparison to the relative target uses the ordinary reduction map from derived mod-5 coefficients on an $S$-complex to that complex, together with cotangent functoriality.

To identify the first factor, first work on $P=\mathbf Z_5[T]/(T^5-1)$. Its completed absolute cotangent is the free two-term presentation
$$
P e\xrightarrow{5T^4}P\,dT,\qquad e=[T^5-1].
$$
The completed contribution from $\mathbf Z_5/\mathbf Z$ is zero by flat reduction modulo 5. In the mod-5 cotangent the class $e$ in degree $-1$ has integral connecting image $T^4dT=d\log T$. The connecting map here is injective by regularity of $5T^4$ before reduction. By AP176's Kummer Bockstein and unit formula the Hodge image of $[T]_5$ must therefore be $e$ up to sign. This identifies a finite class without assuming any evaluation of a chosen Kummer nullhomotopy.

Under $T\mapsto(1+x)^5$ the relation maps over $k$ to $(1+x)^{25}-1=x^{25}$. In the cotangent fiber let $I=(x^{25},xy,y^{25})\subset k[x,y]$. Its $H^{-1}$ is $I/(x,y)I$ and its $H^0$ is spanned by $dx,dy$. Indeed the polynomial presentation and transitivity give these two groups since the relations have no linear terms. Higher syzygies are allowed. The first factor is the nonzero minimal generator $[x^{25}]$, the second is $-3dy$. Over a field the cotangent fiber splits as its graded homology, and 2 is invertible. Its second derived exterior power in degree $-1$ therefore contains exactly the tensor product of degrees $-1$ and zero. The detected class is
$$
\pm(-384)[x^{25}]\otimes dy\ne0.
$$
In particular $\bar\alpha$ is nonzero and the integral lift just deduced is nonzero modulo 5. The original finite class is not divisible by 5 in $H^1(C/25)$.

**Limit of this test.** Having a nonzero reduction does not imply order 25. For example a summand $\mathbf Z_5\xrightarrow{5}\mathbf Z_5$ in degrees zero and one gives a nonzero order-five class in degree one modulo 25 whose reduction is nonzero. It can be added to the Bockstein example of Mixed.md. The relative characteristic-five projection used above does not prove exclusion from the image of $\partial$. I have no exact-order upgrade for $\alpha$ on the full ordinary overlap.

A in-memory check verified the binomial divisibilities, the mixed coefficient modulo 5 and the ambiguity identity for cyclic groups of orders $5$ through $5^5$. These checks supplement the argument.
