# A weight-two class on the raw order at 25

Local deduction pending independent mathematical review. We use the relative syntomic comparison and the ordinary scalar interpretation of [Round 67](../067/Overlap.md). This time we construct descent data, since a necessary overlap condition alone cannot supply a class.

Let u be a rational five-adic unit. Put

    R = Z₅[T,W]/(T²⁵−5, W²⁵−25u),    d=5−T²⁵,    J=W²⁵−25u.

The letters T,W also denote the coordinates in a power series δ-base with φ(T)=T⁵, φ(W)=W⁵. We claim that a class in H¹_syn(R,Z/25(2)) has relative representative

    h = d T⁶ W + (d−T⁵) W⁵.                                    (1)

Here d is kept in the prism before evaluation. It would be wrong to substitute T²⁵=5 in (1).

## Model and truncation

Use [AKN relative cohomology, Theorem 1.2(1–3,6) and Corollary 6.11](https://arxiv.org/abs/2310.12770v2) and [AKN on truncated rings, §§3.4, 4.2–4.4](https://arxiv.org/abs/2405.04329v1). For fixed R take the Čech diagram for adjoining two free variables with the specified Frobenius lifts over Z₅. One can start with the p-completed polynomial cover, which is faithfully flat and formally smooth in the p-complete sense. Complete each term at 5 and the kernel of evaluation. This gives power series rings because each variable is nilpotent modulo 5 on R. This is the argument of Lemma 4.25 with two variables, using Theorem 1.2(6) for the cover. The base rings are p-flat and the targets are regular quotients as maps of rings. More explicitly, in degree q take d on the first copy, then J and the differences T_i−T, W_i−W for i=1,…,q. These sequences are regular also modulo five by elimination and monic division. In particular the pairs are relatively quasisyntomic. No regularity of the singular ring R is needed.

Use the twisted relative prism D with Nygaard filtration N. With the pulled-back Breuil–Kisin orientation the two-term complex is N² → D in degrees zero and one by can−φ₂. The level quotients are discrete and five-torsion-free before coefficient reduction by Proposition 3.30 and the power basis. Hence we can reduce modulo 25 termwise. Descent applies to both terms and the oriented fiber, using the natural unoriented maps on overlaps. Finite coefficient reduction commutes with totalization since the coefficient complex is perfect.

Quotient both terms by N⁴. On N^m for m≥4 the divided map carries a factor φ(d)^(m−2), lying in N^(5(m−3)) modulo 25. Since 5(m−3)>m, can−φ₂ is invertible on the removed tail by completeness. This is a levelwise quasi-isomorphism compatible with descent. We can therefore use a strict cosimplicial two-term complex of discrete modules after truncation.

## Two charts

Write T′=T+f and W′=W+g. In the truncated ring use coefficients modulo 25, reduce T²⁵ to 5−d and W²⁵ to J, and drop monomials of total degree ≥4 in d,J,f,g. Indeed the first higher equation generators have level five. The basis of Proposition 3.30 and induction on the levels give unique expansions with T,W exponents below 25. In particular d′=d and J′=J here by binomial expansion.

For the twist, the ratio of orientations on D is the image under w of the product in [AKN Lemmas 4.39–40](https://arxiv.org/abs/2405.04329v1), before taking its square. This comparison pulls back from the single T variable and the DVR Z₅[T]/(d) by functoriality. The first factor is φ(d′)/φ(d)=φ₁(d′). It equals one in the truncation. In fact the i-th difference term of φ₁(d′−d) contains binom(25,i)φ(d)^(i−1)φ₁(f)^i. For i=1 the coefficient vanishes, and for i≥2 use φ(d)=5 here and 25 dividing binom(25,i)5^(i−1). The later Frobenius factors remain one. This verifies use of the ordinary alternating differences in the chosen trivialization, including on triples.

For a monomial of level m≥2 compute φ₂ by sending T,W to T⁵,W⁵ and replacing each of d,J,f,g by

    1,   −5u,   L(T,f),   L(W,g),
    L(x,y)=x⁴y+2x³y²+2x²y³,

then multiplying by 5^(m−2). Use these rules on reduced monomials. In Lemma 3.26 the first higher generator vanishes here, δ(d)=1 and δ(J)=−5u modulo (25,N⁴), giving the displayed rule. For d use φ₁(d)=1. These rules include the divided images of the differences, which cannot simply be replaced by fifth powers.

## Explicit witness

Write Δ for right minus left. Set

    a = Δ(d T⁶ W)
    b = d[(5−T⁵)(W⁴g+2W³g²) −6T⁴W⁵f −12T³W⁵f² −5T⁴W⁴fg]
    c = d(W²⁴g+12W²³g²) + J(−6T²⁴f+3T²³f²).

All three belong to N². Applying the preceding monomial rule gives

    Δh − a + φ₂(a) = b,      φ₂(b) = c,      φ₂(c) = 0.

For instance the two terms of a linear in the differences are d T⁶g and 6d T⁵W f. Their divided images have linear coefficients (5−d)T⁵W⁴ and 6(5−d)T⁴W⁵. The constant-in-d parts cancel the linear terms from −Δ(T⁵W⁵) modulo 25. The extra d W⁵ in h supplies the 5d W⁴g term needed in b. The [exact expansion](check.py) checks all coefficients. Thus Δh=(can−φ₂)(a+b+c).

On the triple overlap a is a difference. For b and c, factor out d or J. The remaining polynomials only need degrees one and two in the differences. For A f+B g+C f²+D fg+E g² the cocycle identity at those degrees follows from A_T=2C, A_W=B_T=D and B_W=2E, by expanding once more at the second chart. For b the mixed coefficient is −5T⁴W⁴ since −30≡−5. For the J part of c the f derivative gives −144≡6. For its d part the g derivative gives 24. These identities also follow by [direct triple substitution source](check.py). Degeneracies vanish. There is no further component in total degree one. This proves the descent assertion using the stated comparison theorems. The [trace](Trace.md) detects nontriviality.
