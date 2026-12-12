# Plane Jacobian heights with a cubic through the base conditions

Local deduction from [IR49 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/78ec84ab32feaefc8ad147d735c94edaebe7eb6b/research/independent/51-jacobian-minors.md), pending review. In the notation of that note take r=3 and four forms of common degree l with generic Jacobian rank three. Suppose a sequence of point blowups π:Y→P² resolves the map G, and an effective divisor represents −mK_Y for some positive m. Then, off a proper closed set, over every number field with uniform constant,

    h(W_G(x)) ≤ 3 h(G(x)) + O_G(1).

Indeed on Y let L be the pullback of the target hyperplane. The four sections generate L, and their first-jet minors are sections of K_Y+3L. On the full-rank open they give W_G by Euler's identity and change of coordinates. Thus their projective height is at most h_K + 3h_L + O(1). One way to see the inequality even at varying bad places is to use the upper bounds on the section norms on the projective model, integral outside a fixed finite set, and sum with normalized local weights. The effective section of −mK_Y gives −m h_K≥−O(1) away from its zero locus by the same argument. Discard the exceptional images and that locus. All data can be fixed over a finite extension, with no cost depending on the field of the point.

This covers **any resolution by at most nine geometric point blowups**, including infinitely near centers. Start with ten cubic coefficients. At each blowup pull back the current anticanonical sections vanishing at the center and divide by the exceptional divisor. This costs at most one dimension by the blowup formula for K. After nine steps there is still a nonzero section. For distinct centers any cubic through all of them works, irrespective of their number or the multiplicities of G. More generally one may use degree 3m and impose multiplicity m successively in the same way. Failure of this sufficient criterion has no implication in the opposite direction.

## Twelve points and large losses at variable primes

Fix m≥2 and put

    C=X(X−Z)(X−2Z)+Y³,    Q=Y(Y−Z)(Y−2Z)(Y−3Z),
    G=(C^m X^(m+1)+Q^m Z, C^m Y^(m+1), C^m Z^(m+1), Q^m X).

The four forms have degree 4m+1. If C≠0 the middle two coordinates force Y=Z=0 at a base point, contradicting the first coordinate. If C=0 and Q≠0 then X=Z=0 is impossible. The twelve intersections C=Q=0 are affine and transverse. On Y=i with Z=1 the polynomial in X−1 is s³−s+i³ with discriminant 4−27i⁶≠0. At each center the two coefficient vectors of C^m and Q^m are independent by their third and first entries. One blowup resolves it, since C,Q are local parameters and their leading m-th powers have no common zero on the exceptional line. Thus L²=(4m+1)²−12m²>0, proving image dimension two and generic full cone rank in characteristic zero. The cubic C pays for all twelve exceptional curves.

At x=(p,ap,1) with p prime and a a fixed positive integer, the gcd of G is divisible by p^m. Therefore l h(x)−h(G(x))≥m log p−O(1). For any ε<2m−3 this exceeds the sufficient threshold in IR49 (10) as p grows. The union over a is Zariski dense since each of infinitely many distinct lines contains infinitely many such points. No fixed exceptional locus removes this discrepancy. The bound above applies without a loss restriction. This does not prove the general estimate for plane maps.

For a finite check, at the origin the local columns G,G_X,G_Y have orders at least m,m−1,m−1. Their leading determinant vanishes by Euler on the degree-m part, so every minor has order at least 3m−1 after using the homogeneous Euler identity. In fact the homogeneous third column itself has order at least m and its leading part is a multiple of that of G. This gives divisibility by p^(3m−1) at the test points. [Exact checks](plane.py) cover 840 samples.
