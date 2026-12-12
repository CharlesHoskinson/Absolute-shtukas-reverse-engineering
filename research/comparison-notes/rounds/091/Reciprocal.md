# A balanced comparison for the entire reciprocal quadratic locus

Local argument pending review. Take a quadratic point x on the projective line with the three marks 0,1,∞, no omissions, such that its conjugate is x⁻¹. Parameterize it by

    a/b = x+x⁻¹−2,    b>0,    gcd(a,b)=1,    c=a+4b.

Exclude ac zero or a rational square. Conversely every such parameter gives two conjugate points over F=Q(√(ac)). Use the unmodified line C=O(1) with the sup metric of [round 90](../090/Quadratic.md). Put M=max(|a|,b), let Γ be the reduced contact ideal, R=log NΓ/2 and δ=log |disc F|/2. With sf(n) the positive squarefree part of |n|, the cost is governed by

    h=deg C=½ log M+O(1),
    R+δ=log rad(|ab|)+½ log sf(c)+O(1).                      (1)

The constants here and below are absolute. At level one there is a concrete IR65 rational-order comparison of signed log cost between h−R−δ and h−R−δ+½ log 2. The same comparison at the primitive top of any dyadic level, weight one, adds at most log 2. See [Separation](Separation.md) for the distinct behavior of the ordinary IR64 comparison.

## Finite and infinite calculations

Write e for the second coordinate section at [x:1] and f=(x−1)e. Let P be its zero ideal in C. In a local primitive pair [X:Y], f corresponds to X−Y. The identities (X−Y)²/(XY)=a/b and (X+Y)²/(XY)=c/b give

    P²=(a),    C=P⁻¹ f,    Γ=rad((ab)) in O_F.

Indeed at a prime of b exactly one of X,Y vanishes modulo the prime, with order equal to the order of b. At every other prime both are units. Then X−Y has half the order of a. The denominator ideal of x has norm b, since the two vanishing coordinate ideals are exchanged by conjugation and have product (b). At the infinite places the norms of f both equal |x−1|/max(1,|x|), unchanged by inversion, and equal √|a| exp(−h) by the degree formula. The primitive minimal polynomial bX²−(a+2b)X+b has coefficient maximum comparable to M. Its Mahler measure is exp(2h) by the denominator calculation, giving the first estimate in (1).

At an odd prime dividing a, ramification occurs precisely for odd exponent because gcd(a,c) divides 4. Then Γ contributes half log p to R and the discriminant contributes the other half. Even exponent gives the whole log p from Γ. An odd prime of b is unramified and contributes log p. Odd primes dividing c alone contribute half log p exactly for odd exponent. The dyadic discriminant exponent is at most three. This proves (1).

## The half-ideal cancels

Set J=P Γ⁻¹. Outside 2 this is extended from a rational fractional ideal. Indeed at an odd ramified prime of a the order in J is v_p(a)−1, even. At unramified primes the orders in every factor over p agree. The only possible obstruction is a ramified prime over 2 with odd order in J. Choose a positive rational r with p-adic orders equal to the common orders divided by the ramification index, rounding **up** at 2. Then

    (r)⊂J,    [J:(r)]≤2.

Let Δ be the signed fundamental discriminant. Sending f to r/√Δ maps C integrally into Γ*=Γ⁻¹/√Δ since (r)⊂P Γ⁻¹. Its two archimedean operator norms agree. Their common logarithm is h−R−δ+½ log[J:(r)], by the degree formula. On the restriction of scalars the real operator norm is this same common norm. This is IR65 at level one, using the actual field lattice. The lower bound is IR65 (15). For the primitive dyadic top multiply by 1−ζ₂ as in [Lift](../090/Lift.md) for positive depth. Integrality follows from the pure projection test in IR65 §9. At a level supported only at 2 the pure comparison costs at most an additional log 2.

This construction uses the field multiplication in IR65. Transferring an ideal factor across the tensor product in the ordinary IR64 problem would need extra justification. [Separation](Separation.md) shows an unbounded difference in optimal signed costs.
