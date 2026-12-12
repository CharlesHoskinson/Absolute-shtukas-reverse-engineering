# Integral point estimate for a large power block

Let e≥2 be fixed, and let d,B,C be nonzero integers of absolute value at most X^K for fixed K. For 1≤t≤X^(x+o(1)) and |z|≤X^K the equation

    d z²=B t^e+C

has at most X^(x/2+o(1)) integral solutions, for fixed limiting x≥0. Only e=3,4 is needed in [Count](Count.md). Here is an elementary determinant proof.

Fix η>0. Choose a prime p of size between X^(x/2+η) and a constant times this quantity avoiding 2edBC. This is possible by Bertrand's postulate on a fixed number of consecutive dyadic intervals, since only boundedly many primes of that size divide the product. There are at most 2p solution classes modulo p. Each class is smooth since simultaneous vanishing of both partial derivatives would force t=z=0 modulo p and p|C.

For any 2l points in one class evaluate the 2l monomials t^i and z t^i, 0≤i<l. Their determinant is divisible by p^(l(2l−1)). Indeed one coordinate is a parameter, and the other expands about a chosen integral solution as an integral p-adic power series in the parameter difference. The coefficients are obtained recursively by dividing by the unit partial derivative. The series converges for differences divisible by p and gives the unique solution in the chosen class for that parameter by the unit derivative. In the determinant expansion, the parameter-difference exponents must all be distinct since equal exponents give proportional columns. Thus their sum is at least 0+⋯+(2l−1).

The absolute determinant is at most

    (2l)! X^((x+o(1))l(l−1)+Kl).

Take l fixed sufficiently large in terms of K and η. The divisibility exceeds the size bound for large X, so all such determinants vanish. All points in this class therefore satisfy one nonzero rational equation P(t)+zQ(t)=0 of degrees below l, including when the class has fewer than 2l points. Eliminating z gives dP²−(Bt^e+C)Q², a nonzero polynomial since Bt^e+C has simple roots and cannot be a rational function square up to a constant. Thus at most O_e(l) solutions occur per class. Summing over classes and letting η tend to zero proves the bound. Nonzero C is essential when e is even.
