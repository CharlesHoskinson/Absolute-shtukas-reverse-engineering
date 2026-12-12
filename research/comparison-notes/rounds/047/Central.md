# Four simultaneous norm equations and the outside valuation correction

Use [Result](Result.md) and its binary representative B. Write α=B k y² for a sought quartic radicand, where k is a product of the seven K elements there. Let U be upper step two. The four commuting central involutions A,C,D,U² of G fix F. For each σ the equation for the correction is

    y σ(y) ≡ q_σ modulo E8*².

Here and below y is a field element. These are squareclasses of norms from E8 to the individual fixed fields, considered after inclusion back into E8. With L=x(A₈)−1 and M=c+d the targets are

| σ | q |
|---|---|
| A | 7 X t b ζ₈ L M |
| C | t b c d L |
| D | 7 t b c d L M |
| U² | 15 X t b c ζ₈ L M |

## Proof

For each central involution the shift C_σ in Round 45 is even and the quotient σ(B)/B is square. Indeed the binary conjugation equation proves the latter assertion since i is fixed. The quotient is supported on the allowed places because the F factor cancels identically. Thus the conjugation difference of the quartic Kummer log of B is an even character unramified away from the allowed places, even if B itself has additional ramification there. More precisely the assertions involving B alone can first be made on the absolute group. The difference descends to N since its quotient radicand is a unit outside the allowed places. Subtract this difference from C_σ and divide by two to get a binary character. The base factor k has zero difference since σ fixes K and i. The effect of y² is exactly the binary character of y σ(y).

[residual.py](residual.py) checks each row of the table by evaluating that divided difference and the indicated product on all the primes of [Detection](Detection.md). For U² add the U differences on two successive edges. Both sides have allowed support. Indeed M(c−d)=1 and L=(a+b)b(1−ia) by tangent halving. The factors are units outside the allowed places by a²−b²=1 and (1−ia)(1+ia)=1+r. The [four rows source](residual.py) are independent, and detection proves equality of characters. The other two rows S and U fall outside the binary span tested in that script. The four central equations are necessary. The remaining conjugations still have to be enforced.

## Testing the proposed argument

One approach is lifting a cocycle of squareclasses to a multiplicative cocycle and applying Hilbert 90. There are three qualifications.

* For S one must include cyclotomic inversion in the transformation of a quartic Kummer character. Nor is C_S even, since its value on the λ translation is one. One may divide the **difference** after using the correct binary solution. The roots asserted for the individual factors in the proposed argument need not exist.
* A root-of-unity change alone cannot make the displayed C target a multiplicative cocycle on the order-two subgroup. C negates a and fixes b,c,d,t,i. The norm of q_C is −(t b c d)² b²(1+r). At a place above 17 with r reducing to 1 this has positive valuation since b and d vanish, 1+r is a unit, and the other factors are integral. No power of ζ₈ changes this. This disproves the restricted shortcut for this representative. It leaves changes by general squares available. The five readout relations of Round 46 alone do not present G.
* The suggested correction of valuations over K does work once all conjugation equations hold on the absolute group. Indeed if α is any such radicand, parity as in Result makes all outside valuations even. The conjugation differences are unramified outside the allowed set. Since inertia there acts trivially on i, the valuations of α divided by two modulo two are constant on primes over each K place. This uses the odd cyclotomic factor and the fact that E8/K is unramified there. Hence these parities descend to an ideal of K away from the allowed set.

There is no class group obstruction to matching that ideal modulo squares. K has two real places and ten finite places above 2,3,5,7,17,43,89. The primes 2,3,5,43 ramify and 7,17,89 split. Its S-unit group modulo squares has dimension twelve by the unit theorem including the sign. The upper bound of twelve in Detection therefore forces the S-class group to have zero 2-torsion by the Kummer exact sequence. Since this class group is finite, doubling is surjective. Choose κ in K with the prescribed outside parity and multiply α by κ². The conjugation differences remain unchanged because this adds a doubled binary character from K. All outside valuations are now divisible by four, so the fourth-root extension is unramified there. This argument cannot justify applying the finite test to an unchecked ramified candidate.
