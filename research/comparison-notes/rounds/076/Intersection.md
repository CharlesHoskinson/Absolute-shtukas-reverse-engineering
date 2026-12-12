# Scalar total fiber for two factors

Local conditional deduction with [Residue](Residue.md) inputs. For t_a=Z^M−a and t_c=Z^M−c with distinct positive parameters, take the total fiber Q of the square in [Round 75](../075/Cover.md). Evaluate on the unit, with finite coefficients and twist b=i+1. First take the fiber in the a direction, then the c direction. The first calculation gives ordinary cochains of C_a mapping to cochains of C_a with the one generator a−c, with twist reduced by one and shift −2. This second equation is regular since C_a is five-flat and a−c is a nonzero constant. Applying single-generator Thom again gives

    Map_X(1,Q{b}) ≃ RΓ_syn(R,Λ(b−2))[−4],
    R = B[Z]/(Z^M−a,a−c).

Thus the scalar degree-four group at i=2 is μ_M(R), by [Bhatt and Lurie, Theorem 7.5.6, PDF page 184](https://arxiv.org/abs/2201.06120v1). Indeed at finite coefficients the unit complex shifted by −1 gives in degree zero the kernel of the Mth power map on units. This computation uses scalar sections of the total fiber. Replacing the unit by the proper pushed strict source changes the mapping problem.

Take M=25 and the two opposite signs at contact seven in the root channel. Then a−c is a unit times 5⁷. The ring R is free of positive rank over Z/5⁷ by successive monic equations. Its constants contain 1+5⁵ of exact order 25, since the fifth power differs from one by a number of valuation six and the 25th power by one of valuation seven. More generally for h=ord₅(a−c)>n, the constant 1+5^(h−n) has order 5^n. For x divisible by five the term 5x has uniquely minimal valuation in (1+x)^5−1. Iterating proves the order formula.

This example refutes a small-exponent shortcut for the scalar group. It does not prove that this class is the boundary of a supported input. Even if such an input exists, the period lift of [Branches](Branches.md) prevents the extra residue from supplying the forbidden proper map. There is no inference of a vanishing theorem for Q.
