# Descent audit and proof that the 21 classes span

The 21 columns of [basis.txt](basis.txt) are a **basis** of H¹(H,𝔽₂) for the H of [Restriction](Restriction.md). The following upper bound removes the need for certification of the reported class group. All dimensions below are binary dimensions with the original ramification set S, including primes above two.

## Upper bound by quadratic descent

Write d(K) for the dimension of the S-unramified squareclasses of K. For a quadratic step L=K(√a) inside the tower the exact formula is

    d(L) = 2d(K) − 1 − rank(χ_a cup − on H¹(K,𝔽₂)).

Indeed the sequence of the trivial line, the two-dimensional permutation module of the two cosets and the trivial quotient has connecting map cup with χ_a. Apply Shapiro and exactness, with the degree-zero connecting map of rank one. Throughout, H¹ denotes the group unramified outside S. All the fields are subfields of the same maximal S-ramified field, since taking a normal closure over the base introduces no other primes. Local Hilbert rows give lower bounds for the indicated cup rank.

Start with K=ℚ(i). Its S-class group is trivial by the Euclidean algorithm, and there are eight finite places over S, with 5 and 17 split. Thus d(K)=9 by the S-unit theorem. Put n=25585 and L=K(√n). For the first cup use the six primes over 5,7,17,43 in that order, with i=2,3 at the two primes over 5 and i=4,13 at those over 17. The Hilbert bits with n are

    i      110000
    1+i    100111
    3      110110
    2+i    011101
    4+i    011000

These five rows are independent. At each prime n has valuation one and −1 is square, so one tests the residue of the row element divided by n to the power of its valuation. At an inert prime the residue norm to the prime field detects nonsquares. For a vanishing split factor divide its rational norm by p and by the conjugate unit before testing. This gives d(L)≤12.

The second step is F=L(√1290). The following two L-classes give independent cup rows with 1290. Use a place over 3 where √n≡1 mod 3 and a place over 2 where √n≡1 mod 8. Both choices exist already over the corresponding rational local fields since n≡1 mod 3 and n≡1 mod 16.

    1+i                         11
    α = 145−180i+√n             01

The second entry of the first row follows from the norm 2 and (2,1290)₂ nontrivial. At 3 the first residue has norm 2 and α reduces to the rational unit 2 in 𝔽₉. For α at two the norm from ℚ₂(i) is (145+√n)²+180², four times a unit congruent to 5 modulo eight. Its Hilbert symbol against 1290 is nontrivial by the dyadic formula and local projection. Finally α is allowed because

    N_(L/K)(α) = 15(−30+58i)².

Away from S its two conjugate factors are coprime, since their difference is 2√n. Thus every valuation of α outside S is even. This supplies rank at least two, proving d(F)≤24−1−2=21.

## Independent lower bound and membership check

I replayed [rank.py](rank.py) in a separate process and obtained [rank.txt](rank.txt) exactly. The field basis is valid by squareclass independence of −1,1290,25585. Each printed row is a residue evaluation at one split prime with all 21 values nonzero and denominators invertible. A square relation gives zero on every such row. Highest-bit elimination certifies rank 21.

I inspected [basis.gp](basis.gp) and verified the resulting rational coefficient list independently of the class-group computation. GP was unavailable on PATH. For reproducibility the separate exact valuation check was as follows.

* Clear the common denominator of each column, supported on S. Compute the norm of the original column by pairing conjugates in reverse generator order and factor its numerator. There are 187 column and prime pairs outside S. The largest such prime is 8434901.
* For each pair (column,p) with norm valuation e use precision p^(e+1). For the three radicands d choose b equal to the first nonsquare among them, or 1 if all split. Put j_d=1 for nonsquares and zero otherwise. Lift a root of d/b^j_d by Newton iteration from its modular square root. Multiply by (√b)^j_d and use all eight independent signs.
* Evaluate the cleared column in the basis 1,√b, calculating the minimum of the two coefficient valuations, or the scalar valuation in the split case. The quadratic basis is unramified and integral at these odd primes. Require that every valuation be even and that the eight values sum to e, counting both embeddings of any quadratic factor. All tests succeeded with 1056 nonzero embedding valuations. Thus all columns lie in the required group irrespective of the heuristic S-class computation.

## Remaining descent

The central extension criterion in Restriction is sufficient. A section on H differs from the displayed one by a continuous binary character. Once the conjugation laws hold, the squares and commutators of the three chosen lifts reduce every word to an element of H followed by three ordered binary powers. Uniqueness of this form downstairs gives injectivity on the resulting graph, and continuity follows on the eight open cosets. Central changes of the chosen lifts have no effect on the relation tests, so their three bits can be set to zero while testing existence. They matter when selecting a specific primitive.

In fact the homogeneous ambiguity among the 21 correction bits after all descent tests has dimension four. Two successful sections differ by a global binary character, and conversely every global binary character acts. The seven global S-characters restrict with kernel the three characters of F/ℚ. Thus the full consistent affine system on correction bits has rank 17. This is a check on any implementation, conditional on existence as in Restriction. The explicit descending correction and local trace still require computation.
