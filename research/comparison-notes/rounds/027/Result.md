# AT-1, an odd-place compensation through modulus 32

All deductions here use the pinned duality, local frames, synchronized residual calculations and prescribed integral class identified below. No new construction of the prescribed cocycle is claimed.

## Claim

For the [CB72](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/50-actual-dyadic-selmer-lifting.md) fiber 96+119=215 at weight four let U_n denote the global dual classes modulo 2^n admitting integral local lifts everywhere. Use M=(η,H′,Z′) for their dyadic evaluations and R for their five odd free coordinates as in [Digits](Digits.md) and [Projection](Projection.md). There is a single integral 3 by 2 matrix C such that

    C ≡ ((1,0),(1,0),(0,1)) mod 2,
    M(x) = C (R₃(x),R₇(x))ᵗ  mod 2^n  for x∈U_n,  1≤n≤5.

In particular all three evaluations vanish through 32 on the subgroup with odd localizations in the reductions of integral torsion. This concerns the actual finite arithmetic groups with specified conditions. Unrestricted global finite classes need not satisfy the conclusion.

## Three columns suffice

Use [AP146](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/85-strict-termination-and-all-synchronization.md) with equal precisions. In the four norm coordinates c₁ through c₄ modulo the global integral torsion residuals, U₂ and U₃ have all four directions, U₄ has c₂=0, and all U_n from n=5 on have only c₃,c₄. The two stable directions lift to the actual integral basis Y, y₁ in Projection, with prescribed Y from [A242](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A44-prescribed-single-column-digits.md). Pick g∈U₄ with residual c₁ modulo torsion. These choices use the *images* of U_n under reduction. The full groups need not stabilize.

For any n≥2, subtract chosen representatives of a basis of the residual image, including integral torsion. What remains is the coefficient inclusion from level n−1 by exactness. Every such predecessor is locally integral since its local integral coefficient boundary agrees with that of its inclusion. Free coordinates and evaluations on inclusion multiply by two. Thus any identity valid on U₃ extends at every higher level once it holds on g modulo 16 and on y₁,Y to the required precision. This induction will also apply to exact integral identities.

For U₃ use [Digits](Digits.md). In the order y₁,g the matrix of the two odd coordinates divided by four reduces to the identity. Pick any integral lifts of the values on g modulo 16. Solve for C over ℤ₂ by right multiplication of the two divided M columns by the inverse of the two divided odd columns. Thus the y₁ equation holds exactly, the g equation modulo 16, and C has the required parity. It remains to check Y.

## The prescribed column

Both M(Y) and R(Y) are divisible by 16 from A242 and the marked frames. In [A243](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) notation put α₀,α₄,α_Σ,δ₁,δ₃ for the five quadratic characters. The dyadic reference corrections there give

    η(Y)/16  = (α₀,10)₂ + (2δ₁,10)₂,
    H′(Y)/16 = (α₀,−1)₂ + (2α_Σ,−5)₂,
    Z′(Y)/16 = (α₄,2)₂                       modulo two.

These are CB76 applied to the divided integral local class Y/4. The second term of the η row uses the reference contribution. At the odd places 3,5,43 use the α₀ bit on normalized Frobenius, and at 7,17 the α₄ bit. The reference values vanish on these rows. [odd.py](odd.py) checks both frames and [eta.py](eta.py) checks the simultaneous outcomes on all 512 necessary global assignments in the pinned A45 system. Precisely four tuples occur, each 128 times:

    (M(Y), R(Y))/16 mod 2 = (a,a,b, a,0,b,b,0),  a,b∈{0,1}.

These counts describe the necessary system only. Its actual solution exists by the prescribed-class inputs. The equality on every assignment suffices, including for the unknown b=d/2 mod 2. This b denotes a binary digit here, distinct from the upstream scalar also called b. The parity of C now proves the Y equation modulo 32, concluding the induction.

## Finite primal meaning

For each individual mark take its integral dyadic class and at 3,7 the negative of its row of C in the primal free bases dual to R₃,R₇. Set the other free components to zero. At each level through 32 this tuple is the free reduction of a single global primal finite class with integral local lifts, allowing arbitrary integral torsion in the local representatives. Indeed the annihilator of the local integral dual image is precisely the image of local integral primal torsion, by the coefficient sequence and local Tate duality (at infinity use modified positive cohomology). The annihilator of an intersection of finite subgroups is the sum of their annihilators. Apply this to the global dual localization image intersected with the product of integral local images, using finite Poitou–Tate. The resulting tuple is a sum of a global localization and local integral torsion reductions, as claimed. A solution at 32 yields compatible lower solutions by reduction.

The result supplies no global integral lift without a further argument. See [the scalar test](Scalar.md). In particular vanishing against U₅ with zero odd free rows cannot decide the full index. The coefficients of C are given by an existence formula involving g and y₁, without computing their complete coordinates.
