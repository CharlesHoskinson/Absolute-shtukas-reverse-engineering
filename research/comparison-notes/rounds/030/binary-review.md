# Audit of the binary correction and image

Under the signed phase inputs of [Phases](Phases.md), the correction by χ₃ and image order sixteen on the full elliptic kernel follow. I checked the algebra and the finite computations. The local identification of the roots is a separate input.

## Replay and quotient

I ran select.py with bytecode disabled in a capped pixelrag Python process and compared the output with select.txt. There were no differences. In particular the two triples are 100 and 111 and the real bit is zero. The J computation visited 32768 vertices and checked all 163840 generator edges. The prescribed generator rows agree after reducing to J′, including the added 32 on the third-index coordinate for diag(1,5).

Write M=(4,32,32,64,16) for the absolute moduli. I checked separately that the four matrices Id+32E_ij act trivially modulo M on every scaled column of P and each A36 generator fixes both vectors

    a=(0,0,16,32,0),   b=(0,0,0,0,8).

These checks suffice by generation and the action through mod 128. The quotient by a,b is precisely norm in binary.py. Reducing the middle entry by sixteen forces subtraction of 32 from index three and is well-defined after any prior reduction modulo M. Their projections into Q′ remain independent. Thus the combined p and J data determine exactly one lifted value. In particular testing edges on J does not lose a further character in reconstructing W.

The elliptic-kernel increments of k at scales (2,8,8,1,1,1) gave

    a, a+b, a, 0, 0, 0.

This agrees with direct evaluation of lift at the identity and translation of the finite-place and real generator data. In general the change is additive because J is fixed and the middle coordinate of each increment is a multiple of sixteen. This explains why separate checks of unused offsets combine, despite the floor operation in lift. Only the first three rational radicals remain in the projected problem.

## Defects and correction

The difference between the two words FI and I^p F is exactly (1−t^p)x+(f−Σ t^j)y, with 0≤j<p. Each choice of lift from modulus 64 adds a central 64m₃ term, which changes nothing for p odd. Changing the input by the binary character χ adds 32(1−p)χ(I)m₃ because the action on 32m₃ is trivial modulo 128. For conjugation the corresponding term is 64χ(conj)m₃. Thus all four changes are exactly the claimed bits. The tame relation is necessary for a full lift since wild inertia at an odd prime maps trivially into the finite 2-group. No sufficiency of this local presentation for global descent is required.

By the existence of a full lift from Split at least one global binary correction works. Its sign and three ramification bits are fixed. The kernel of these four tests in rational S-squareclasses is exactly the span of 2,5,17. Their constant quartic lifts are obtained by the log on units modulo 16 up to sign and the logs modulo 5 and 17 respectively. Adding 32 times one such quartic character to a full lift realizes the desired change at precision 64. Hence the 100 triple with zero real bit proves that χ₃ itself works. For the other orientation the difference of correction **classes** is χ₇+χ₄₃, equivalently χ_μ modulo χ₅ and χ₁₇. This compares the required corrections only. Changing the root convention can also change p through its rational Kummer coordinates.

## Size on the elliptic kernel

In the first convention every full lift has H modulo two equal to r+χ_u on G_E, where u is 3 times a product of 2,5,17. No such u lies in the span of −1,2,λ,μ. Valuations at 3 and 7 would force λ present and μ absent, contradicting the valuation at 43. Modulo elliptic squareclasses χ₁₇=χ₂+χ₃+χ₇+χ_μ+χ_λ by the chosen parameter identities. Therefore χ_u is a nonzero combination of the independent restricted characters χ₃,χ₅,χ₇. By [Residual](Residual.md) it is independent of r and y. The image in (r,y,H mod 2) has order eight, and the lower-unipotent commutator gives the additional central element H=2. Thus the full image on G_E is C₄ × C₂². This argument also works for the other orientation since χ_μ restricts to zero. It determines neither the exact full cochain nor its local trace.
