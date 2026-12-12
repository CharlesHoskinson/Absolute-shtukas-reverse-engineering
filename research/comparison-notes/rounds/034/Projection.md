# Two forced odd evaluations modulo 64

The input is the [mod-32 reference](../033/Certificate.md) with its simultaneous pure values P modulo 64, the [local frame and root conventions](Local.md) and an integral lift Y of the mod-eight reference as in [Round 32](../032/Result.md).

## Why five characters suffice

Write Π for the three pure rows extracting coordinates zero and four and evaluating at (x+y)⁴. Round 33 gives

    P(gh)=P(g)+P(h)+Π(D(g)−1)V(h) mod 64.

Every row of Π(D(g)−1) is divisible by eight. Since Y=V modulo eight, ΠY and P have identical defects. Their difference vanishes modulo 32 by A243 and the verified lower projections of V. Likewise the odd coordinates of Y and V have the same defect modulo sixteen. Therefore there are five actual global binary S-characters, with no independence assertion, satisfying

    ΠY=P+32(χ₀,χ₄,χΣ) mod 64,
    (Y₁,Y₃)=(V₁,V₃)+8(χ₁,χ₃) mod 16.

No full mod-64 lift of V is used. In particular P may be evaluated directly on the tuples without selecting the unspecified high bits of V.

## Two calculations

[projected.py](projected.py) uses the divided local relation rows modulo 64. With fixed values a,b,c for the pure rows and d,e for the odd coordinates take the middle coordinate 11(c−a−b−4d−4e)/2 mod 32. The numerator is even. All remaining choices come from adding 16e₁,16e₃,32e₂ independently on each generator. Eliminate those columns over ℤ/64. The character contributions for local bits A,B,C,D,E are (32A,8D,16(C−A−B−D−E),8E,32B). Taking the other sign of √15 gives identical equations after row reduction. The [output source](projected.py) has rank 26 on 35 binary unknowns and 512 solutions with distinct odd pairs.

[direct.py](direct.py) instead appends the five original projection equations per generator to the undivided tame relation at modulus 1024. Multiply all projection rows by sixteen, using 4e₁,4e₃ for the odd rows. Each unknown bit enters with multiplier 512. Only zero pivots can impose constraints on the bits after row reduction. This computation needs only necessity for integral classes. Its [log source](direct.py) records exactly the same 512 assignments, including two explicit XOR certificates. Both calculations use the same signed arithmetic inputs.

## Readout

Order places as 3,5,7,17,43. The top fourth powers in these frames read the zeroth coordinate at 3,5,43 and the fourth at 7,17. This is the odd free coordinate R of [Round 27](../027/Projection.md). For every solution

    R(Y) = 32 (a,1,b,b,1) mod 64,    a,b binary.

Each pattern occurs 128 times in the necessary system. The test does not assert realization of each assignment. In the seven-bit mask of χ₀ the Frobenius rows at 5 and 43 are 0x7e and 0x5f. Their reference terms vanish. Both masks have dot product one with every allowed χ₀. To verify the small certificates in direct.txt, XOR the hexadecimal augmented rows listed for the corresponding place. They give 0x80000007e and 0x80000005f, with bit 35 the constant.

The proof needs global existence for one assignment and constancy of these two evaluations on the necessary system. It does not identify the actual assignment.
