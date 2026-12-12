# Reading the bit from a finite global class

Assume [Result](Result.md) and [AP146](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/85-strict-termination-and-all-synchronization.md). Write D for η minus the five odd rows, V=(Z′,R₇,H′,R₅), and E=(1,1,0,0). Let n≥5. Choose x in U_n with residual c₃ modulo integral torsion and η(x)=D(x)=0 modulo 2^n. Such classes exist by reducing y₀. Then for some odd a and bit b,

    V(x) = a V(y₀) + 2^(n−1) b E mod 2^n.

If x also lifts globally to F_(n+3), b can be taken zero. The extra three levels impose no further local conditions. In this case D vanishes automatically.

## Proof

At each level ≥5 subtract integral classes and integral torsion to kill the residual. Divide the remainder by coefficient inclusion as in [Round 27](../027/Digits.md). At level four also subtract jg for a bit j to kill the extra c₁. The evaluations through level n therefore have the form

    a y₀ + k y₁ + 2^(n−4) j g + 2^(n−3) u,   u in U₃,

where the notation means row values, a is odd and k even by the original residual. D detects exactly j by [Socle](Socle.md), so j=0. Since η(y₁)=4 and η(u) is divisible by four, k is divisible by 2^(n−3). On the resulting level-three correction the [table](../027/Digits.md) gives H′=η, R₅=0 and Z′=R₇ with values divisible by four. This proves the formula. Adding the inclusion of the c₁ row of U₃ toggles b while preserving both constraints.

For the strengthened assertion perform the division on the global lift after each subtraction. The predecessor at the lower local precision is locally integral by naturality of the connecting homomorphism, regardless of inclusion kernels. Thus at level four its residual belongs to J_(7,4), already integral by AP146. No g is needed. At level three J_(6,3) imposes c₁+c₂=0, precisely the vanishing of the R₇ bit. This proves the strengthened assertion. Two extra levels still allow the toggle, since J_(5,3) contains c₁ and its lift includes into F_(n+2).

## Consequences

At n=6 either of Z′(x)/16 and R₇(x)/16 modulo two gives A244 by [Result](Result.md). If only η vanishes, the correction is required. Add D(x)/32 modulo two to either answer. Indeed 4g changes those rows by 16 modulo 32 and η by zero modulo 32, so k is still divisible by eight. At n=5 with no extra lift, even both normalizations allow the toggle at 16.

For the general test examine the first nonzero joint digit below the top. It is exact. If none occurs, the top digit determines m unless it is 0000 or 1100, since adding E preserves the pair of failure patterns 1000 and 0100. In that ambiguous case raise the precision. With the strengthened hypothesis only 0000 remains inconclusive. This is a choice-independent test on finite cohomology. A concrete global representative and its evaluations are still missing.
