# Compact cup audit

I find no torsion, sign or precision gap in [Socle](Socle.md) with the stated arithmetic inputs. Its conclusion is the discrepancy eight modulo sixteen in the primal-first convention.

## Check the character independently

The map from T/2 to W=T[1/2]/T sends a reduction of an integral cocycle a to a/2 modulo T. It factors on integral H¹ through rational H¹ followed by division by two. Thus **global** integral torsion changes nothing, even when its finite reduction is nonzero. Applying this to 2η and the two sign columns of [Marks](../027/Marks.md) leaves precisely the first β residual in [A210 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md). In W, eight times (2β)/32 is β/2. The strict lift in §4 therefore gives z=8x₇₁₄. This calculation does not require injectivity of all finite-to-discrete H¹ maps.

The compact/discrete pairing gives another check directly from [CB93](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/79-exact-stable-rank-and-coupled-tail.md) and A210 §4.

    ⟨∂₁₆g,z⟩ = ⟨8∂₁₆g,x₇₁₄⟩ = ⟨∂₂(g mod 2),x₇₁₄⟩.

The last character is the A210 obstruction mask c₁+c₂ evaluated at c₁, hence one binary unit. This agrees with the group-type argument. In the latter, order 16 forces the character's coefficient on the unique length-four factor to be odd.

## Check the local sum

Use compact differential (a,b) ↦ (da,loc a−db). If G is a cochain lifting g and l_v are integral local dual cocycles adjusted to match G modulo 16, the compact representative is

    (dG/16,(loc G−l_v)/16).

Subtracting the rational compact differential of (G/16,0) leaves (0,−l_v/16). Pairing against the global rational η then reducing modulo the integers agrees with pairing the original integral compact representative against z, by the coefficient pairing L × W → ℚ₂/ℤ₂(1). Changing the compact lift adds a local class pairing trivially against the locally zero z. With the compact factor first the local term is −l_v cup η_v divided by sixteen, equal to η_v cup l_v divided by sixteen. An overall trace sign cannot affect this element of order two.

At finite places torsion in either integral lift cups to zero in the torsion-free integral invariant group. Changing a lift by sixteen times an integral class alters the divided sum by an integer. At infinity the rational group is zero and the chosen primal lift is zero. One should keep that choice, since the torsion-free finite-place argument does not apply to the modified real invariant group. For arithmetic Frobenius, unramified character first against a uniformizer gives positive one, so primal Kummer first gives negative one. All five odd depths of η are one. Thus the right numerator is η(g) minus the sum of all five R rows, with no extra factor at the two primes of c. Only g modulo 16 is needed.

Consequently δ in [Relations](Relations.md) is 2 modulo four. The exact scalar ideal reduces to (2r,Q₅,Q_H′,2Q_Z′), and valuation four of r forces m=0 since Q_Z′ is divisible by 32. This remains conditional on the indicated digit of r.
