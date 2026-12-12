# A modulus-eight primal correction for the A244 bit

Assume the pinned [A210 §§2–4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md), [Socle](../028/Socle.md), [Digits](../027/Digits.md) and [CB108](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/108-prescribed-digit-compact-support.md) inputs. Write T_n=T/2^n, L_n=L/2^n. Let P be an integral primal tuple supported at 7 with pairing R₇, so in the primal-first convention its top Kummer valuation is −1. Write d for local or global cochain differential. Use modified real cohomology throughout.

**Reduction.** The unknown primal globalization can be taken at modulus eight. It has local target P+4Q up to reductions of integral local torsion, where Q is precisely the binary list of A210 local difference cocycles for the first β. A direct compact trace construction below avoids the global theta cocycle altogether. The correction need not itself be locally integrally liftable.

## The binary correction

Take the actual β in H¹(T₅) of A210, with local primitives satisfying d x_v=2β_v modulo 32. Choose integral cochain lifts. Since d x_v is even, the integral cocycle λ_v=d x_v/2 represents local torsion killed by two. With the lifted x_v understood, A210's column is

    Q_v=(2β_v−d x_v)/32 mod 2,     β_v=λ_v+16Q_v mod 32.

Use a lift of β modulo 32 before doubling. No extra precision of the global cocycle is needed. Changing x_v can change Q. Use the same choices throughout, including at the real place.

There exists c in H¹(G_S,T₃) and a tuple τ of integral local torsion classes with

    loc c = P + 4Q + τ  in local H¹(T₃).                  (1)

Indeed U₃ has residual image I₅. For x in U₃ the mod-eight row R₇(x) is 4(c₁+c₂) by the norm table, including zero on torsion. By A210 the sum of the binary local cups of Q against the residual of x is c₁+c₂, with the same zero on torsion. The target in (1) therefore annihilates U₃. Finite Poitou–Tate gives (1) by the intersection-annihilator argument of [Round 27](../027/Result.md). That argument applies to an arbitrary finite primal tuple. The annihilator of the integral dual local image consists of reductions of integral primal torsion. No division of a local torsion ambiguity or lifting of Q to integral H¹ is needed. In particular (1) is an actual global cohomology problem with the original S.

## How the half-sum produces W

Choose a global integral representative s of 2η. Adjust by global integral torsion so its residual is β modulo two, possible by [Marks](../027/Marks.md) and A210. The residual action on T/2 is trivial, so equality already holds on residual cocycles. Then a=(s−β)/2 is a genuine cocycle modulo 16. Let t be the integral local tuple representing D, namely local η at every place in the primal-first convention, with zero at infinity. We have loc s=2t+σ in integral local cohomology for a torsion tuple σ. At the cochain level

    2(a_v−t_v+8Q_v) = σ_v−λ_v   modulo 32

up to coboundaries. The right side reduces to zero in local H¹(T₁), hence equals twice an integral torsion class by coefficient exactness. The kernel of inclusion H¹(T₄) → H¹(T₅) is also made of reductions of integral torsion, by the connecting homomorphism on H⁰(T₁). Thus a has local classes t−8Q up to integral torsion modulo 16. Adding 2c realizes t+2P, the tuple W=D+2R₇, as required.

## Direct trace without a global representative of 2η

Instead form the actual global class

    z=4c−β  in H¹(G_S,T₅).

By (1) its localization is the reduction of the integral tuple p=4P+4τ−λ. This removes Q exactly. Equivalently z=2(a+2c)−s. The first formula only needs β modulo 32 and c modulo eight. In particular it avoids both s and the torsion halving step in the implementation.

Use CB108 with (s,n)=(5,7) in its precision notation. Take p modulo 128 and local primitives ℓ for p−loc z modulo 32. Lift z and ℓ as cochains and form the compact class

    X=(d z̃/32, (loc z̃+d ℓ̃−p)/32) in H²_c(G_S,T₂).

For the prescribed integral Y lifting y_low=e₃ κ₄(μ), μ=119/215, all integral torsion terms pair to zero. The rational real contribution also vanishes, and at infinity the integral invariant group H²(ℝ,ℤ₂(1)) is zero. Consequently

    32 ⟨y_low,X⟩₄ = ±4 R₇(Y) mod 128.

The [joint table](../027/Result.md) gives R₇(Y)/16 mod 2 equal to A244's d/2 bit. Thus the trace is even and its half modulo two is exactly that bit. The sign is immaterial. CB108 §2 applies unchanged to this X, with a scalar primitive after e₃ contraction and the four Artin evaluations at 5,7,17,43. Independence follows by pairing with the actual prescribed integral lift. This uses cochain lifts to 128, with no global cocycle lift to 128 assumed.

The reduction supplies existence and the target for a smaller search. One still needs an actual c, compatible local torsion and primitives, and the compact trace computation. The A210 arrays must be used in a compatible global and local frame, or independence over all admissible choices must be proved for the new computation. The binary obstruction mask alone does not supply these data.
