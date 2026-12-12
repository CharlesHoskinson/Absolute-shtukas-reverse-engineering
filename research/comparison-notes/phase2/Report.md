# Two Frobenius endpoints and the Hodge splitting lattice

**Conclusion.** In the fixed local frames tested here, the two repairs have different costs. Insisting on one scalar loses precision. Allowing a varying integral section instead forces a finer lattice at the original point. Both log costs can be linear in height. The latter requirement fails on every recorded interior lift through H = 4,194,304. This is an obstruction to these two proposals. It does not refute a general arithmetic geometry or establish the desired Hodge lower bound.

## Model and scope

Use primitive positive L+R=H with the even member divisible by 16. Adopt the [AHE14 grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and its effective moduli d(n). These are rad(n) on odd n, and rad of the odd part multiplied by 4 at 2-adic order four or 8 at higher orders. For the interior coefficient write u=Hj/D, D=H/d(H). Thus 0<u<H, d(H)d(L) divides u, and d(H)d(R) divides H−u. The [prior enumeration](../Grid.md) computed the grid using the cited real-size formula.

For p≥5 dividing LRH orient the small cusp as x=L/H, R/H or H/L according as p divides L, R or H. Take d=v_p(x), y=x^p, z=1−(1−x)^p. [RA194](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/82-hodge-residue-and-frobenius-jet-cost.md) gives the splitting centre

    A(X) = 2(1+X)(2X−1)(X−2)/(1−X+X²).

Test full moduli with exponents 2pd and 2(d+1) at y and z. The ordinary reduced condition alone is compatible. We fix these orientations and impose the stronger comparison as an experiment. No global transport theorem has been used to force it. Primes 2 and 3 are retained in the grid but excluded from these new local charges.

## Three investigations

- [Relative jets](differentials/result.md). A(y) and A(z) differ to order d+1. The full jet over Z_p[s]/(s^(m+1)) generates a defect module of length (m+1)(d+1). Reparametrizing the common integral coordinate can remove higher terms, while leaving this length unchanged.
- [Integral interpolation](frobenius/result.md). An integral series T can match both endpoints exactly. Its linear coefficient is a unit. Requiring a prescribed base value forces T(x)≡A(x) modulo p^(2d), sharply. This uses an integral series in the unscaled coordinate. A varying choice of frame is additional data.
- [Global price](degree/result.md). Put B equal to LRH stripped of powers of 2 and 3, and r=rad(B). Allowing one scalar costs the minimum exponent relaxation d+1 per prime, giving index P=Br. Interpolation with a prescribed base splitting costs 2d−1 layers over the reduced lattice, giving index Q=B²/r by the Chinese remainder theorem. These are alternatives, so PQ=B³ is a numerical identity, not a combined bill. Both indices are at least B. The degree study gives an infinite family with interior lifts and log B ≥ (3−o(1)) log H. Neither option yields uniform sublinear cost for these requirements.

## Joint calculation and a sufficient exclusion criterion

Put the three marked roots at 0,L,H and set F(U)=U(U−L)(U−H). For any gap n let n* denote its part prime to 6. The normalized local comparison in the interpolation study gives the following conditions on the same u.

| Small gap | Normalized coordinate of u | Condition |
|---|---|---|
| L | u/H | 2u ≡ L modulo (L*)² |
| R | (H−u)/H | 2u ≡ H+L modulo (R*)² |
| H | u/L | 2u ≡ H modulo (H*)² |

These use the affine coordinates U/H, (H−U)/H and U/L respectively. Each denominator is a unit at the tested prime. In a normalized chart with base splitting w the scalar is 4(1+x)−12w, while A(x)=4−2x modulo p^(2d), giving 2w≡x at that precision. Independent local sections are allowed.

**Proposition.** For an interior grid point these conditions together are equivalent to B² dividing F′(u). Necessarily B < H.

**Proof.** For p≥5 in any gap, translate the two colliding roots to 0 and n and write the third as b, a p-unit. Write v for the translated u. The grid implies p divides v. Up to an irrelevant unit the derivative is

    (2v−n)(v−b) + v(v−n).

If 2v≡n modulo p^(2d), then both factors v and v−n are divisible by p^d and the assertion follows. Conversely if v has order e<d, the two terms have respective orders e and 2e, where e≥1. Their sum cannot be divisible by p^(2d). Hence v has order at least d. Now the second term vanishes modulo p^(2d) and the first forces the stated midpoint condition. Multiply over primes.

The quadratic F′(u)=3u²−2(H+L)u+HL has absolute value strictly below H² on [0,H]. Its endpoint values are HL and HR and its minimum is −(H²−HL+L²)/3. It cannot vanish at an interior grid point. Indeed F′(u)=0 implies H divides u(3u−2L). Every odd prime dividing H divides u, and hence does not divide 3u−2L. If H is even, the grid gives 4 dividing u and L odd, so 3u−2L has 2-adic order one. Therefore H divides 2u, forcing u=H/2. But F′(H/2)=−H²/4. This contradiction proves the strict bound and hence B<H.

## Evidence

The [joint checker](joint.py) evaluates both the three congruences and the derivative test independently. [All rows](audit.tsv) retain the two indices, chart decisions and the missing divisor B²/gcd(B²,F′(u)). Rows count lifts. Multiple lifts can belong to one triple.

| Charts passed | Interior lifts | Lifts with size below one |
|---:|---:|---:|
| 0 | 1,397 | 359 |
| 1 | 988 | 248 |
| 2 | 57 | 14 |
| 3 | 0 | 0 |

The B≥H exclusion covers 2,317 lifts from 1,764 triples. The remaining 125 lifts from 50 triples fail by exact congruence testing. The previous minimum at (80000,453871,533871) fails all three charts. At 5 its discrepancy has valuation 2 where 8 is required. Counting only triples, 562 of 1,814 have at least one subunit lift. No statistical independence or floating-point threshold is used.

**Next question.** Can the residual case B<H admit an interior solution at larger heights? The derivative criterion reduces this to finding an integer u in the original progression with F′(u)=k B² and 0<|k|<(H/B)². Equivalently (3u−H−L)²=H²−HL+L²+3k B². Independently, a geometric application still requires a transport law justifying the integral unscaled section and the same base value in all three frames.
