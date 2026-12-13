# A strict-deficit minimum with no extra residue vanishing

On the Pell curve of index 420 the transported lift minimizes on each of the three rational degree-two quotients. Its physical norm is less than 0.002. At every bad prime p≥5 the source and all three quotient residues have valuation exactly one.

This is a local deduction for H-004, pending independent review. It refutes the implication from strict conductor deficit and physical size below 0.002 to even one additional vanishing digit at such a prime, including when transport preserves all three minima. It leaves asymptotic assertions open.

## Which integer controls the residues?

Use [AHE36](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/21-pell-deficit-separation.md) with even n>0. Define

    x+y√2=(3+2√2)^n,    H=x²,    R=2y²=H−1,    M=4 rad(xy).

The translated roots are 0,1,H. By [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) the lifts are u=H−Mj. Put A=4K(1/H)K(1−1/H)/π and F=H f(1/H) in its notation. A minimizing j is a nearest integer to (H−F)/M.

Fix p≥5 dividing xy. Write e=v_p(HR)≥2. For the source and **each** raw quotient of [AHE27](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/14-three-isogeny-dyadic-transport.md) let Z denote c₆−Tc₄ evaluated at the corresponding transport. Then

    min(v_p(Z),e) = min(1+v_p(j),e).                                (1)

Here v_p(0)=∞. To prove this, the endpoint u=H coincides modulo p^e with the two colliding roots. In the source formula Z/96=2Cu−(1+H)H, with C=1−H+H², its value at H is H(H−1)(2H−1). The slope is a unit at p. See the [raw calculation](../175/Secondary.md).

For any kernel r let x₁,x₂ denote the other roots. As in [the cubic comparison](../213/Quotient.md), put b=2r−x₁−x₂, h=x₂−x₁ and t=2u−x₁−x₂. The quotient has

    Z/192=t(4b²−3h²)−bh².

If r lies away from the collision then h and t(H) vanish modulo p^e and b is a unit. Otherwise t(H)≡b and b≡±h modulo p^e with h a unit. Substitution gives 4b(b−h)(b+h) at t=b. Thus in both cases the endpoint value vanishes modulo p^e and the slope in u is a unit. Subtracting Mj from H proves (1).

In particular, the primes with any additional vanishing are precisely those p≥5 dividing gcd(j,M). The full product in (2) of the cubic comparison is at most |j|⁷ for j≠0. Indeed if v_p(j)<e−1 its exponent is v_p(j), and otherwise it is at most 4e−1≤7(e−1). No assumption on the number of prime factors is required. Equation (1) is local. Integral transport at two is checked separately below.

## Two exact decisions

The [integer replay](check.py) gives the following enclosures, rounded outwards. Here S=A|F−u|/H and the conductor ratio is N exp(−2h_F)=πAM/H by AHE36.

| n | j | S | conductor ratio | gcd(j,M) |
|---|---|---|---|---|
| 210 | 29881 | [0.002870215363, 0.002870215364] | [0.077879344628, 0.077879344629] | 1 |
| 420 | 59802 | [0.001731974235, 0.001731974236] | [0.077806567321, 0.077806567322] | 6 |

Both lifts have |F−u|<M/4. This proves unique minimality on the source and both quotients at the colliding dyadic roots by AHE27 (27.2). For signed parameters (−1,−R) the raw source coefficient is m=1−u. At n=420 it is divisible by 16. Formula (27.3) gives integral transport and unique minimality also for the third kernel. Equation (1) now applies on all four actual minima.

At n=210 the raw coefficient is 8 modulo 16. Here F>u and the third kernel requires the other parity, so its minimizing lift comes from u+M. This changes j to 29880 and introduces additional vanishing at 5 and 83. Dropping the parity check would give a false conclusion about an actual minimum.

## How to check

Run `python3 -B rounds/214/check.py` with PARI/GP available as `gp`. The script proves primality with isprime and verifies the products using the Pell recurrence and doubling. For the two complete integrals it brackets the arithmetic-geometric mean between its geometric and arithmetic iterates. At step i write δ_i for their difference. The series for 1−E/K adds 2^i δ_i²/4 after the initial t/2. Since δ_{i+1}≤δ_i/2, the omitted tail from step 24 is at most 2^24 δ_24²/2. The complementary product gives 1/A, so f=1−E/K+1/A. Machin's identity and the alternating series bound enclose π. All divisions and square roots used for bounds round outwards.

Run `bash rounds/214/verify.sh` for the [Lean identities and cancellation](../../formal/PellResidue.lean). The identification of the actual quotient lifts, metric inequalities and the global application of (1) remain paper arguments.
