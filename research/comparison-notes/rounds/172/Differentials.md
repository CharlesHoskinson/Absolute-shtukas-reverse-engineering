# Prime assignments and the Frey splitting grid

Local reconstruction, pending review. Inputs are [AHE7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/03-stable-frey-cosets-and-galois-dispersion.md) and [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). The arithmetic below gives a simultaneous finite and real coordinate for the rational grid. It supplies no positivity theorem.

Let L+R=H be primitive with H>2. At 1+1=2 both input rates necessarily vanish and no transverse assignment exists. Write A,B,C for the three AHE14 moduli in that order when k≥4. For k≤3 use the ordinary radicals and regard the construction only as an auxiliary lattice. Set M=ABC. In both cases the moduli divide their gaps, are pairwise coprime and are between the radical and four times the radical.

## A primitive direction

Consider triples of logarithmic rates (a,b,c) with Aa,Bb,Cc integral and La+Rb=Hc. Then
$$
 j=M(a-b)/H
$$
is integral. Indeed H divides M L(a-b)=MH(c-b), and L is invertible modulo H. Its kernel consists of integral constant triples. The slice j=1 is exactly
$$
 (a,b,c)= (H-u,-u,L-u)/M,\qquad AC\mid u,\quad BC\mid H-u .
$$
To see this put u=−Mb. Conversely AB divides L−u by the two congruences. Existence follows by CRT after dividing by C. The slice is one orbit under adding integral constants.

For k≥4 the real functional f a+(1−f)b equals (Hf−u)/M, with f evaluated at L/H. Thus AHE14 gives the exact full minimum
$$
 e^s=\frac{4KK_c M}{\pi H}\min_{j=1}|f a+(1-f)b|.
$$
The minimum includes the constant direction. Quotienting it away before measuring the real functional loses the answer.

## Realization and cost

Assign arbitrary integers w_p to primes, finitely supported. Define
$$
 D(n)=n\sum_{p\mid n}v_p(n)w_p/p,\qquad W=\max_p |w_p|/p .
$$
This integer-valued map satisfies Leibniz. We impose additivity only on the given triple. There is no assertion of a nonzero ring derivation on the integers.

For each gap n>1 with modulus d set
$$
 g_n=\gcd_{p\mid n}(v_p(n)d/p),\qquad G=\mathrm{lcm}_{n>1}g_n.
$$
For any lattice triple with all gaps >1, G times its rates are exactly realizable as D(n)/n. This follows from Bézout and disjoint supports. Uniformly G=H^{o(1)}. Indeed for r=rad(n), the gcd with d replaced by r divides
$$
 v_{p_0}(n)\prod_{p\mid n,\ p\mid v_p(n)}p
$$
for any chosen prime factor p₀, by testing the p₀ term and then the p term for each other p. For fixed T the primes ≤T cost a constant, and the larger factors have total log at most log(n)/T. The extra factor d/r is bounded. Take T arbitrarily large and use only three gaps.

For a realizable rate y one can choose W ≤ |y|+O(log²(2H)) on its support. Start with any solution and reduce each w_p modulo p. The residual integer N has magnitude ≤ |y|+log₂ H and belongs to the span of the exponents e_p=v_p(n). Modulo one chosen exponent e₀, reach N by adding the other exponents in at most e₀−1 steps. Indeed they generate a finite subgroup and a shortest path repeats no vertex. Divide the remainder by e₀. The resulting integer coefficients have absolute value ≤ |N|+O(log H), and adding p times each coefficient to its residue gives the claim.

If one gap is 1 its rate must vanish. For the transverse direction subtract that gap's integral rate from all three before realization. For the real formula restore the subtracted constant explicitly, with its sign. For instance (1,80,81) has moduli (1,20,3) and u=21 gives (1,−21/60,−20/60). No nonzero multiplier realizes the first rate at 1. In particular a claim of exact prime realization for every unshifted lift is false.

## A finite test on the low-dyadic family

Let W* be the minimum W among assignments additive on the triple with different first two logarithmic rates. Then on either choice of moduli
$$
 \frac{H}{2M\log_2 H}\le W_*\le G(1+H/M)+O(\log^2(2H)).
$$
Indeed every assignment lies in the lattice and each rate is bounded by W log₂ H. Conversely choose j=1 and translate to put b in [0,1), or set the unit gap rate to zero. The spread is H/M since c is a convex combination. Apply the realization estimate.

Consequently on k≤3 a uniform W* ≤ constant times H^{1−ε} for some ε>0 is equivalent to the polynomial radical bound of AHE7, allowing exponent slack. This explains precisely why existence of a transverse prime assignment, even with subpower saturation cost, does not suffice. The magnitude H/M survives. On k≥4 a short transverse assignment by itself gives no lower bound for the displayed real functional. The stable low-k minimum has no rational lift by AHE6, so the rational real formula must never be applied there.
