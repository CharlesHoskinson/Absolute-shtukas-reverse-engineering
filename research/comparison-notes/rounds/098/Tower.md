# Matching the ramification price in every fixed even degree

Local proof awaiting independent review. Use the [sharp family](../096/Sharp.md) and the notation of [Price](../097/Price.md). Fix k=2m and n≥k. For every sufficiently large prime p one can choose b and a degree k extension E/F with a nonzero, trace-zero comparison into the recomputed target satisfying

    a ≤ χ ≤ a+log k,      0 ≤ s ≤ log k + ½ log 3,
    a = log U/(2k) = (n/k − ½) log p + O(1).

Here χ charges the relative different after removing the tame part at marked primes, and s is log maximum norm plus χ minus g. The error in a is absolute. Thus among maps with bounded s the lower bound of Price has the correct leading coefficient. The same b works against all smaller degrees by that lower bound. We allow ramification at marks. In particular m need not divide 2n.

## Choosing the point

Take T=p^n, v=2^m, L=p^(2n−k)+v²p^k and U=L+vb. In the sieve of Price replace 4 by −v and 64 by 4v² in the excluded residues and auxiliary product. Explicitly require

    gcd(U,pL(L²−4v²T²))=1,    2T−b, 2T+b, U squarefree,
    1 ≤ b ≤ T,    b ≡ 1 mod 4.

Indeed L±2vT=(p^(n−m)±v p^m)² are nonzero, the odd-prime slopes are units, and the largest possible square divisor has base O_m(p^(n−m)), giving the same positive proportion relative to the coprimality sieve. Then U avoids 2pbA for A=4T²−b². Also p^(2n−k)≤U≤(1+v+v²)p^(2n−k), proving the claimed estimate for a.

## A tower and its different

Write α=(√(−A)−b)/2, (α)=P^(2n), with P of exact class order 2n. Set K=F(β), β^m=α. If d=[K:F], then (N_{K/F}β)^m=P^(2nd). Thus the ideal of this norm is a power P^h, with 2n dividing h by principality. From mh=2nd and 0<d≤m we get d=m. Away from P the polynomial discriminant bounds the relative discriminant by (m)^m in the sense of divisibility. At P the extension is tame since p>k, so the whole local different there is removed in the marked correction. Hence its normalized remaining charge is at most log m.

Set c=β−2p². At each w above P, ord_w β=(2n/m)e_w≥4e_w, so ord_w c=2e_w. The absolute norm of c is

    |N_{F/ℚ}((2p²)^m−α)| = T²+bvp^k+v²p^(2k) = p^k U.

Consequently (c)=(P O_K)² J with J integral of norm U. It is squarefree, nontrivial and avoids all marks and two. Now E=K(√c) has degree two over K. At J its different is the product D of the ramified primes, with D²=J O_E and absolute norm U. At every other odd prime, removing an even local valuation leaves a unit, hence no ramification. At two the relative discriminant divides (4), contributing at most log 2 to the normalized charge. The corrected different is multiplicative in towers by e₁e₂−1=e₂(e₁−1)+(e₂−1), with marks pulled back and reduced. This proves the bounds on χ, including any wild contribution.

## The map

Use the frame with original Hom ideal P⁻¹. Since (√c)=P O_E D, the coefficient 1/√c lies in the recomputed lattice P⁻¹ O_E (D')⁻¹ and has trace zero. The normalized logarithmic index is exactly χ−a since its zero ideal is D'/D. The archimedean excess over the mean is bounded by half the log of the ratio of the largest to smallest conjugate modulus of c. These moduli lie between |p^(n/m)−2p²| and p^(n/m)+2p². For n=k the ratio is at most three, and for n>k it is at most three once p≥4^m. Adding the two excesses proves the claim.

This matches a price on points with negative signed cost. It supplies no global upper bound on g. In particular the quadratic step kills the relative trace, which prevents direct descent of the comparison.
