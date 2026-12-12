# Internal review of round 010

**Verdict.** Under AHE14 and the AGM and complementary series used in Grid.md and round 009, the four lower bounds apply to the full minimum. The j = 4 argument also proves that the specified lift is its unique minimizer in the integer grid. No assertion about the minimizing lift for the other three rows follows.

## Directed arithmetic

For t = L/H, r = 1−t and H = 2^m, the precision exceeds m. Both t and r are exactly representable and the powers of two used for scaling are in range for the supplied rows. The two means AGM(1,√r) and AGM(1,√t) increase in their arguments. Their product divided by π equals w₀. Rounding π oppositely therefore gives the stated enclosure.

For the ordinary AGM pair aᵢ,bᵢ put cᵢ = (aᵢ−bᵢ)/2. The identity used in Grid.md is g = t/2 + Σ 2ⁱ cᵢ². In endpoint(), (a,B) tracks both entries on the requested side and (A,b) tracks both entries on the opposite side. Each pair is advanced from its old values before any required operand is overwritten. The cross subtraction a−b bounds the gap in the correct direction. Clamping the lower gap at zero is valid before squaring.

The exact means stay between √r and 1. Consequently

    cᵢ₊₁ = cᵢ²/(√aᵢ+√bᵢ)² ≤ cᵢ²/(4√r) ≤ cᵢ/4

since r ≥ 1/2 and cᵢ ≤ 1/2. Successive weighted terms decrease by a factor at most 1/8. The loop includes indices 0 through 7 on both sides, drops the remaining nonnegative terms on the lower side and includes 8/7 times the upper index-8 term on the upper side. This also checks the tail indexing.

## Full progression

The AHE14 moduli are 3, 8 and rad(R) for L, H and R. For the product M of checked distinct odd primes dividing R, the congruences u = 0 mod 24 and u = H mod M define a progression of step T = 24M containing every admissible integer. The extra requirement u = H mod 8 already follows. Missing factors enlarge the set and can only decrease its distance from Hf.

The nonnegative quotient after flooring the lower endpoint selects a lattice point to its left. The two strict positivity checks place the whole enclosure strictly between this point and its successor. Subtracting downwards at both ends and dividing by the positive upper bound for w₀ gives a lower bound on H S_min. The printed integers still need division by H to bound S_min. No assumption about interior versus exterior is needed.

## Unique minimum at j = 4

I reran unique.py in a capped scope. Each p−1 is fully factored into previously certified primes. For any prime divisor s of p the witness has order dividing p−1 modulo s. The gcd tests exclude every (p−1)/r for prime r dividing p−1, so that order is p−1. Thus s ≥ p and p is prime. The exact product identity for R proves d = rad(R), making 24d the true spacing in u. The two congruences verify the chosen lift directly.

The atanh sums include odd powers through 99, with the tail dominated by the geometric series starting at 101. The signs in ℓ = 241 log 2 − 91 log 3 are handled correctly. Round 009's explicit complementary series bounds give ℓ ≤ 1/w₀ ≤ ℓ/(1−t)². Since y > t and 0 < g < t, the signed displacement 1−(y−g)/w₀ lies between the two rational endpoints computed by the script. The endpoints have the same strict sign, so taking absolute values is safe. This gives [0.034123567655, 0.034123567656]. Every other signed displacement differs by at least 24dℓ/H > 0.51, strictly more than twice the upper endpoint. The reverse triangle inequality gives strict uniqueness over the entire progression.

## Independent numerical cross-check and limits

Without building grid.cpp I evaluated the ordinary K, E and complementary K series through degree four in t using nearest-rounded MPFR at m+192 bits. I independently checked the listed prime divisors and found the preceding integer by decrementing to H modulo M and then stepping by M until divisible by 24. The resulting floors for j = 4, 6, 8, 10 were 653694, 503851059117582054801, 166419 and 307065513, agreeing with grid.txt. This cross-check is numerical. The directed code supplies the rigorous enclosures. The first exploratory Python binding call failed because of an exponent pointer argument, corrected before the successful run.

**Reproducibility caveat.** Keep assertions enabled. The current run.sh does so. grid.cpp places essential operations including input parsing, exact initialization and inversion inside assert, so compiling with NDEBUG would invalidate the computation. Python optimization would suppress the certificate checks as well.
