# A lower bound on the cost of fractional translations

Local argument pending review. Use [Split](../080/Split.md) with the same permutations, repeated nodes and first-step lines. Keep the initial alphabet integral above the completely split prime p. Allow arbitrary fractional intermediate masks and line data over F. Allow a nonzero integer scale A on the terminal central basis box, with a=v_p(A), and otherwise keep the box uniform. Suppose the right side of (S) is strictly below its left side. Write e₀=s(s+1)/2 and b_σ for the sum over line layers of the largest pole order max(0,−v_p(σt)) of a translation in that layer, for each p-adic embedding σ. Then for every integer b≥0

    #{σ : b_σ≤b} ≤ p^((a+1+2b)e₀M).

Indeed otherwise two such embeddings agree on the initial alphabet modulo p^(a+1+2b). Their relative matrices are initially identity to that precision. Track only the high entries as in Split, now requiring membership in p^k Z_p. On each line these are affine functions of j over Q_p. Two good input nodes distinct modulo p force both slope and intercept into p^k Z_p by division by a unit. Because the changing high supports are disjoint, each output shifts the argument by σt or τt. Lower k for the whole layer by the larger of the two maximal pole orders. The same bad-mass recurrence follows, even with nonintegral intermediate matrices. At least a+1 digits remain. On the central axis the increment from some basis coefficient is p^a times a unit, so the terminal bad fraction still contradicts (S).

Summing tails proves

    (log p/d) Σ_σ b_σ ≥ log p Σ_{b≥0} max(0,1−p^((a+1+2b)e₀M)/d).

For an uncorrected Hermite translation block on polynomials of degree <N with integral nodes including 0 and divided derivatives (Taylor coefficients), test X^(N−1). The input vector has integral entries and the output value at zero is t^(N−1). The p-adic maximum entry norm is therefore at least |t|_p^(N−1), even when some node differences are nonunits. For block diagonal layers the sum of their absolute logarithmic heights using max(1,norm) thus pays at least the displayed bound times the minimum N−1. One may sum over qualifying split primes. This bounds separate layers only. Translations can cancel in a product and corrected matrices can change the test vector.
