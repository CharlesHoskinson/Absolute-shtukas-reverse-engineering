# What counts for the radical?

Take $3^5-1=242=2\cdot11^2$. Its radical is $22$. Removing the full power of $11$ leaves $2$. The deletion costs $\log 11$ in the logarithm of the radical and twice that in the logarithm of the number.

## Where the distinction matters

For a coprime sum whose even term is not divisible by $16$, the [source comparison](rounds/204/Cover.md) identifies the full log minimum in the bounded reference fields with the log odd radical of the product minus twice the Faltings height, up to bounded error. The [cubic grid test](rounds/205/Grid.md) asks for a fixed $0<\eta<1$ that works for all sufficiently large heights $H$. At depths $\lfloor(1-\eta)\log_2 H\rfloor$ and one higher, at least one depth must have no restricted lift of size below one. The comparison leaves that exclusion open.

## A premise that fails

Take coprime integers $A>B\ge1$ and a positive integer $g$. Form $C=A^g\pm B^g$. Group the large prime divisors of $C$ by the multiplicative order of $A/B$ modulo each prime. As $g$ grows, assume that the reciprocals of its prime factors at least $\sqrt{\log g}$ have sum bounded away from zero. Use $V=1$ in the [cutoff in the order estimate](rounds/207/Orders.md).

Suppose the primes above the cutoff with multiplicity exceeding a fixed bound occupy at most a fixed power of $\log g$ orders. Then deleting those orders leaves large primes carrying a positive fraction of $g\log A$ in logarithmic size. Each remaining large prime contributes at most the fixed bound times its logarithm, so the log radical of $C$ also captures a positive fraction.

The [moving bases](rounds/208/Forcing.md) satisfy the reciprocal sum hypothesis even as every admissible order acquires a large prime of growing multiplicity. This happens even in strict deficit. The prescribed primes together contribute a negligible fraction of $\log C$. The example defeats the sparsity premise and leaves the conditional deduction intact.

## How far the estimate reaches

For either sign and all sufficiently large integers $n$, the [fixed base argument](rounds/210/Gap.md) gives

$$
\log\operatorname{rad}(3^n\pm1)\ge(3/4-o(1))\frac{(\log n)^2}{\log\log n}.
$$

The [deletion estimate](rounds/211/Removal.md) controls what survives removal of full prime powers. In (4) the sum of the logarithms of the removed primes must be $O((\log n)^2/\log\log n)$. Each counts once, just as $11$ occurs once in the radical of $242$. The displayed lower bound divided by $n$ tends to zero. This approach still needs a positive constant times $n$.
